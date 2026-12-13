"""Step 3: the deterministic plan for the main intent. Code decides which databases
answer it and what the run starts from; the person confirms before anything long runs."""
from __future__ import annotations

import math
import re
from collections import defaultdict
from dataclasses import dataclass, field

from .. import match
from ..agent.tools import Toolbox
from ..investigate.tree import Seed
from ..pathways import split_genes
from . import resolve
from .classify import Intake, Intent
from .resolve import LabReading, Suggester, Term

# How each intent ends: a tree, a remedy check (code facts + one researched remedy),
# or a direct answer from code (no model after classification).
TREE = ("root_cause", "trait_exposure", "goal", "lab_result")
CHECK = ("nutrient_fit", "single_remedy")
DIRECT = ("lookup", "carrier", "out_of_scope", "risk_check")
_RSID = re.compile(r"^rs\d+$", re.I)

OUT_OF_SCOPE = (
    "This question is outside what genestudy can answer{reason}. It reads your own "
    "consumer genome against published research; it can't diagnose, dose prescription "
    "drugs, or read anyone else's genome. For urgent or severe symptoms, contact a "
    "doctor or emergency services.")

CARRIER_NOTE = (
    "A carrier has one copy of a variant for a recessive condition and usually has no "
    "symptoms. Consumer chips test only a few variants per gene and mis-call many rare "
    "ones: a finding here needs a clinical test to confirm, and finding nothing does not "
    "rule out carrier status. A genetic counsellor can help with both.")


@dataclass
class Plan:
    intake: Intake
    intent: Intent                     # the one being run (the main one)
    run_as: str                        # the intent actually run
    traits: list[Term] = field(default_factory=list)
    conditions: list[Term] = field(default_factory=list)
    exposure: list[Term] = field(default_factory=list)
    lab: LabReading | None = None
    notes: list[str] = field(default_factory=list)

    @property
    def terms(self) -> list[Term]:
        """Every choosable term, numbered in this order on the confirmation screen."""
        return [*self.traits, *self.conditions, *self.exposure]

    @property
    def direct(self) -> bool:
        return self.run_as in DIRECT

    @property
    def check(self) -> bool:
        return self.run_as in CHECK

    @property
    def subject(self) -> str:
        """The nutrient or remedy of a remedy check."""
        i = self.intent
        return i.remedy or i.nutrient or i.exposure or i.subject()

    @property
    def root(self) -> str:
        """The root node's name."""
        i = self.intent
        if self.check:
            return self.subject
        if self.run_as == "lab_result" and self.lab:
            return f"{self.lab.test.test}" + (f" ({i.lab_direction})" if i.lab_direction else "")
        if self.run_as == "trait_exposure" and (i.exposure or i.nutrient or i.remedy):
            return f"{i.trait or i.subject()} and {i.exposure or i.nutrient or i.remedy}"
        return i.subject()

    def pick(self, names: list[str]) -> list[str]:
        """Pick terms by exact name (chat); returns the names not found."""
        if not names:
            return []
        wanted = {n.strip().lower() for n in names}
        for t in self.terms:
            t.picked = t.name.lower() in wanted
        return [n for n in names if n.strip().lower() not in {t.name.lower() for t in self.terms}]

    def pick_numbers(self, numbers: list[int]) -> None:
        for n, t in enumerate(self.terms, 1):
            t.picked = n in numbers


def build_plan(intake: Intake, toolbox: Toolbox, suggester: Suggester | None = None) -> Plan:
    i = intake.primary
    run_as = i.intent
    plan = Plan(intake, i, run_as)
    if run_as in ("out_of_scope", "lookup"):
        return plan
    g, r = toolbox.genome_db, toolbox.reference_db
    if plan.check:
        # Level traits ("folate measurement") from the classifier's search terms only:
        # the remedy's own name ("high-dose vitamin A") is rarely a trait.
        plan.traits = resolve.resolve_traits(g, r, i.search_terms, suggester) \
            if i.search_terms else []
        plan.exposure = resolve.resolve_exposure(r, plan.subject, suggester)
        if not resolve.has_reactions(r):
            plan.notes.append("Metabolism data (Reactome reactions) isn't loaded, so the "
                              "genes that process it can't be found: run genestudy "
                              "fetch-reactome.")
        elif not any(t.kind == "molecule" for t in plan.exposure):
            plan.notes.append(f"No molecule matches {plan.subject!r} in Reactome.")
        return plan
    queries = [x for x in (i.trait, i.condition, i.lab_test, *i.search_terms) if x]
    if run_as == "carrier":
        plan.conditions = resolve.resolve_conditions(g, r, [i.condition or i.trait, *i.search_terms])
        if not plan.conditions:
            plan.notes.append(f"No ClinVar condition matches {i.condition or i.trait!r}.")
        return plan
    if run_as == "lab_result":
        if i.lab_test:
            plan.lab, near = resolve.lab_reading(g, r, i.lab_test, i.lab_value, i.lab_unit,
                                                 i.lab_direction)
            if plan.lab is None:
                plan.notes.append(f"No lab test matches {i.lab_test!r}"
                                  + (f" (similar: {', '.join(near)})" if near else "") + ".")
    plan.traits = resolve.resolve_traits(g, r, queries or [i.subject()], suggester)
    plan.conditions = resolve.resolve_conditions(
        g, r, [x for x in (i.condition, i.trait) if x] or [i.subject()])
    if not plan.traits:
        plan.notes.append(f"No GWAS trait matches {', '.join(queries or [i.subject()])}; "
                          "the run will rely on biology only.")
    exposure = i.exposure or i.nutrient or i.remedy
    if run_as == "trait_exposure" and exposure:
        plan.exposure = resolve.resolve_exposure(r, exposure, suggester)
        if not resolve.has_reactions(r):
            plan.notes.append("Metabolism data (Reactome reactions) isn't loaded, so the "
                              "exposure can't be traced: run genestudy fetch-reactome.")
        elif not any(t.kind == "molecule" for t in plan.exposure):
            plan.notes.append(f"No molecule matches {exposure!r} in Reactome.")
    return plan


# --- what the run starts from ---------------------------------------------------------

def _p(p: float | None) -> str:
    return "?" if p is None else "<1e-300" if p == 0 else f"{p:.0e}"


def gene_children(hits: list[dict], clinvar: list[match.ClinVarMatch],
                  exposure_genes: set[str]) -> list[dict]:
    """Genes where the person carries a risk allele for a confirmed trait (or a notable
    ClinVar variant for a confirmed condition), best first: ClinVar, then genes the
    exposure also touches, then risk copies carried, then the strongest p-value."""
    by: dict[str, list[dict]] = defaultdict(list)
    for h in hits:
        if h["copies"] == 0:
            continue
        for gene in split_genes(h["gene"]):
            by[gene].append(h)
    cv: dict[str, list[match.ClinVarMatch]] = defaultdict(list)
    for v in clinvar:
        for gene in split_genes(v.gene):
            cv[gene].append(v)

    def score(gene: str) -> tuple:
        hs = by.get(gene, [])
        best = min((h["p"] or 1e-300 for h in hs if h["p"] is not None), default=1.0)
        copies = sum(h["copies"] or 0 for h in {h["rsid"]: h for h in hs}.values())
        return (not cv.get(gene), gene not in exposure_genes, -copies, math.log10(best), gene)

    out = []
    for gene in sorted(set(by) | set(cv), key=score):
        reasons = [f"{v.rsid} {v.genotype}: ClinVar {v.significance} ({_first(v.conditions)})"
                   for v in cv.get(gene, [])[:2]]
        seen = set()
        for h in by.get(gene, []):
            if h["rsid"] in seen or len(seen) >= 2:
                continue
            seen.add(h["rsid"])
            copies = {None: "? risk copies", 1: "1 risk copy"}.get(h["copies"],
                                                                   f"{h['copies']} risk copies")
            reasons.append(f"{h['rsid']} {h['genotype']}: {copies} for "
                           f"{h['trait']} (p={_p(h['p'])})")
        traits = sorted({h["trait"] for h in by.get(gene, [])})
        out.append(dict(
            name=gene, type="gene", genes=[gene],
            relation="carries your variants for " + (", ".join(traits[:2]) or "this condition"),
            source="ClinVar: your variants" if cv.get(gene) else "GWAS Catalog: your variants",
            reason="; ".join(reasons)
            + ("; also in the exposure's metabolism" if gene in exposure_genes else "")))
    return out


def _first(conds: str | None) -> str:
    return "; ".join([c for c in (conds or "").split("|") if c][:2])


def genome_text(hits: list[dict], clinvar: list[match.ClinVarMatch], traits: list[str],
                conditions: list[str]) -> str:
    """The root's genome evidence: the person's variants for the confirmed terms."""
    lines = [f"Confirmed GWAS traits: {'; '.join(traits) or 'none'}",
             "GWAS (genome-wide significant; copies = risk alleles the person has):",
             "rsid | genotype | risk_allele | copies | trait | gene | or_beta | p | pmid | note"]
    seen = set()
    for h in hits:
        if (h["rsid"], h["trait"]) in seen:
            continue
        seen.add((h["rsid"], h["trait"]))
        lines.append(" | ".join(str(x) for x in (
            h["rsid"], h["genotype"], h["risk_allele"] or "?",
            "?" if h["copies"] is None else h["copies"], h["trait"], h["gene"] or "",
            h["or_beta"] if h["or_beta"] is not None else "", _p(h["p"]), h["pmid"] or "",
            h["note"] or "")))
        if len(seen) >= 40:
            lines.append(f"... {len({(x['rsid'], x['trait']) for x in hits}) - 40} more")
            break
    if len(lines) == 3:
        lines.append("(none of the person's genotyped SNPs)")
    lines.append(f"Confirmed ClinVar conditions: {'; '.join(conditions) or 'none'}")
    for v in clinvar:
        lines.append(f"{v.rsid} | {v.genotype} | {v.gene or ''} | {v.copies} copies | "
                     f"{v.significance} | {v.stars} stars | {_first(v.conditions)}")
    if conditions and not clinvar:
        lines.append("(no notable ClinVar variant carried for these conditions)")
    return "\n".join(lines)


def _clinvar_for(toolbox: Toolbox, conditions: list[str]) -> list[match.ClinVarMatch]:
    if not conditions:
        return []
    wanted = {c.lower() for c in conditions}
    return [v for v in match.find_clinvar(toolbox.genome_db, toolbox.reference_db)
            if wanted & {c.lower() for c in (v.conditions or "").split("|")}]


def seed(plan: Plan, toolbox: Toolbox) -> Seed:
    traits = [t.name for t in plan.traits if t.picked]
    conditions = [t.name for t in plan.conditions if t.picked]
    exposure = [t for t in plan.exposure if t.picked]
    conn = resolve._connect(toolbox.genome_db, toolbox.reference_db)
    hits = resolve.trait_hits(conn, traits)
    clinvar = _clinvar_for(toolbox, conditions)
    context, ex_genes = [], set()
    if exposure:
        enz, sensors = resolve.exposure_genes(toolbox.reference_db, exposure)
        ex_genes = set(enz) | set(sensors)
        ask = plan.intent.exposure or plan.intent.nutrient or plan.intent.remedy
        context.append(
            f"Exposure asked about: {ask} (matched: {', '.join(t.name for t in exposure)})"
            + (f"; enzyme genes in its metabolism: {', '.join(enz[:15])}" if enz else "")
            + (f"; nutrient-sensing regulators: {', '.join(sensors)}" if sensors else ""))
    if plan.lab:
        context.append("Measured: " + plan.lab.line()
                       + ("; outside the clinical range, so the root counts as affected"
                          if plan.lab.outside_clinical else ""))
    if plan.run_as == "goal":
        context.append("The person wants to improve this; give levers extra attention.")
    words = [w for t in traits for w in re.findall(r"[a-z]{5,}", t.lower())
             if w not in ("measurement", "levels", "trait")]
    return Seed(intent=plan.run_as,
                root_type="process" if plan.run_as == "goal" else "condition",
                traits=traits, conditions=conditions, exposure=[t.name for t in exposure],
                genome_text=genome_text(hits, clinvar, traits, conditions),
                children=gene_children(hits, clinvar, ex_genes), context=context,
                words=sorted(set(words)))


# --- intents answered without a tree ----------------------------------------------------

def answer_directly(plan: Plan, toolbox: Toolbox) -> str:
    i = plan.intent
    if plan.run_as == "out_of_scope":
        reason = plan.intake.out_of_scope_reason
        return OUT_OF_SCOPE.format(reason=f" ({reason})" if reason else "")
    if plan.run_as == "lookup":
        what = (i.gene_or_rsid or i.subject()).strip()
        if _RSID.match(what):
            return toolbox.lookup_snp(what.lower())
        return toolbox.gene_info(what.upper())
    if plan.run_as == "risk_check":
        return risk_summary(plan, toolbox)
    # carrier
    conditions = [t.name for t in plan.conditions if t.picked]
    found = _clinvar_for(toolbox, conditions)
    lines = [f"Carrier check for: {'; '.join(conditions) or i.condition or i.subject()}"]
    if not conditions:
        lines.append("No matching ClinVar condition, so nothing could be checked.")
    elif not found:
        lines.append("You carry none of the pathogenic or likely pathogenic variants on your "
                     "chip for these conditions.")
    for v in found:
        zyg = "one copy (carrier pattern)" if v.copies == 1 else f"{v.copies} copies"
        lines.append(f"- {v.rsid} in {v.gene or '?'}: {v.genotype}, {zyg}; {v.significance}, "
                     f"{v.stars} review stars")
    lines.append(CARRIER_NOTE)
    return toolbox._caveat("\n".join(lines))


RISK_NOTE = (
    "How to read this: each GWAS variant shifts risk by a small amount on average, in the "
    "populations studied (mostly European ancestry). Counting risk alleles is not a "
    "validated risk score, your chip covers only some of the known variants, and "
    "lifestyle and family history usually matter more. A ClinVar pathogenic finding is "
    "different: it can matter a lot, but consumer chips often mis-call rare variants, so "
    "confirm it with a clinical test before acting on it.")


def _effect(h: dict) -> str:
    if h.get("or_beta") is None:
        return ""
    ci = (h.get("ci") or "").lower()
    beta = any(w in ci for w in ("unit", "increase", "decrease", "sd"))
    return f", {'beta' if beta else 'odds ratio'} {h['or_beta']:g}" + (f" {h['ci']}" if h.get("ci") else "")


def risk_summary(plan: Plan, toolbox: Toolbox) -> str:
    """Intent 3: the person's variants for the confirmed traits and conditions, counted
    and listed by code. No model writes this."""
    traits = [t for t in plan.traits if t.picked]
    conditions = [t.name for t in plan.conditions if t.picked]
    conn = resolve._connect(toolbox.genome_db, toolbox.reference_db)
    lines = [f"Risk check: {plan.intent.subject()}"]
    if not traits and not conditions:
        lines.append("No matching GWAS trait or ClinVar condition was found, so nothing "
                     "could be checked.")
    for t in traits:
        hits = {h["rsid"]: h for h in reversed(resolve.trait_hits(conn, [t.name]))}  # best p kept
        hits = sorted(hits.values(), key=lambda h: h["p"] if h["p"] is not None else 1)
        known = [h for h in hits if h["copies"] is not None and not h["note"]]
        carried = sum(h["copies"] for h in known)
        lines += ["", f"{t.name} (GWAS Catalog): {len(hits)} of its {t.studies} significant "
                  f"SNPs are on your chip."]
        if known:
            lines.append(f"Where the risk allele can be read reliably ({len(known)} "
                         f"SNP{'s' if len(known) != 1 else ''}), you "
                         f"carry {carried} of {2 * len(known)} possible risk copies "
                         f"({carried / (2 * len(known)):.0%}).")
        for h in hits[:8]:
            copies = "?" if h["copies"] is None else h["copies"]
            lines.append(f"- {h['rsid']} {h['genotype']} in {h['gene'] or '?'}: {copies} of 2 "
                         f"risk copies ({h['risk_allele'] or '?'}){_effect(h)}, "
                         f"p={_p(h['p'])}, PMID {h['pmid']}"
                         + (f" [{h['note']}]" if h["note"] else ""))
        if len(hits) > 8:
            lines.append(f"- ... {len(hits) - 8} more")
    if conditions:
        found = _clinvar_for(toolbox, conditions)
        lines += ["", f"ClinVar ({'; '.join(conditions)}): "
                  + ("no pathogenic or likely pathogenic variant on your chip." if not found
                     else f"{len(found)} notable variant(s) you carry:")]
        for v in found:
            lines.append(f"- {v.rsid} in {v.gene or '?'}: {v.genotype}, {v.copies} copies; "
                         f"{v.significance}, {v.stars} review stars")
    lines += ["", RISK_NOTE]
    return toolbox._caveat("\n".join(lines))
