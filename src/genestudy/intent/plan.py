"""Step 3: the deterministic plan for the main intent. Code decides which databases
answer it and what the run starts from; the person confirms before anything long runs."""
from __future__ import annotations

import re
from collections import defaultdict
from dataclasses import dataclass, field

from .. import match
from ..agent.tools import Toolbox
from ..investigate.tree import Seed
from ..pathways import split_genes
from . import resolve, shift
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
                  exposure_genes: set[str], coding: set[str] | None = None) -> list[dict]:
    """Genes where the person's variants for a confirmed trait move them away from the
    population average (see shift.py), or with a notable ClinVar variant for a confirmed
    condition. Order: ClinVar, then genes the exposure also touches, then the largest
    shift either way. Each child says whether it raises or lowers the trait, so the
    engine can seed a mix. Neighbouring genes that share their best variant are merged;
    non-coding names are dropped when `coding` (protein-coding symbols) is given."""
    snps = shift.per_snp(hits)
    by: dict[str, list[str]] = defaultdict(list)
    for rsid, v in snps.items():
        if v["direction"] is None:
            continue
        if v["shift"] is not None and abs(v["shift"]) < shift.MIN_SHIFT:
            continue  # typical genotype
        for gene in split_genes(v["hits"][0]["gene"]):
            if coding is None or gene in coding:
                by[gene].append(rsid)
    cv: dict[str, list[match.ClinVarMatch]] = defaultdict(list)
    for v in clinvar:
        for gene in split_genes(v.gene):
            cv[gene].append(v)

    def best(gene: str) -> str | None:
        rs = by.get(gene) or []
        return max(rs, key=lambda r: (snps[r]["shift"] is not None,
                                      abs(snps[r]["shift"] or 0)), default=None)

    groups: dict[str, list[str]] = defaultdict(list)  # best variant -> genes sharing it
    for gene in sorted(set(by) | set(cv)):
        groups[best(gene) if not cv.get(gene) else f"clinvar:{gene}"].append(gene)

    def score(key: str) -> tuple:
        genes = groups[key]
        v = snps.get(key)
        size_ = abs(v["shift"]) if v and v["shift"] is not None else -1
        return (not any(cv.get(g) for g in genes), not (set(genes) & exposure_genes),
                -size_, ",".join(genes))

    out = []
    for key in sorted(groups, key=score):
        genes = groups[key]
        v = snps.get(key)
        reasons = [f"{c.rsid} {c.genotype}: ClinVar {c.significance} ({_first(c.conditions)})"
                   for g in genes for c in cv.get(g, [])[:2]]
        if v:
            reasons.append(_snp_line(key, v))
            for r in sorted(set(by[genes[0]]) - {key},
                            key=lambda r: -abs(snps[r]["shift"] or 0))[:1]:
                reasons.append(_snp_line(r, snps[r]))
        traits = sorted({h["trait"] for g in genes for r in by.get(g, [])
                         for h in snps[r]["hits"]})
        d = None if not v else "raises" if v["direction"] > 0 else "lowers"
        out.append(dict(
            name=" / ".join(genes), type="gene", genes=genes, direction=d,
            rsids=sorted({r for g in genes for r in by.get(g, [])}
                         | {c.rsid for g in genes for c in cv.get(g, [])}),
            shift=v["shift"] if v else None,
            relation=(f"your variants {d} " if d else "carries your variants for ")
            + (", ".join(traits[:2]) or "this condition"),
            source="ClinVar: your variants" if any(cv.get(g) for g in genes)
            else "GWAS Catalog: your variants",
            reason="; ".join(reasons)
            + ("; also in the exposure's metabolism" if set(genes) & exposure_genes else "")))
    return out


def _snp_line(rsid: str, v: dict) -> str:
    h = next((h for h in v["hits"] if h.get("freq") is not None), v["hits"][0])
    d = "raises" if v["direction"] > 0 else "lowers"
    size_ = f"shift {v['shift']:+.3f} vs average" if v["shift"] is not None \
        else "size not comparable"
    common = f"; {h['freq']:.0%} of people carry {h['risk_allele']}" if h.get("freq") else ""
    return (f"{rsid} {h['genotype']}: your genotype {d} {h['trait']} ({size_}{common}; "
            f"p={_p(h['p'])})")


def _coding(conn) -> set[str] | None:
    """Protein-coding gene symbols, if the genes table is loaded."""
    try:
        got = {r[0] for r in conn.execute(
            "SELECT symbol FROM ref.genes WHERE gene_type = 'protein-coding'")}
    except Exception:
        return None
    return got or None


def _first(conds: str | None) -> str:
    return "; ".join([c for c in (conds or "").split("|") if c][:2])


def genome_text(hits: list[dict], clinvar: list[match.ClinVarMatch], traits: list[str],
                conditions: list[str]) -> str:
    """The root's genome evidence: the person's variants for the confirmed terms."""
    lines = [f"Confirmed GWAS traits: {'; '.join(traits) or 'none'}",
             "GWAS (genome-wide significant; copies = copies of the effect allele the person "
             "has; vs average = whether their genotype raises or lowers the trait compared "
             "with an average person, and by how much: SD units or ln OR, ~0 = typical):",
             "rsid | genotype | effect_allele | copies | allele_freq | trait | gene | effect | "
             "vs average | p | pmid | note"]
    seen = set()
    for h in hits:
        if (h["rsid"], h["trait"]) in seen:
            continue
        seen.add((h["rsid"], h["trait"]))
        d, sh = shift.of_hit(h)
        vs = "?" if d is None and sh is None else "typical" if not d or (
            sh is not None and abs(sh) < shift.MIN_SHIFT) else \
            f"{'raises' if d > 0 else 'lowers'}" + (f" {sh:+.3f}" if sh is not None else "")
        lines.append(" | ".join(str(x) for x in (
            h["rsid"], h["genotype"], h["risk_allele"] or "?",
            "?" if h["copies"] is None else h["copies"],
            f"{h['freq']:.2f}" if h.get("freq") else "?", h["trait"], h["gene"] or "",
            f"{h['or_beta']:g} {h.get('ci') or ''}".strip() if h["or_beta"] is not None else "",
            vs, _p(h["p"]), h["pmid"] or "", h["note"] or "")))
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
    shift.fill_frequencies(conn, hits)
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
                children=gene_children(hits, clinvar, ex_genes, _coding(conn)),
                context=context,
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
