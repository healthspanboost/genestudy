"""Intents 5 and 6, the remedy check: "do I need more folate?", "is high-dose vitamin A
safe for me?". Code gathers what the databases say about the nutrient or remedy and the
person's variants at the genes that process it; the intervention step researches that
one remedy in PubMed (for a nutrient, only when a variant gives a reason to); code
writes the report. The result is a one-node tree, so it is saved like an investigation."""
from __future__ import annotations

import re
import sqlite3
from typing import TYPE_CHECKING

from .. import cofactors, enzymes, regulation
from ..agent.tools import Toolbox
from ..investigate import remedies
from ..investigate.synthesis import coverage
from ..investigate.tree import (ACTIONABLE, EXPANDED, NOT_RESEARCHED, Lever, Tree)
from . import resolve
from .plan import Plan, _p

if TYPE_CHECKING:
    from ..investigate.engine import Investigation

MAX_GENES = 40      # processing genes whose genotypes are looked up
TIER_NAMES = {"supported": "Supported (human studies)",
              "may_help": "May help (animal, cell or mechanistic evidence)",
              "less_effective": "Less effective", "dangerous": "Risky: talk to a doctor first"}
NOTE = ("This is research information about your genome, not medical advice. Amounts are "
        "those used in studies, never a personal dose; check with a doctor or pharmacist, "
        "especially if you take medication, are pregnant, or have a health condition.")


def _cofactor_facts(reference_db, subject: str) -> list[dict]:
    with sqlite3.connect(reference_db) as c:
        if not c.execute("SELECT 1 FROM sqlite_master WHERE name='enzyme_cofactors'").fetchone():
            return []
        try:
            nutrients, rows = cofactors.uses(c, subject)
        except sqlite3.Error:  # cofactors loaded without the reactions tables
            return []
    if not rows:
        return []
    names = ", ".join(r[0] for r in rows[:4])
    return [{"text": f"Enzymes needing {', '.join(nutrients)} work in {len(rows)} pathways "
                     f"(most reactions: {names}).", "source": "UniProt cofactors, Reactome"}]


def gather(plan: Plan, toolbox: Toolbox) -> tuple[list[dict], list[dict], list[str], str]:
    """(facts, genome evidence, genes examined, genome text) for the remedy check."""
    g, r = toolbox.genome_db, toolbox.reference_db
    subject = plan.subject
    facts: list[dict] = []
    molecules = [t for t in plan.exposure if t.picked]
    enz, sensors = resolve.exposure_genes(r, molecules)
    if enz:
        facts.append({"text": f"Genes for enzymes in the metabolism of "
                              f"{', '.join(t.name for t in molecules if t.kind == 'molecule')}: "
                              f"{', '.join(enz[:20])}" + (" ..." if len(enz) > 20 else ""),
                      "source": "Reactome"})
    for t in molecules:
        if t.kind == "sensor":
            facts.append({"text": f"Nutrient-sensing regulator: {t.name}", "source": t.source})
    facts += _cofactor_facts(r, subject)
    genes = list(dict.fromkeys([*enz, *sensors]))[:MAX_GENES]

    evidence: list[dict] = []
    lines = []
    # 1. Variants for the nutrient's own level ("folate measurement"): direct.
    traits = [t.name for t in plan.traits if t.picked]
    for h in resolve.trait_hits(resolve._connect(g, r), traits):
        if h["copies"] == 0 or any(e["rsid"] == h["rsid"] for e in evidence):
            continue
        copies = "?" if h["copies"] is None else str(h["copies"])
        evidence.append({"rsid": h["rsid"], "genotype": h["genotype"], "copies": copies,
                         "label": "direct",
                         "reason": f"{copies} risk copies for {h['trait']} near "
                                   f"{h['gene'] or '?'} (p={_p(h['p'])}, PMID {h['pmid']})"})
    # 2. The processing genes: associations whose trait mentions the nutrient.
    words = {w for w in re.findall(r"[a-z]{4,}", " ".join(
        [subject, *(t.name for t in molecules), *traits]).lower())
        if w not in ("measurement", "high", "dose", "levels", "amount")}
    found = enzymes.gene_genotypes(g, r, genes, lambda tr: any(w in tr.lower() for w in words)) \
        if genes else {}
    for gene, gg in found.items():
        for snp in gg.snps:
            for a in snp.associations:
                if a.relevant and a.copies and not any(e["rsid"] == snp.rsid for e in evidence):
                    evidence.append({"rsid": snp.rsid, "genotype": snp.genotype,
                                     "copies": str(a.copies), "label": "direct",
                                     "reason": f"{gene}, which processes it: {a.copies} copies "
                                               f"for {a.trait} (p={_p(a.p_value)})"})
        for v in gg.clinvar:
            if not any(e["rsid"] == v.rsid for e in evidence):
                evidence.append({"rsid": v.rsid, "genotype": v.genotype,
                                 "copies": str(v.copies), "label": "strong",
                                 "reason": f"{gene}: ClinVar {v.significance} (chip calls of "
                                           "rare variants are often wrong)"})
    if found:
        lines.append(enzymes.format_genotypes(found))
    if traits:
        lines.insert(0, "Level traits: " + "; ".join(traits))
    return facts, evidence, list(found), "\n\n".join(lines) or "none on this chip"


def _upper_limit(plan: Plan) -> regulation.UpperLimit | None:
    for name in (plan.intent.nutrient, plan.subject, *(t.name for t in plan.exposure)):
        if name and (u := regulation.find_upper_limit(name)):
            return u
    return None


def run(inv: "Investigation", plan: Plan, toolbox: Toolbox) -> Tree:
    from ..investigate.engine import _now, _usage_dict
    tree = Tree(question=plan.intake.question, condition=plan.subject, limits=inv.limits,
                pubmed=inv.pubmed is not None, models={}, started=_now())
    facts, evidence, genes, text = gather(plan, toolbox)
    ul = _upper_limit(plan)
    if ul:
        facts.append({"text": ul.text(), "source": "upper limits table (IOM)"})
    single = plan.run_as == "single_remedy"
    reason = ("You asked about this remedy." if single else
              f"{len(evidence)} of your variants suggest a different need." if evidence else "")
    root = tree.add(name=plan.subject, type="molecule", depth=0, genes=genes,
                    genes_with_data=genes, genome_text=text, facts=facts,
                    genome_evidence=evidence, affected="yes" if evidence else "no data",
                    reasoning=reason or "No variant on your chip suggests a different need.")
    research = single or bool(evidence)
    if research:
        lever = plan.intent.remedy or plan.subject
        root.levers = [{"lever": lever, "basis": reason, "source": "genestudy remedy check"}]
        root.status = ACTIONABLE
        lv = Lever(id="L1", lever=lever, basis=reason, source="genestudy remedy check",
                   nodes=[root.id])
        tree.levers = [lv]
        inv.on_event("tree_done", None, tree)
        if inv.pubmed is None or not inv.make_intervention:
            lv.status = NOT_RESEARCHED
        else:
            remedies._research_one(inv, tree, lv)
            tree.models["intervention"] = inv.model_names.get("intervention", "")
    else:
        root.status = EXPANDED
    tree.coverage = coverage(tree)
    tree.report = report(plan, tree, ul)
    tree.usage = {"total": _usage_dict(inv.usage),
                  **{r: _usage_dict(u) for r, u in inv.role_usage.items()}}
    tree.finished = _now()
    return tree


def _remedy_lines(r: dict) -> list[str]:
    out = [f"- **{r.get('remedy')}**" + (f" ({r['form']})" if r.get("form") else "")
           + f": evidence {r.get('verdict', '?')}."]
    studies = "; ".join(f"{s.get('finding')} ({s.get('type')}, PMID {s.get('pmid')})"
                        for s in r.get("studies") or [])
    if studies:
        out.append(f"  Studies: {studies}")
    for label, k in (("Amounts used in studies", "study_amounts"),
                     ("How to tell if it works", "monitoring"),
                     ("Medication interactions", "medication_interactions")):
        if r.get(k):
            out.append(f"  {label}: {r[k]}")
    if r.get("food_sources"):
        out.append(f"  Food sources: {', '.join(r['food_sources'])}")
    for p in r.get("personalization") or []:
        out.append(f"  Your genotype: {p.get('gene')} {p.get('rsid')} {p.get('genotype')}: "
                   f"{p.get('effect')}")
    for f in r.get("safety_flags") or []:
        out.append(f"  Safety: {f}")
    if r.get("see_doctor"):
        out.append(f"  {r['see_doctor']}")
    return out


def report(plan: Plan, tree: Tree, ul) -> str:
    """Written by code from the checked findings, so it can't add anything of its own."""
    root = tree.nodes[tree.root]
    lv = tree.levers[0] if tree.levers else None
    ev = root.genome_evidence
    subject = plan.subject
    if ev:
        genome = (f"You carry {len(ev)} variant(s) linked to {subject} levels or to genes "
                  "that process it [n0].")
    else:
        genome = (f"No variant on your chip points to a different need for {subject}; that "
                  "means no data, not proof of a normal need [n0].")
    if lv is None:
        research = "Remedies were not researched, because nothing in your genome gave a reason to."
    elif lv.status == "researched":
        tiers = [r["tier"] for r in lv.remedies]
        research = (f"Research on {lv.lever}: " + ", ".join(
            f"{tiers.count(t)} {TIER_NAMES[t].split(' (')[0].split(':')[0].lower()}"
            for t in TIER_NAMES if t in tiers) + " [L1]." if tiers
            else f"No retrieved study supported {lv.lever} [L1].")
    else:
        research = f"{lv.lever} was not researched ({lv.status.replace('_', ' ')}) [L1]."
    out = ["## Bottom line", f"{genome} {research}", "", "## Your genome"]
    out += [f"- {e['rsid']} {e['genotype']}: {e['reason']} [n0]" for e in ev] or \
           ["- No relevant variant found on your chip [n0]."]
    out += ["", "## What may help"]
    if lv and lv.remedies:
        for t, title in TIER_NAMES.items():
            items = [r for r in lv.remedies if r.get("tier") == t]
            if items:
                out.append(f"### {title}")
                for r in items:
                    out += _remedy_lines(r)
    elif lv and lv.rejected:
        out += [f"- {x['remedy']}: not supported ({x['reason']})" for x in lv.rejected]
    else:
        out.append("- Nothing researched.")
    out += ["", "## Safe upper limit",
            ul.text() + f" ({regulation.SOURCE_NOTE})" if ul else
            f"No official upper limit on file for {subject}; that is not evidence of safety."]
    out += ["", "## What we couldn't check",
            f"Examined {len(root.genes)} genes that process {subject} "
            f"and {len([t for t in plan.traits if t.picked])} level trait(s). Consumer chips "
            "cover only some variants; \"no finding\" means no data, not normal."]
    out += [f"- {n}" for n in plan.notes]
    out += ["", "## Note", NOTE]
    return "\n".join(out)
