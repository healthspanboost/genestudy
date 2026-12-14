"""The synthesis step: turn the finished tree into the person's report."""
from __future__ import annotations

import json
import re
from typing import TYPE_CHECKING

from . import prompts
from .tree import ERROR, PENDING, PRUNED, VISITED, Tree

if TYPE_CHECKING:
    from .engine import Investigation

_REF = re.compile(r"\[((?:n|L)\d+)\]")


def coverage(tree: Tree) -> dict:
    """Counts the report quotes, so 'no finding' reads as 'no data'."""
    examined = [n for n in tree.nodes.values() if n.status not in (PENDING, PRUNED, VISITED)]
    genes = sorted({g for n in examined for g in n.genes})
    with_data = sorted({g for n in examined for g in n.genes_with_data})
    pruned: dict[str, int] = {}
    for n in tree.nodes.values():
        if n.status == PRUNED:
            reason = n.prune_reason.split(" (")[0]
            pruned[reason] = pruned.get(reason, 0) + 1
    return {"nodes_examined": len(examined), "genes_examined": len(genes),
            "genes_with_variants_on_chip": len(with_data), "genes_without_data": len(genes) - len(with_data),
            "pruned": pruned, "errors": sum(n.status == ERROR for n in tree.nodes.values()),
            "levers": len(tree.levers),
            "levers_researched": sum(lv.status == "researched" for lv in tree.levers),
            "pubmed": tree.pubmed}


def compact(tree: Tree) -> dict:
    """What the synthesis model sees: content, not run details. Examined nodes in full;
    pruned and already-visited ones as names grouped by reason; levers not researched
    as names only. The full record stays in tree.json and tree.html."""
    nodes, skipped, visited = [], {}, []
    # Variants an examined node read, so a gene cut from the search whose variants were
    # read anyway is reported as such, not as unchecked.
    read: dict[str, list[str]] = {}
    for n in tree.nodes.values():
        if n.status not in (PENDING, PRUNED, VISITED):
            for e in n.genome_evidence:
                if e.get("rsid") and n.id not in read.setdefault(e["rsid"], []):
                    read[e["rsid"]].append(n.id)
    gene_rsids = tree.seed.gene_rsids if tree.seed else {}

    def read_note(name: str) -> str | None:
        rs = [r for r in gene_rsids.get(name, []) if r in read]
        if not rs:
            return None
        where = sorted({i for r in rs for i in read[r]}, key=lambda i: int(i[1:]))
        return f"{', '.join(rs)} read at {', '.join(f'[{i}]' for i in where)}"

    read_only: list[str] = []
    for n in tree.nodes.values():
        if n.status == PRUNED and (note := read_note(n.name)):
            read_only.append(f"{n.name} [{n.id}]: {note}")
            continue
        if n.status == PRUNED:
            reason = n.prune_reason.split(" (")[0]
            skipped.setdefault(reason, []).append(f"{n.name} [{n.id}, under {n.parent}]")
            continue
        if n.status == VISITED:
            visited.append(f"{n.name} [{n.id}] = {n.same_as}")
            continue
        d = {"id": n.id, "name": n.name, "type": n.type, "parent": n.parent,
             "status": n.status}
        if n.relation:
            d["relation"] = n.relation
        d.update(genes=n.genes, facts=n.facts, genome_evidence=n.genome_evidence,
                 affected=n.affected, fixed_in_dna=n.fixed_in_dna, reasoning=n.reasoning,
                 levers=[l.get("lever_id") or l.get("lever") for l in n.levers])
        if n.error:
            d["error"] = n.error
        nodes.append(d)
    levers, other = [], {}
    for lv in tree.levers:
        if lv.status != "researched":
            other.setdefault(lv.prune_reason.split(" (")[0] or lv.status.replace("_", " "),
                             []).append(f"{lv.lever} [{lv.id}]")
            continue
        levers.append({"id": lv.id, "lever": lv.lever, "basis": lv.basis, "nodes": lv.nodes,
                       "remedies": [{k: v for k, v in r.items() if k != "unretrieved_citations"}
                                    for r in lv.remedies],
                       "rejected": lv.rejected})
    out = {"nodes": nodes, "not_examined": skipped, "already_visited": visited,
           "levers": levers, "levers_not_researched": other}
    others = []
    for g in tree.seed.other_genes if tree.seed else []:
        if (n := tree.find(g)) and n.status not in (PENDING, PRUNED, VISITED):
            continue  # reached and examined by another path
        if note := read_note(g):
            read_only.append(f"{g}: {note}")
        else:
            others.append(g)
    if read_only:
        out["variants_read_gene_not_explored"] = read_only
    if others:
        out["more_genes_with_your_risk_alleles"] = {"count": len(others), "first": others[:15]}
    return out


def message(tree: Tree) -> str:
    l = tree.limits
    return (f"Question: {tree.question}\n"
            f"Limits: depth {l.depth}, {l.nodes} nodes, {l.breadth} children per node"
            + (f"; stopped early by: {tree.stopped}" if tree.stopped else "") + "\n"
            f"Coverage: {json.dumps(tree.coverage)}\n"
            + ("" if tree.pubmed else "PubMed was turned off: remedies were not researched.\n")
            + f"Tree:\n{json.dumps(compact(tree), ensure_ascii=False)}")


def check(tree: Tree, report: str) -> list[str]:
    known = set(tree.nodes) | {lv.id for lv in tree.levers}
    issues = [f"reference [{r}] is not in the tree" for r in sorted(set(_REF.findall(report)))
              if r not in known]
    for section in ("Bottom line", "What may help", "What we couldn't check"):
        if not re.search(rf"^#+\s*{re.escape(section)}", report, re.M | re.I):
            issues.append(f"missing section: {section}")
    return issues + tier_issues(tree, report)


_TIER_WORDS = {"supported": "supported", "may help": "may_help",
               "less effective": "less_effective", "dangerous": "dangerous",
               "risky": "dangerous"}


def _tiers_in(line: str, label_only: bool = False) -> set[str]:
    """Tier words in a line; with `label_only`, only as a label: in brackets or bold, or
    before a colon ("(supported)", "**may help**", "Dangerous:"), not in a sentence."""
    low = line.lower()
    pat = (r"(?:[(\[*]\s*{w}\b|\b{w}\s*(?:[)\]:]|\*\*))" if label_only else r"\b{w}\b")
    return {t for w, t in _TIER_WORDS.items() if re.search(pat.format(w=w), low)}


def tier_issues(tree: Tree, report: str) -> list[str]:
    """Remedies shown under a tier other than their final one. A remedy's tier is read
    from its own line if that names one, else from the latest heading or bold label
    that does. Remedies named differently in the report aren't checked."""
    m = re.search(r"^#+\s*What may help\s*$(.*?)(?=^## |\Z)", report, re.M | re.S | re.I)
    if not m:
        return []
    final = {r["remedy"].lower(): r["tier"] for lv in tree.levers for r in lv.remedies
             if r.get("remedy") and r.get("tier")}
    issues, label = [], set()
    for line in m.group(1).splitlines():
        stripped = line.strip().lstrip("-* ").strip()
        names = [n for n in final if n and n in line.lower()]
        if not names and (line.lstrip().startswith("#") or stripped.startswith("**")
                          or line.strip().startswith("**")):
            if found := _tiers_in(line):
                label = found
            continue
        for n in names:
            shown = _tiers_in(line, label_only=True) or label
            if shown and final[n] not in shown:
                issues.append(f"'{n}' appears as {'/'.join(sorted(shown))} but its checked tier "
                              f"is {final[n]}")
    return sorted(set(issues))


def bottom_line(report: str) -> str:
    m = re.search(r"^#+\s*Bottom line\s*$(.*?)(?=^#)", report + "\n#", re.M | re.S | re.I)
    return (m.group(1) if m else report[:600]).strip()


def write(inv: "Investigation", tree: Tree) -> None:
    from .engine import _usage_dict
    tree.coverage = coverage(tree)
    if not inv.make_synthesis:
        return
    provider = None
    try:
        provider = inv.make_synthesis()
        provider.start(prompts.SYNTHESIS_SYSTEM, [])
        provider.add_user(message(tree))
        step = provider.step()
        if step.stopped:
            raise RuntimeError(step.stopped)
        tree.report = step.text.strip()
        tree.report_issues = check(tree, tree.report)
    except Exception as e:
        tree.report_issues = [f"report not written: {type(e).__name__}: {e}"]
    finally:
        u = getattr(provider, "usage", None)
        if u is not None:
            inv.usage += u
            inv.role_usage["synthesis"] += u
        tree.models["synthesis"] = inv.model_names.get("synthesis", "")
