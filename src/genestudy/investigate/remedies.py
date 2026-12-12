"""The intervention step: research each lever flagged by the tree against PubMed, then
apply code-enforced rules so tiers don't rest on the model's word alone."""
from __future__ import annotations

import copy
from concurrent.futures import ThreadPoolExecutor
from typing import TYPE_CHECKING

from ..agent.tools import SPECS as TOOL_SPECS
from ..pubmed import SPECS as PUBMED_SPECS
from . import prompts
from .tree import (ACTIONABLE, ERROR, NOT_RESEARCHED, PRUNED, RESEARCHED, Lever, Node, Tree,
                   key)

if TYPE_CHECKING:
    from .engine import Investigation

GENOME_TOOLS = ("lookup_snp", "search_trait", "gene_info", "upper_limit")
DOCTOR_NOTE = "Talk to your doctor before trying this."
_STRENGTH = {"strong": 0, "direct": 1, "weak": 2}


def _node_strength(node: Node) -> int:
    return min((_STRENGTH.get(e.get("label"), 3) for e in node.genome_evidence), default=3)


def collect_levers(tree: Tree) -> list[Lever]:
    """One Lever per distinct lever on actionable nodes, best-evidenced nodes first."""
    nodes = sorted((n for n in tree.nodes.values() if n.status == ACTIONABLE),
                   key=lambda n: (_node_strength(n), n.depth, int(n.id[1:])))
    by_key: dict[str, Lever] = {}
    for n in nodes:
        for item in n.levers:
            name = (item.get("lever") or "").strip()
            if not name:
                continue
            lv = by_key.get(key(name))
            if lv is None:
                lv = by_key[key(name)] = Lever(id=f"L{len(by_key) + 1}", lever=name,
                                               basis=item.get("basis") or "",
                                               source=item.get("source") or "")
            if n.id not in lv.nodes:
                lv.nodes.append(n.id)
            item["lever_id"] = lv.id
    return list(by_key.values())


def apply_rules(remedy: dict, retrieved: set[str], upper_limit_checked: bool
                ) -> tuple[dict | None, str]:
    """Returns (remedy with rules applied, or None if rejected; note of what changed)."""
    r = copy.deepcopy(remedy)
    notes = []
    kept, dropped = [], []
    for s in r.get("studies") or []:
        pmid = "".join(ch for ch in str(s.get("pmid", "")) if ch.isdigit())
        (kept if pmid in retrieved else dropped).append({**s, "pmid": pmid})
    r["studies"] = kept
    if dropped:
        r["unretrieved_citations"] = sorted({s["pmid"] for s in dropped})
        notes.append(f"dropped {len(dropped)} citation(s) not retrieved in this run")
    if not any(s.get("direction") == "for" for s in kept):
        return None, "; ".join(notes + ["no retrieved study supports it"])
    tier = r.get("tier")
    human_for = any(s.get("type") in prompts.HUMAN_STUDY_TYPES and s.get("direction") == "for"
                    for s in kept)
    if tier == "supported" and not human_for:
        tier = "may_help"
        notes.append("supported -> may help: no human study in favour was retrieved")
    if tier in ("supported", "may_help") and r.get("verdict") == "contradicted":
        tier = "less_effective"
        notes.append("contradicted by the best human evidence -> less effective")
    if tier == "may_help" and not r.get("safe_at_ordinary_doses"):
        tier = "dangerous"
        notes.append("may help, but not known safe at ordinary doses -> dangerous")
    r["tier"] = tier
    if tier == "dangerous":
        r["see_doctor"] = DOCTOR_NOTE
    ul = r.get("upper_limit") or {}
    if ul.get("value") and not upper_limit_checked:
        r["upper_limit"] = {"value": "", "source": ""}
        notes.append("upper limit removed: not taken from the upper_limit tool")
    r["rule_notes"] = notes
    return r, "; ".join(notes)


def _path_evidence(tree: Tree, lever: Lever) -> str:
    lines = []
    for nid in lever.nodes:
        for n in tree.path(tree.nodes[nid]):
            for e in n.genome_evidence:
                line = (f"- {n.name}: {e.get('rsid')} {e.get('genotype')} "
                        f"(copies {e.get('copies')}): {e.get('label')}, {e.get('reason')}")
                if line not in lines:
                    lines.append(line)
    return "\n".join(lines) or "none on this chip"


def research(inv: "Investigation", tree: Tree) -> None:
    """Fill tree.levers. Without PubMed, levers are listed but not researched."""
    tree.levers = collect_levers(tree)
    if not inv.make_intervention:
        return
    if inv.pubmed is None:
        for lv in tree.levers:
            lv.status = NOT_RESEARCHED
        return
    for lv in tree.levers[inv.limits.levers:]:
        lv.status, lv.prune_reason = PRUNED, f"lever limit ({inv.limits.levers})"
    todo = tree.levers[:inv.limits.levers]
    with ThreadPoolExecutor(max(1, inv.limits.workers)) as pool:
        list(pool.map(lambda lv: _research_one(inv, tree, lv), todo))


def _research_one(inv: "Investigation", tree: Tree, lv: Lever) -> None:
    from .engine import tool_loop, _usage_dict
    if inv._over_budget():
        lv.status, lv.prune_reason = PRUNED, f"cost ceiling (${inv.limits.max_cost:.2f})"
        return
    lv.model = inv.model_names.get("intervention", "")
    specs = [s for s in TOOL_SPECS if s["name"] in GENOME_TOOLS] + PUBMED_SPECS
    searches = 0

    def allow(call):
        nonlocal searches
        if call.name == "pubmed_search":
            if searches >= inv.limits.searches:
                return (f"PubMed search limit ({inv.limits.searches}) reached; use what you "
                        "have and return your final structured answer.")
            searches += 1
        return None

    def run_tool(call):
        if call.name in {s["name"] for s in PUBMED_SPECS}:
            with inv._pubmed_lock:
                return inv.pubmed.run(call.name, call.args)
        if call.name not in GENOME_TOOLS:
            return f"Unknown tool {call.name!r}.", True
        return inv.toolbox.run(call.name, call.args)

    provider = None
    try:
        provider = inv.make_intervention()
        provider.start(prompts.INTERVENTION_SYSTEM.format(max_searches=inv.limits.searches),
                       specs, prompts.INTERVENTION_SCHEMA)
        first = tree.nodes[lv.nodes[0]]
        provider.add_user(prompts.INTERVENTION_USER.format(
            question=tree.question, path=" -> ".join(n.name for n in tree.path(first)),
            lever=lv.lever, basis=lv.basis, source=lv.source,
            evidence=_path_evidence(tree, lv)))
        out = tool_loop(provider, run_tool, inv.limits.lever_tool_calls, [], lv.tool_calls,
                        allow)
        checked = any(c["name"] == "upper_limit" for c in lv.tool_calls)
        for r in out.get("remedies") or []:
            kept, why = apply_rules(r, inv.pubmed.retrieved, checked)
            if kept is None:
                lv.rejected.append({"remedy": r.get("remedy", ""), "reason": why})
            else:
                lv.remedies.append(kept)
        lv.notes = out.get("notes") or ""
        lv.status = RESEARCHED
    except Exception as e:
        lv.status, lv.error = ERROR, f"{type(e).__name__}: {e}"
    finally:
        u = getattr(provider, "usage", None)
        lv.usage = _usage_dict(u)
        with inv._lock:
            if u is not None:
                inv.usage += u
                inv.role_usage["intervention"] += u
            inv.on_event("lever", lv, tree)
