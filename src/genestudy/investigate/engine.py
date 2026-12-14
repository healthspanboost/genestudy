"""The investigation engine. Code runs the recursion: it keeps the tree, enforces the
limits, detects cycles, looks up the person's genotypes, and calls the model once per
node with the node prompt. The model judges one node at a time."""
from __future__ import annotations

import json
import re
import threading
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from dataclasses import asdict
from datetime import datetime, timezone
from typing import Callable

from .. import enzymes
from ..agent.models import Usage
from ..agent.providers import Provider, ToolCall
from ..agent.tools import SPECS as TOOL_SPECS, Toolbox
from ..pubmed import SPECS as PUBMED_SPECS, PubMedTools
from . import prompts, remedies, synthesis
from .tree import (ACTIONABLE, ERROR, EXPANDED, FIXED_IN_DNA, NO_DATA, NOT_AFFECTED, PENDING,
                   PRUNED, VISITED, Limits, Node, Seed, Tree)

# Database tools a node may use. Genotype lookups are done by code, not the model.
NODE_TOOLS = ("trace_metabolism", "cofactor_uses", "gene_info", "gene_regulators",
              "nutrient_sensors")
_PMID = re.compile(r"PMID[:\s#]*(\d{4,9})", re.I)
_SYMBOL = re.compile(r"^[A-Z0-9][A-Z0-9-]{1,14}$")


def _now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _usage_dict(u: Usage | None) -> dict:
    if u is None:
        return {}
    d = asdict(u)
    d["unpriced"] = sorted(d["unpriced"])
    return d


def parse_json(text: str) -> dict:
    """The model's final answer. Tolerates code fences that some local models add."""
    t = text.strip()
    if t.startswith("```"):
        t = re.sub(r"^```\w*\s*|\s*```$", "", t)
    return json.loads(t)


def tool_loop(provider: Provider, run_tool: Callable[[ToolCall], tuple[str, bool]],
              max_calls: int, outputs: list[str], log: list[dict],
              allow: Callable[[ToolCall], str | None] = lambda call: None) -> dict:
    """Run the model with tools until it returns its structured answer. Calls beyond
    `max_calls`, or refused by `allow` (which returns a reason), are not run; the model
    is told why. Tool outputs are appended to `outputs`, calls to `log`."""
    used = 0
    for _ in range(max_calls + 3):
        step = provider.step()
        if step.stopped:
            raise RuntimeError(step.stopped)
        if not step.tool_calls:
            return parse_json(step.text)
        results = []
        for call in step.tool_calls:
            refused = prompts.TOOL_LIMIT_NOTE if used >= max_calls else allow(call)
            if refused:
                results.append((call, refused, True))
                continue
            used += 1
            out, err = run_tool(call)
            outputs.append(out)
            log.append({"name": call.name, "args": call.args, "error": err})
            results.append((call, out, err))
        provider.add_tool_results(results)
    raise RuntimeError("no final answer after the tool limit")


class Investigation:
    def __init__(self, toolbox: Toolbox, make_provider: Callable[[], Provider],
                 limits: Limits | None = None, pubmed: PubMedTools | None = None,
                 on_event: Callable[[str, object, Tree], None] | None = None,
                 model_name: str = "",
                 make_intervention: Callable[[], Provider] | None = None,
                 make_synthesis: Callable[[], Provider] | None = None,
                 model_names: dict[str, str] | None = None):
        """`make_provider` builds a fresh provider per node; `make_intervention` and
        `make_synthesis` do the same for the later steps (None skips that step)."""
        self.toolbox, self.make_provider = toolbox, make_provider
        self.make_intervention, self.make_synthesis = make_intervention, make_synthesis
        self.limits = limits or Limits()
        self.pubmed = pubmed
        self.on_event = on_event or (lambda kind, node, tree: None)
        self.model_names = {"node": model_name, **(model_names or {})}
        self.model_name = self.model_names["node"]
        self.usage = Usage()
        self.role_usage: dict[str, Usage] = defaultdict(Usage)
        self._lock = threading.Lock()         # tree usage and events
        self._pubmed_lock = threading.Lock()  # one PubMed request at a time (rate limit, cache)
        self.specs = [s for s in TOOL_SPECS if s["name"] in NODE_TOOLS] + \
            (PUBMED_SPECS if pubmed else [])

    # --- the search ------------------------------------------------------------------
    def run(self, condition: str, question: str | None = None,
            seed: Seed | None = None) -> Tree:
        """`seed` (from the intent layer) gives the root its genome evidence, verified
        gene children from the person's own variants, and context for every node."""
        tree = Tree(question=question or condition, condition=condition, limits=self.limits,
                    pubmed=self.pubmed is not None, models={"node": self.model_name},
                    seed=seed, started=_now())
        root_type = seed.root_type if seed else "condition"
        queue = [tree.add(name=condition, type=root_type, depth=0)]
        done = 0
        while queue:
            # Best-first: the most promising nodes anywhere in the tree go next, a batch
            # (one per worker) at a time, so strong chains go deep before weak branches.
            queue.sort(key=lambda n: (self.priority(tree, n), int(n.id[1:])))
            take, queue = queue[:max(1, self.limits.workers)], queue[max(1, self.limits.workers):]
            batch = []
            for node in take:
                if done + len(batch) >= self.limits.nodes:
                    self._prune(tree, node, f"node limit ({self.limits.nodes})")
                elif self._over_budget():
                    self._prune(tree, node, f"cost ceiling (${self.limits.max_cost:.2f})")
                else:
                    batch.append(node)
            if not batch:
                for node in queue:  # a limit was reached: the rest stay unexamined
                    self._prune(tree, node, f"node limit ({self.limits.nodes})"
                                if done >= self.limits.nodes else
                                f"cost ceiling (${self.limits.max_cost:.2f})")
                break
            with ThreadPoolExecutor(max(1, self.limits.workers)) as pool:
                list(pool.map(lambda n: self._investigate(tree, n), batch))
            done += len(batch)
            for node in batch:  # in priority order, so results don't depend on thread timing
                if self._decide(tree, node):
                    queue += self._add_children(tree, node)
                self.on_event("decided", node, tree)
        if tree.count(PRUNED) and not tree.stopped:
            reasons = {n.prune_reason.split(" (")[0] for n in tree.nodes.values()
                       if n.status == PRUNED and not n.prune_reason.startswith(
                           ("unverified", "breadth", "depth"))}
            tree.stopped = ", ".join(sorted(reasons))
        self.on_event("tree_done", None, tree)
        remedies.research(self, tree)
        if self.make_intervention:
            tree.models["intervention"] = self.model_names.get("intervention", "")
        self.on_event("writing", None, tree)
        synthesis.write(self, tree)
        tree.usage = {"total": _usage_dict(self.usage),
                      **{r: _usage_dict(u) for r, u in self.role_usage.items()}}
        tree.finished = _now()
        return tree

    # How promising a waiting node is; lower goes first. Weights: genome evidence
    # dominates, a seeded gene gets a bonus, then sibling rank, and each level of depth
    # costs a little, so one chain can't take the whole budget.
    EVIDENCE_WEIGHT, SEED_BONUS, RANK_WEIGHT, DEPTH_WEIGHT = 3.0, 2.0, 1.0, 2.0

    @staticmethod
    def strength(node: Node) -> int:
        """0 strong, 1 direct, 2 weak, 3 none: from the model's labels once examined,
        from the seed's source before that."""
        if node.genome_evidence:
            return remedies._node_strength(node)
        if node.seeded:
            return 0 if node.source.startswith("ClinVar") else 1
        return 3

    def priority(self, tree: Tree, node: Node) -> float:
        """The best genome evidence anywhere on the node's path (molecules and processes
        carry no genotype, so they don't weaken a chain), then the bonuses above."""
        evidence = min(self.strength(n) for n in tree.path(node)[1:]) if node.depth else 0
        node.priority = (self.EVIDENCE_WEIGHT * evidence
                         + self.RANK_WEIGHT * ((node.rank or 9) - 1)
                         + self.DEPTH_WEIGHT * node.depth
                         - (self.SEED_BONUS if node.seeded else 0))
        return node.priority

    def _over_budget(self) -> bool:
        return self.limits.max_cost is not None and self.usage.cost >= self.limits.max_cost

    def _prune(self, tree: Tree, node: Node, reason: str) -> None:
        node.status, node.prune_reason = PRUNED, reason

    def _decide(self, tree: Tree, node: Node) -> bool:
        """Set the node's status from its assessment. True if its children are explored."""
        if node.status != PENDING:  # error, or pruned by the budget inside a batch
            return False
        lever = ACTIONABLE if node.levers else EXPANDED
        if node.depth == 0:
            node.status = lever
            return True
        if node.affected != "yes" and (rsids := self.evidence_rsids(node)):
            node.reasoning = (f"{node.reasoning} [Code: counted as affected; the model labelled "
                              f"{', '.join(rsids)} strong or direct evidence.]").strip()
            node.affected = "yes"
        if node.affected == "yes":
            if node.fixed_in_dna and not node.levers:
                node.status = FIXED_IN_DNA
                return False
            node.status = lever
            return True
        if node.affected == "no":
            node.status = NOT_AFFECTED
            return False
        # "no data": a gene with nothing on the chip is a dead end; a molecule or
        # process has no genotype of its own, so its requirements are still explored.
        if node.genes:
            node.status = NO_DATA
            return False
        node.status = lever
        return True

    @staticmethod
    def evidence_rsids(node: Node) -> list[str]:
        """rsIDs the model labelled strong or direct, where the person carries the allele
        (copies not 0) and code really showed the rsID to the model (one not in the
        node's genome text is ignored: the model may not invent evidence)."""
        return [e["rsid"] for e in node.genome_evidence
                if e.get("label") in ("strong", "direct") and e.get("rsid")
                and str(e.get("copies", "")).strip() not in ("0", "0 copies")
                and re.search(rf"\b{re.escape(e['rsid'])}\b", node.genome_text)]

    def _add_children(self, tree: Tree, parent: Node) -> list[Node]:
        queued: list[Node] = []
        proposed = sorted(parent.proposed, key=lambda c: (c.get("rank") or 99))
        if parent.depth == 0 and tree.seed and tree.seed.children:
            queued += self._add_seeded(tree, parent)
            seeded = {g for n in queued for g in n.genes}
            for c in proposed:  # the model's child for a gene already seeded is the same node
                genes = {g.strip().upper() for g in c.get("genes") or []}
                if genes and genes <= seeded:
                    same = next(n for n in queued if genes & set(n.genes))
                    c["_same_as"] = same.id
        seeded_count = len(queued)
        for c in proposed:
            name = (c.get("name") or "").strip()
            if not name:
                continue
            genes = [g.strip().upper() for g in c.get("genes") or []
                     if _SYMBOL.match(g.strip().upper())]
            verified = bool(c.get("verified")) and "model knowledge" not in \
                (c.get("source") or "").lower()
            kw = dict(name=name, type=c.get("type") or "process", depth=parent.depth + 1,
                      parent=parent.id, relation=c.get("relation") or "", genes=genes,
                      source=c.get("source") or "", verified=verified, rank=c.get("rank"),
                      rank_reason=c.get("reason") or "")
            if c.get("_same_as"):
                tree.add(**kw, status=VISITED, same_as=c.pop("_same_as"))
            elif same := tree.find(name):
                tree.add(**kw, status=VISITED, same_as=same.id)
            elif not verified:
                tree.add(**kw, status=PRUNED, prune_reason="unverified lead")
            elif parent.depth + 1 > self.limits.depth:
                tree.add(**kw, status=PRUNED, prune_reason=f"depth limit ({self.limits.depth})")
            elif len(queued) - seeded_count >= self.limits.breadth:
                tree.add(**kw, status=PRUNED,
                         prune_reason=f"breadth limit ({self.limits.breadth}; rank {c.get('rank')})")
            else:
                queued.append(tree.add(**kw))
        return queued

    @staticmethod
    def seed_mix(children: list[dict], n: int) -> list[dict]:
        """The seeds to examine: a guaranteed mix of genes that lower the trait (a third,
        at least one) and the rest (raise it, or ClinVar), each side in its own order.
        A side that runs short is filled from the other."""
        low = [c for c in children if c.get("direction") == "lowers"]
        rest = [c for c in children if c.get("direction") != "lowers"]
        pick = low[:max(1, n // 3) if n > 1 else 0]
        pick += rest[:n - len(pick)]
        pick += [c for c in low if c not in pick][:n - len(pick)]
        return sorted(pick, key=children.index)

    def _add_seeded(self, tree: Tree, root: Node) -> list[Node]:
        """Gene children found by code in the person's variants for the confirmed terms.
        Verified by construction; the best `limits.seeds` are expanded, the rest pruned."""
        queued = []
        # Runners-up (one seed limit's worth) stay visible as pruned nodes; genes beyond
        # that are only listed, so a trait with hundreds of hits doesn't flood the tree.
        keep = 2 * self.limits.seeds
        chosen = self.seed_mix(tree.seed.children, self.limits.seeds)
        ordered = chosen + [c for c in tree.seed.children if c not in chosen]
        tree.seed.gene_rsids.update({c["name"]: c["rsids"] for c in ordered if c.get("rsids")})
        tree.seed.other_genes = [c["name"] for c in ordered[keep:]] + \
            [g for g in tree.seed.other_genes if g not in {c["name"] for c in ordered}]
        tree.seed.children = ordered[:keep]
        for i, c in enumerate(tree.seed.children, 1):
            kw = dict(name=c["name"], type=c.get("type", "gene"), depth=1, parent=root.id,
                      seeded=True,
                      relation=c.get("relation", ""), genes=c.get("genes", []),
                      source=c.get("source", ""), verified=True, rank=i,
                      rank_reason=c.get("reason", ""))
            if same := tree.find(c["name"]):
                tree.add(**kw, status=VISITED, same_as=same.id)
            elif 1 > self.limits.depth:
                tree.add(**kw, status=PRUNED, prune_reason=f"depth limit ({self.limits.depth})")
            elif len(queued) >= self.limits.seeds:
                tree.add(**kw, status=PRUNED,
                         prune_reason=f"seed limit ({self.limits.seeds}; rank {i})")
            else:
                queued.append(tree.add(**kw))
        return queued

    # --- one node ----------------------------------------------------------------
    def genome_evidence(self, tree: Tree, node: Node) -> str:
        """The person's genotypes for this node, looked up by code."""
        if node.depth == 0:
            if tree.seed and (tree.seed.traits or tree.seed.conditions):
                return self.toolbox._caveat(tree.seed.genome_text)
            return self.toolbox.search_trait(node.name)
        if not node.genes:
            return "Not a gene: no genotype applies directly (its genes appear as children)."
        if "gwas_associations" not in self.toolbox._tables():
            return self.toolbox._caveat("No GWAS data loaded.")
        extra = " ".join(tree.seed.words) if tree.seed else ""
        words = {w for w in re.findall(r"[a-z]{5,}", f"{tree.question} {node.name} {extra}".lower())}
        found = enzymes.gene_genotypes(self.toolbox.genome_db, self.toolbox.reference_db,
                                       node.genes, lambda t: any(w in t.lower() for w in words))
        node.genes_with_data = [g for g, f in found.items() if f.snps or f.clinvar]
        return self.toolbox._caveat(enzymes.format_genotypes(found).replace(
            "Your genotype at these enzymes", "Genotype at this node's genes").replace(
            "trait about molecules in this pathway", "trait mentions this node or question"))

    def _message(self, tree: Tree, node: Node) -> str:
        path = " -> ".join(n.name for n in tree.path(node))
        rel = f", {node.relation} {tree.nodes[node.parent].name}" if node.parent else ""
        genes = f"; genes: {', '.join(node.genes)}" if node.genes else ""
        msg = prompts.NODE_USER.format(question=tree.question, path=path, name=node.name,
                                       type=node.type + genes, relation=rel,
                                       evidence=node.genome_text or "none on this chip")
        if tree.seed and tree.seed.context:
            msg += "\nContext from the person (confirmed before the run):\n" + "\n".join(
                f"- {line}" for line in tree.seed.context)
        return msg

    def _run_tool(self, call: ToolCall) -> tuple[str, bool]:
        if self.pubmed and call.name in {s["name"] for s in PUBMED_SPECS}:
            with self._pubmed_lock:
                return self.pubmed.run(call.name, call.args)
        if call.name not in NODE_TOOLS:
            return f"Unknown tool {call.name!r}.", True
        return self.toolbox.run(call.name, call.args)

    def _investigate(self, tree: Tree, node: Node) -> None:
        if self._over_budget():
            self._prune(tree, node, f"cost ceiling (${self.limits.max_cost:.2f})")
            return
        node.started, node.model = _now(), self.model_name
        with self._lock:
            self.on_event("start", node, tree)
        provider = None
        outputs: list[str] = []
        try:
            node.genome_text = self.genome_evidence(tree, node)
            outputs.append(node.genome_text)
            provider = self.make_provider()
            provider.start(prompts.NODE_SYSTEM.format(max_tools=self.limits.tool_calls),
                           self.specs, prompts.NODE_SCHEMA)
            provider.add_user(self._message(tree, node))
            out = tool_loop(provider, self._run_tool, self.limits.tool_calls, outputs,
                            node.tool_calls)
            self._record(node, out, outputs)
        except Exception as e:  # one failed node must not end the whole run
            node.status, node.error = ERROR, f"{type(e).__name__}: {e}"
        finally:
            u = getattr(provider, "usage", None)
            node.usage = _usage_dict(u)
            node.finished = _now()
            with self._lock:
                if u is not None:
                    self.usage += u
                    self.role_usage["node"] += u
                self.on_event("done", node, tree)

    def _record(self, node: Node, out: dict, tool_outputs: list[str]) -> None:
        node.facts = out.get("facts") or []
        node.genome_evidence = out.get("genome_evidence") or []
        node.levers = out.get("levers") or []
        node.proposed = out.get("children") or []
        a = out.get("assessment") or {}
        node.affected = a.get("affected") or "no data"
        node.fixed_in_dna = bool(a.get("fixed_in_dna"))
        node.reasoning = a.get("reasoning") or ""
        # A cited PMID must have appeared in something a tool returned for this node.
        seen = set(re.findall(r"\d{4,9}", "\n".join(tool_outputs)))
        cited = [p for item in (*node.facts, *node.levers, *node.proposed)
                 for p in _PMID.findall(item.get("source") or "")]
        node.unretrieved_citations = sorted({p for p in cited if p not in seen})
