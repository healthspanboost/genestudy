"""The investigation tree: one record per node, serialisable to tree.json."""
from __future__ import annotations

import re
from dataclasses import asdict, dataclass, field
from typing import Any

# Node statuses (see docs/investigate-design.md, "Node statuses").
PENDING = "pending"
EXPANDED = "expanded"            # affected; children investigated
ACTIONABLE = "actionable"        # affected, with levers for the intervention step
FIXED_IN_DNA = "fixed_in_dna"    # affected, not modifiable
NOT_AFFECTED = "not_affected"
NO_DATA = "no_data"
PRUNED = "pruned"                # stopped by a limit; prune_reason says which
VISITED = "already_visited"      # same node elsewhere in the tree; see `same_as`
ERROR = "error"


@dataclass
class Limits:
    depth: int = 4          # root is depth 0
    nodes: int = 30         # node calls (investigated nodes) per run
    breadth: int = 3        # children expanded per node
    max_cost: float | None = 2.00  # USD; None = no ceiling
    tool_calls: int = 6     # per node
    levers: int = 6         # levers researched by the intervention step
    searches: int = 8       # PubMed searches per lever
    lever_tool_calls: int = 16  # all tool calls per lever
    workers: int = 4        # node calls in parallel
    seeds: int = 4          # root children seeded from the person's own variants

    @classmethod
    def mode(cls, name: str = "standard", **overrides) -> "Limits":
        base = {"quick": dict(depth=3, nodes=15, breadth=2, max_cost=1.00, levers=3, seeds=3),
                "standard": {},
                "deep": dict(depth=5, nodes=60, breadth=4, max_cost=5.00, levers=12,
                             seeds=6)}[name]
        return cls(**{**base, **overrides})


@dataclass
class Node:
    id: str
    name: str
    type: str
    depth: int
    parent: str | None = None
    relation: str = ""             # how it relates to its parent, e.g. "cofactor of"
    genes: list[str] = field(default_factory=list)
    source: str = ""               # where the parent's link to this node came from
    verified: bool = True
    rank: int | None = None        # among its siblings, 1 = most promising
    rank_reason: str = ""
    seeded: bool = False           # added by code from the person's own variants
    priority: float | None = None  # best-first order when queued; lower went first
    status: str = PENDING
    prune_reason: str = ""
    same_as: str | None = None     # for already-visited nodes
    genome_text: str = ""          # what code looked up and showed the model
    genes_with_data: list[str] = field(default_factory=list)  # genes with findings on the chip
    facts: list[dict] = field(default_factory=list)
    genome_evidence: list[dict] = field(default_factory=list)
    levers: list[dict] = field(default_factory=list)
    proposed: list[dict] = field(default_factory=list)  # children as the model proposed them
    children: list[str] = field(default_factory=list)
    affected: str = ""
    fixed_in_dna: bool = False
    reasoning: str = ""
    unretrieved_citations: list[str] = field(default_factory=list)
    tool_calls: list[dict] = field(default_factory=list)  # name, args (outputs are in the API log)
    model: str = ""
    usage: dict = field(default_factory=dict)
    started: str = ""
    finished: str = ""
    error: str = ""


def key(name: str) -> str:
    """Identity used for cycle detection: case, punctuation and spacing ignored."""
    return re.sub(r"[^a-z0-9]+", "", name.lower())


@dataclass
class Seed:
    """What the intent layer hands the engine: database terms the person confirmed and
    what code found for them. See the intent package and docs, "Intent layer"."""
    intent: str = "root_cause"
    root_type: str = "condition"
    traits: list[str] = field(default_factory=list)       # GWAS Catalog terms
    conditions: list[str] = field(default_factory=list)   # ClinVar condition names
    exposure: list[str] = field(default_factory=list)     # molecules / sensors
    genome_text: str = ""     # the root's genome evidence, looked up by code
    children: list[dict] = field(default_factory=list)    # verified gene children, ranked
    other_genes: list[str] = field(default_factory=list)  # more such genes, not made nodes
    # The person's variants behind each seed gene (child name -> rsids), for every
    # candidate, so the report can tell "variants read, gene not explored" from unchecked.
    gene_rsids: dict[str, list[str]] = field(default_factory=dict)
    context: list[str] = field(default_factory=list)      # lines shown at every node
    words: list[str] = field(default_factory=list)        # for trait relevance at genes


# Lever statuses
RESEARCHED = "researched"
NOT_RESEARCHED = "not_researched"   # PubMed turned off


@dataclass
class Lever:
    """A possible lever flagged by one or more nodes, researched once by the
    intervention step. Remedy tiers are final after code's rule checks."""
    id: str
    lever: str
    basis: str
    source: str
    nodes: list[str] = field(default_factory=list)
    status: str = PENDING
    prune_reason: str = ""
    remedies: list[dict] = field(default_factory=list)
    rejected: list[dict] = field(default_factory=list)  # remedy, reason
    notes: str = ""
    tool_calls: list[dict] = field(default_factory=list)
    model: str = ""
    usage: dict = field(default_factory=dict)
    error: str = ""


@dataclass
class Tree:
    question: str
    condition: str
    limits: Limits
    nodes: dict[str, Node] = field(default_factory=dict)
    root: str = "n0"
    levers: list[Lever] = field(default_factory=list)
    report: str = ""
    report_issues: list[str] = field(default_factory=list)
    coverage: dict = field(default_factory=dict)
    usage: dict = field(default_factory=dict)
    stopped: str = ""              # why the search ended early, if it did
    pubmed: bool = True
    models: dict = field(default_factory=dict)
    seed: Seed | None = None
    started: str = ""
    finished: str = ""

    def add(self, **kw) -> Node:
        n = Node(id=f"n{len(self.nodes)}", **kw)
        self.nodes[n.id] = n
        if n.parent:
            self.nodes[n.parent].children.append(n.id)
        return n

    def path(self, node: Node) -> list[Node]:
        out = [node]
        while out[-1].parent:
            out.append(self.nodes[out[-1].parent])
        return out[::-1]

    def find(self, name: str) -> Node | None:
        """An investigated (or queued) node with this name, for cycle detection."""
        k = key(name)
        return next((n for n in self.nodes.values()
                     if key(n.name) == k and n.status not in (PRUNED, VISITED)), None)

    def count(self, *statuses: str) -> int:
        return sum(n.status in statuses for n in self.nodes.values())

    def to_dict(self) -> dict[str, Any]:
        d = asdict(self)
        d["format"] = "genestudy-tree/1"
        return d
