import json
import re
import threading

from genestudy.agent.models import Usage
from genestudy.agent.providers import Step, ToolCall
from genestudy.investigate import Investigation, Limits
from genestudy.investigate import prompts
from genestudy.investigate.engine import parse_json
from genestudy.investigate.tree import key

from test_agent import _toolbox


def child(name, rank=1, type_="gene", genes=(), verified=True, source="Reactome"):
    return {"name": name, "type": type_, "relation": "required by", "genes": list(genes),
            "source": source, "verified": verified, "rank": rank, "reason": "r"}


def answer(children=(), affected="yes", levers=(), fixed=False, facts=()):
    return {"facts": list(facts), "genome_evidence": [],
            "levers": [{"lever": l, "basis": "b", "source": "UniProt"} for l in levers],
            "children": list(children),
            "assessment": {"affected": affected, "fixed_in_dna": fixed, "reasoning": "why"}}


class FakeModel:
    """Scripted per node name: a list of steps, each a list of tool calls or a final dict."""
    lock = threading.Lock()

    def __init__(self, scripts, seen, cost=0.01):
        self.scripts, self.seen, self.cost = scripts, seen, cost
        self.usage = Usage()

    def start(self, system, tools, output_schema=None):
        self.system, self.tools, self.schema = system, [t["name"] for t in tools], output_schema

    def add_user(self, text):
        self.node = re.search(r"^Node: (.+?) \(", text, re.M).group(1)
        with self.lock:
            self.seen[self.node] = text
        self.steps = list(self.scripts.get(self.node, [answer(affected="no")]))
        self.results = []

    def step(self):
        self.usage.calls += 1
        self.usage.cost += self.cost
        s = self.steps.pop(0) if self.steps else answer(affected="no")
        if isinstance(s, list):
            return Step("", [ToolCall(f"t{i}", n, a) for i, (n, a) in enumerate(s)])
        if isinstance(s, str):
            return Step(s)
        return Step(json.dumps(s))

    def add_tool_results(self, results):
        self.results.append(results)


def run(tmp_path, scripts, limits=None, cost=0.01, **kw):
    seen, models = {}, []

    def make():
        models.append(FakeModel(scripts, seen, cost))
        return models[-1]
    inv = Investigation(_toolbox(tmp_path), make, limits or Limits(workers=2), **kw)
    tree = inv.run("iron overload", "Why might I have iron overload?")
    by_name = {n.name: n for n in tree.nodes.values() if n.status != "already_visited"}
    return tree, by_name, seen, models


def test_recursion_statuses_and_pruning(tmp_path):
    scripts = {
        "iron overload": [answer([child("HFE", 1, genes=["HFE"]), child("hepcidin", 2, "molecule"),
                                  child("TFR2", 3, genes=["TFR2"]), child("SLC40A1", 4),
                                  child("guess gene", 5, verified=False,
                                        source="model knowledge (unverified)")])],
        "HFE": [answer([child("hepcidin", 1, "molecule")], levers=["iron intake"])],
        "hepcidin": [answer([child("HAMP", 1, genes=["HAMP"])], affected="no data")],
        "TFR2": [answer(affected="no data")],
        "HAMP": [answer(affected="yes", fixed=True)],
    }
    tree, n, seen, _ = run(tmp_path, scripts)
    assert n["iron overload"].status == "expanded"
    assert n["HFE"].status == "actionable"
    assert n["hepcidin"].status == "expanded"            # molecule with no data: still explored
    assert n["TFR2"].status == "no_data"                 # gene with no data: dead end
    assert n["HAMP"].status == "fixed_in_dna"
    assert n["SLC40A1"].prune_reason.startswith("breadth limit (3; rank 4)")
    assert n["guess gene"].prune_reason == "unverified lead"
    visited = [x for x in tree.nodes.values() if x.status == "already_visited"]
    assert len(visited) == 1 and visited[0].parent == n["HFE"].id
    assert visited[0].same_as == n["hepcidin"].id
    assert [x.name for x in tree.path(n["HAMP"])] == ["iron overload", "hepcidin", "HAMP"]
    # code looked up genotypes and showed them to the model
    assert "genestudy" not in seen["HFE"] and "HFE" in seen["HFE"]
    assert "rs1800562" in n["HFE"].genome_text
    assert "Not a gene" in n["hepcidin"].genome_text
    assert "Path: iron overload -> HFE" in seen["HFE"]
    assert n["HFE"].usage["calls"] == 1 and tree.usage["total"]["calls"] == 5 and tree.usage["node"]["calls"] == 5
    json.dumps(tree.to_dict())


def test_depth_and_node_limits(tmp_path):
    chain = {f"g{i}": [answer([child(f"g{i+1}", genes=[f"G{i+1}"])])] for i in range(10)}
    chain["iron overload"] = [answer([child("g0", genes=["G0"])])]
    tree, n, _, _ = run(tmp_path, chain, Limits(depth=3, workers=1))
    assert n["g2"].status == "expanded" and n["g3"].prune_reason == "depth limit (3)"
    tree, n, _, _ = run(tmp_path, chain, Limits(depth=9, nodes=3, workers=1))
    assert n["g2"].prune_reason == "node limit (3)" and tree.stopped == "node limit"


def test_cost_ceiling(tmp_path):
    scripts = {"iron overload": [answer([child("A", 1), child("B", 2)])],
               "A": [answer([child("C")])]}
    tree, n, _, _ = run(tmp_path, scripts, Limits(max_cost=0.015, workers=1), cost=0.01)
    assert n["A"].status != "pruned"   # spent 0.01 < 0.015 when it started
    assert n["B"].prune_reason.startswith("cost ceiling")
    assert tree.stopped == "cost ceiling"


def test_tool_limit_tools_and_citations(tmp_path):
    calls = [[("gene_regulators", {"gene": "HFE"})]] * 3 + \
            [[("lookup_snp", {"rsid": "rs1800562"})]] + \
            [answer(affected="yes", facts=[{"text": "x", "source": "PMID 12345678"},
                                           {"text": "y", "source": "PMID: 99999999"}])]
    scripts = {"iron overload": [answer([child("HFE", genes=["HFE"])])], "HFE": calls}
    tree, n, _, models = run(tmp_path, scripts, Limits(tool_calls=2, workers=1))
    hfe = n["HFE"]
    m = next(m for m in models if m.node == "HFE")
    assert [c["name"] for c in hfe.tool_calls] == ["gene_regulators", "gene_regulators"]
    assert m.results[2][0][1] == prompts.TOOL_LIMIT_NOTE
    assert "lookup_snp" not in m.tools and "gene_regulators" in m.tools
    assert "pubmed_search" not in m.tools                  # no PubMed tools given
    assert hfe.unretrieved_citations == ["12345678", "99999999"]
    assert m.schema is prompts.NODE_SCHEMA and "at most 2 tool calls" in m.system


def test_errors_stay_local(tmp_path):
    scripts = {"iron overload": [answer([child("A", 1), child("B", 2)])],
               "A": ["not json"], "B": [answer(affected="no")]}
    tree, n, _, _ = run(tmp_path, scripts)
    assert n["A"].status == "error" and "JSONDecodeError" in n["A"].error
    assert n["B"].status == "not_affected"


def test_schema_is_strict():
    def walk(s):
        if s.get("type") == "object":
            assert s["additionalProperties"] is False
            assert set(s["required"]) == set(s["properties"])
            for v in s["properties"].values():
                walk(v)
        if s.get("type") == "array":
            walk(s["items"])
    walk(prompts.NODE_SCHEMA)


def test_helpers():
    assert parse_json('```json\n{"a": 1}\n```') == {"a": 1}
    assert key("Vitamin B-12 ") == key("vitamin b12")
    assert Limits.mode("deep").nodes == 60 and Limits.mode("quick", nodes=5).nodes == 5


def test_best_first_goes_deep_on_the_strongest_chain(tmp_path):
    from test_agent import _toolbox
    strong = answer([child("A1", genes=["APOE"])])
    strong["genome_evidence"] = [{"rsid": "rs7412", "genotype": "CT", "copies": "1",
                                  "label": "direct", "reason": "r"}]
    scripts = {"c": [answer([child("A", 1, genes=["APOE"]), child("B", 2, genes=["HFE"])])],
               "A": [strong]}
    seen = {}
    inv = Investigation(_toolbox(tmp_path), lambda: FakeModel(scripts, seen),
                        Limits(nodes=3, workers=1, max_cost=None))
    tree = inv.run("c")
    by = {n.name: n for n in tree.nodes.values()}
    assert list(seen) == ["c", "A", "A1"]  # breadth-first would have taken B before A1
    assert by["B"].status == "pruned" and by["B"].prune_reason == "node limit (3)"
    assert by["A1"].priority < by["B"].priority
