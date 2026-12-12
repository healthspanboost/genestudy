import json

from genestudy.agent.models import Usage
from genestudy.agent.providers import Step, ToolCall
from genestudy.investigate import Investigation, Limits
from genestudy.investigate.remedies import DOCTOR_NOTE, apply_rules
from genestudy.investigate.synthesis import bottom_line
from genestudy.pubmed import PubMedTools

from test_agent import _toolbox
from test_investigate import FakeModel, answer, child
from test_pubmed import FakePubMed


def remedy(**kw):
    r = {"remedy": "eat broccoli", "form": "food", "category": "diet", "tier": "supported",
         "verdict": "consistent",
         "studies": [{"pmid": "1", "type": "randomized trial", "finding": "f", "direction": "for"}],
         "study_amounts": "100 g/day, 4 weeks (PMID 1)", "upper_limit": {"value": "", "source": ""},
         "food_sources": ["broccoli"], "monitoring": "diary", "personalization": [],
         "safe_at_ordinary_doses": True, "safety_flags": [], "medication_interactions": "",
         "reasoning": "r"}
    r.update(kw)
    return r


def test_rules():
    ok, _ = apply_rules(remedy(), {"1"}, False)
    assert ok["tier"] == "supported" and ok["rule_notes"] == []
    r, why = apply_rules(remedy(), set(), False)
    assert r is None and "no retrieved study" in why
    animal = [{"pmid": "PMID 2", "type": "animal", "finding": "f", "direction": "for"}]
    r, _ = apply_rules(remedy(studies=animal), {"2"}, False)
    assert r["tier"] == "may_help" and r["studies"][0]["pmid"] == "2"
    r, _ = apply_rules(remedy(studies=animal, safe_at_ordinary_doses=False), {"2"}, False)
    assert r["tier"] == "dangerous" and r["see_doctor"] == DOCTOR_NOTE
    r, _ = apply_rules(remedy(verdict="contradicted"), {"1"}, False)
    assert r["tier"] == "less_effective"
    mixed = remedy(studies=remedy()["studies"] + [
        {"pmid": "777", "type": "cell", "finding": "f", "direction": "for"}])
    r, _ = apply_rules(mixed, {"1"}, False)
    assert r["unretrieved_citations"] == ["777"] and len(r["studies"]) == 1
    ul = {"value": "40 mg", "source": "IOM"}
    assert apply_rules(remedy(upper_limit=ul), {"1"}, False)[0]["upper_limit"]["value"] == ""
    assert apply_rules(remedy(upper_limit=ul), {"1"}, True)[0]["upper_limit"] == ul


class Scripted:
    """A provider whose steps are fixed: tool-call lists, then a final dict or text."""
    def __init__(self, steps, record):
        self.steps, self.record = list(steps), record
        self.usage = Usage(calls=0, cost=0.0)
        self.results = []

    def start(self, system, tools, output_schema=None):
        self.record.append({"system": system, "tools": [t["name"] for t in tools],
                            "schema": output_schema, "results": self.results})

    def add_user(self, text):
        self.record[-1]["user"] = text

    def step(self):
        self.usage.calls += 1
        self.usage.cost += 0.02
        s = self.steps.pop(0)
        if isinstance(s, list):
            return Step("", [ToolCall(f"t{i}", n, a) for i, (n, a) in enumerate(s)])
        return Step(s if isinstance(s, str) else json.dumps(s))

    def add_tool_results(self, results):
        self.results.append(results)


NODES = {
    "iron overload": [answer([child("HFE", 1, genes=["HFE"]), child("TFR2", 2, genes=["TFR2"])],
                             levers=["dietary iron"])],
    "HFE": [answer(levers=["dietary iron", "Vitamin C with meals"])],
    "TFR2": [answer(levers=["alcohol"])],
}

REPORT = """## Bottom line
Your HFE variant is the likely cause [n1]. Eating less iron may help [L1].

## How this may work in you
Chain [n0] -> [n1]. Unknown [n42].

## What may help
- Tea with meals [L1].

## What we couldn't check
Few genes.

## Note
Educational only.
"""


def run(tmp_path, pubmed=True, limits=None, lever_steps=None):
    tb = _toolbox(tmp_path)
    pm = PubMedTools(FakePubMed(tmp_path / "pm.db")) if pubmed else None
    seen, rec_i, rec_s = {}, [], []
    steps = lever_steps or [
        [("pubmed_search", {"query": "dietary iron absorption"}),
         ("upper_limit", {"nutrient": "iron"})],
        [("pubmed_search", {"query": f"q{i}"}) for i in range(10)],
        {"remedies": [remedy(remedy="tea with meals"),
                      remedy(remedy="made up", studies=[{"pmid": "5555", "type": "cell",
                                                         "finding": "f", "direction": "for"}])],
         "notes": ""}]
    inv = Investigation(tb, lambda: FakeModel(NODES, seen), limits or Limits(workers=1),
                        pubmed=pm, make_intervention=lambda: Scripted(steps, rec_i),
                        make_synthesis=lambda: Scripted([REPORT], rec_s),
                        model_names={"intervention": "sonnet-x", "synthesis": "sonnet-y"})
    return inv.run("iron overload"), rec_i, rec_s


def test_levers_research_and_report(tmp_path):
    tree, rec_i, rec_s = run(tmp_path, limits=Limits(workers=1, levers=2, searches=3))
    names = [lv.lever for lv in tree.levers]
    assert names[0] == "dietary iron" and len(names) == 3 == len(set(names))
    l1 = tree.levers[0]
    assert l1.nodes == ["n0", "n1"] or set(l1.nodes) == {"n0", "n1"}
    assert l1.status == "researched" and [r["remedy"] for r in l1.remedies] == ["tea with meals"]
    assert l1.rejected[0]["remedy"] == "made up"
    assert tree.levers[2].prune_reason == "lever limit (2)"
    # the search limit refused calls past 3
    refused = [res for res in rec_i[0]["results"][1] if res[2]]
    assert len(refused) == 8 and "search limit" in refused[0][1]
    assert "lookup_snp" in rec_i[0]["tools"] and "trace_metabolism" not in rec_i[0]["tools"]
    assert "Lever: dietary iron" in rec_i[0]["user"]
    # synthesis
    assert rec_s[0]["tools"] == [] and '"id": "L1"' in rec_s[0]["user"]
    assert "Coverage:" in rec_s[0]["user"] and "unretrieved" not in rec_s[0]["user"]
    assert tree.report.startswith("## Bottom line")
    assert tree.report_issues == ["reference [n42] is not in the tree"]
    assert bottom_line(tree.report).startswith("Your HFE variant")
    assert tree.coverage["genes_examined"] == 2 and tree.coverage["genes_with_variants_on_chip"] == 1
    assert set(tree.usage) == {"total", "node", "intervention", "synthesis"}
    assert tree.models == {"node": "", "intervention": "sonnet-x", "synthesis": "sonnet-y"}
    json.dumps(tree.to_dict())


def test_without_pubmed_levers_not_researched(tmp_path):
    tree, rec_i, rec_s = run(tmp_path, pubmed=False)
    assert rec_i == [] and all(lv.status == "not_researched" for lv in tree.levers)
    assert "PubMed was turned off" in rec_s[0]["user"]


def test_intervention_error_is_contained(tmp_path):
    tree, _, _ = run(tmp_path, lever_steps=["garbage"] * 5,
                     limits=Limits(workers=1, levers=1))
    assert tree.levers[0].status == "error" and tree.report
