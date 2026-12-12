import json

from genestudy import cli
from genestudy.agent import models
from genestudy.agent.agent import Agent
from genestudy.agent.models import Usage
from genestudy.agent.providers import Step, ToolCall
from genestudy.investigate import run as inv_run

from test_agent import _toolbox
from test_investigate import answer, child
from test_pubmed import FakePubMed
from test_remedies import REPORT, remedy

NODES = {"iron overload": answer([child("HFE", genes=["HFE"])]),
         "HFE": answer(levers=["dietary iron"])}


class RoleModel:
    """Fake provider that plays whichever step it is started for."""
    calls: list[str] = []

    def __init__(self, spec, log=None):
        self.spec, self.usage = spec, Usage()

    def start(self, system, tools, output_schema=None):
        self.role = ("node" if "one step in a root-cause" in system else
                     "intervention" if "evaluate one possible lever" in system else
                     "synthesis" if "write the report" in system else "chat")
        self.tools = [t["name"] for t in tools]
        self.n = 0

    def add_user(self, text):
        self.user = text

    def step(self):
        self.n += 1
        self.usage.calls += 1
        RoleModel.calls.append(self.role)
        if self.role == "node":
            name = self.user.split("Node: ")[1].split(" (")[0]
            return Step(json.dumps(NODES.get(name, answer(affected="no"))))
        if self.role == "intervention":
            if self.n == 1:
                return Step("", [ToolCall("a", "pubmed_search", {"query": "dietary iron"})])
            return Step(json.dumps({"remedies": [remedy(remedy="tea with meals")], "notes": ""}))
        if self.role == "synthesis":
            return Step(REPORT.replace(" Unknown [n42].", ""))
        if self.n == 1:  # chat: start an investigation
            return Step("", [ToolCall("c", "investigate", {"condition": "iron overload",
                                                           "question": "why?"})])
        return Step("Done: see the report.")

    def add_tool_results(self, results):
        self.results = results


def _cli(tmp_path, monkeypatch, *extra):
    tb = _toolbox(tmp_path)
    monkeypatch.setattr(inv_run, "build", RoleModel)
    monkeypatch.setattr(inv_run, "PubMed", lambda path: FakePubMed(path))
    RoleModel.calls = []
    cli.main(["investigate", "iron overload", "--db", str(tb.genome_db),
              "--ref", str(tb.reference_db), *extra])
    return tb


def test_investigate_command(tmp_path, monkeypatch, capsys):
    tb = _cli(tmp_path, monkeypatch, "--mode", "quick")
    out, err = capsys.readouterr()
    assert out.startswith("Your HFE variant is the likely cause. Eating less iron may help.")
    assert "Report: " in out and "tree.html" in out and "Report checks" not in out
    assert "Models (preset: balanced)" in err and "claude-haiku-5-5" in err
    assert "Limits: depth 3, 15 nodes" in err and "Estimated cost: ~$" in err
    assert "PubMed searches go to NCBI" in err
    assert "[n1]   HFE (gene): actionable" in err and "[L1] dietary iron: researched, 1 remedy" in err
    reports = list((tb.genome_db.parent / "reports").iterdir())
    assert len(reports) == 1 and (reports[0] / "tree.html").exists()
    assert set(RoleModel.calls) == {"node", "intervention", "synthesis"}


def test_no_pubmed(tmp_path, monkeypatch, capsys):
    _cli(tmp_path, monkeypatch, "--no-pubmed", "--reports", str(tmp_path / "rep"))
    out, err = capsys.readouterr()
    assert "PubMed is off" in err and "intervention" not in RoleModel.calls
    assert "0 of 1 levers researched" in out and (tmp_path / "rep").exists()


def test_local_preset_turns_pubmed_off():
    _, roles = models.resolve("local")
    assert inv_run.setup(roles, "local").pubmed is False
    s = inv_run.setup(models.resolve("balanced")[1], "balanced", max_cost=None)
    assert s.pubmed is True and s.limits.max_cost is None
    assert "free" in inv_run.setup(roles, "local").summary()


def test_estimate():
    roles = models.PRESETS["balanced"]
    est = models.estimate_investigation(roles, 30, 6, 2.0)
    assert est.startswith("~$") and est.endswith("(stops at $2.00)")
    assert models.estimate_investigation(models.PRESETS["local"], 30, 6).startswith("free")


def test_chat_can_start_an_investigation(tmp_path, monkeypatch, capsys):
    tb = _toolbox(tmp_path)
    monkeypatch.setattr(inv_run, "build", RoleModel)
    s = inv_run.setup(models.resolve("balanced")[1], "balanced", no_pubmed=True)

    def investigator(condition, question):
        tree, paths = inv_run.investigate(tb, s, condition, question, tmp_path / "r",
                                          tmp_path / "c")
        return tree.report
    agent = Agent(RoleModel(None), tb)
    assert "investigate" not in agent.provider.tools
    tb.investigator = investigator
    agent = Agent(RoleModel(None), tb)
    assert "investigate" in agent.provider.tools
    assert agent.ask("Why might I have iron overload?") == "Done: see the report."
    assert agent.provider.results[0][1].startswith("## Bottom line")
    assert "Investigating root causes of iron overload" in capsys.readouterr().err
