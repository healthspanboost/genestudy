from pathlib import Path

from genestudy import clinvar, cofactors, gwas, parser, reactions, reactome, store
from genestudy.agent.agent import Agent
from genestudy.agent.providers import Step, ToolCall
from genestudy.agent.tools import SPECS, Toolbox

FIX = Path(__file__).parent / "fixtures"


def _toolbox(tmp_path) -> Toolbox:
    ref = tmp_path / "ref.db"
    gwas.load(gwas.connect(ref), FIX / "gwas_sample.tsv", "g-test")
    clinvar.load(clinvar.connect(ref), FIX / "clinvar_sample.tsv", "c-test")
    reactome.load(reactome.connect(ref), reactome.local_files(FIX / "reactome"), "r-test")
    reactions.load(reactions.connect(ref), reactions.local_files(FIX / "reactions"), "rx-test")
    cofactors.load(cofactors.connect(ref), FIX / "reactions" / cofactors.FILENAME, "u-test")
    g = store.connect(tmp_path / "genome.db")
    store.load(g, (parser.parse_line(l) for l in [
        "rs1800562\t6\t26093141\tAG", "rs7412\t19\t45412079\tCT",
        "rs429358\t19\t45411941\tTT", "rs762551\t15\t75041917\t--",
    ])); g.close()
    return Toolbox(tmp_path / "genome.db", ref)


def test_specs_are_strict_schemas():
    for s in SPECS:
        p = s["parameters"]
        assert p["additionalProperties"] is False
        assert set(p["required"]) <= set(p["properties"])


def test_tools(tmp_path):
    tb = _toolbox(tmp_path)
    assert "genotype=AG" in tb.lookup_snp("rs1800562") and "HFE" in tb.lookup_snp("rs1800562")
    assert "no-call" in tb.lookup_snp("rs762551")
    assert "not on the user's chip" in tb.lookup_snp("rs999")
    assert "Coronary" in tb.search_trait("coronary", max_p=1)
    assert "rs1800562" in tb.clinvar_findings()
    assert "HFE" in tb.gene_info("hfe")
    assert "gwas_catalog" in tb.data_sources()
    tr = tb.trace_metabolism("alpha-linolenic acid")
    assert "Start: ALA" in tr and "ALA-CoA" in tr and "FADS1" in tr and "DHA-derived SPMs" in tr
    assert "No molecule" in tb.trace_metabolism("unobtainium")
    assert "FADS1: iron (heme)" in tr
    assert "Your genotype at these enzymes" in tr
    assert "FADS1, FADS2" in tb.cofactor_uses("iron", "linolenic")
    out, err = tb.run("nope", {})
    assert err
    out, err = tb.run("lookup_snp", {"bogus": 1})
    assert err and "Tool error" in out


class ScriptedProvider:
    """Plays back a fixed sequence of steps, recording what it was sent."""
    name = "fake"

    def __init__(self, steps):
        self.steps, self.sent = list(steps), []

    def start(self, system, tools):
        self.system, self.tools = system, tools

    def add_user(self, text):
        self.sent.append(("user", text))

    def step(self):
        return self.steps.pop(0)

    def add_tool_results(self, results):
        self.sent.append(("tools", [(c.name, out, err) for c, out, err in results]))


def test_agent_loop_runs_tools_and_returns_final_text(tmp_path):
    p = ScriptedProvider([
        Step("Let me check.", [ToolCall("1", "lookup_snp", {"rsid": "rs1800562"})]),
        Step("You carry one copy of HFE C282Y."),
    ])
    seen = []
    answer = Agent(p, _toolbox(tmp_path), on_tool=lambda c, o: seen.append(c.name)).ask("HFE?")
    assert answer == "You carry one copy of HFE C282Y."
    assert seen == ["lookup_snp"]
    tool_msg = p.sent[1]
    assert tool_msg[0] == "tools" and "HFE" in tool_msg[1][0][1]


def test_agent_reports_stop(tmp_path):
    p = ScriptedProvider([Step("partial", stopped="cut off")])
    assert Agent(p, _toolbox(tmp_path)).ask("q") == "partial\n[cut off]"


def test_only_tool_output_reaches_provider(tmp_path):
    """Privacy: the provider sees the question and tool results, nothing else."""
    p = ScriptedProvider([Step("", [ToolCall("1", "clinvar_findings", {})]), Step("done")])
    Agent(p, _toolbox(tmp_path)).ask("anything?")
    payload = repr(p.sent)
    assert "rs429358" not in payload  # genotype present in DB but never requested


def test_check_reports_bad_paths(tmp_path, monkeypatch):
    tb = _toolbox(tmp_path)
    assert tb.check() == []
    missing = Toolbox(tmp_path / "nope.db", tb.reference_db).check()
    assert len(missing) == 1 and "Genome database not found" in missing[0]
    assert not (tmp_path / "nope.db").exists()  # checking must not create an empty file
    wrong = Toolbox(tb.reference_db, tb.reference_db).check()
    assert "no 'genotypes' table" in wrong[0]
    monkeypatch.setattr("os.access", lambda *a: False)
    assert "not readable" in Toolbox(tb.genome_db, tb.reference_db).check()[0]


def test_cli_ask_fails_fast(tmp_path, capsys):
    import pytest
    from genestudy.cli import main
    with pytest.raises(SystemExit) as e:
        main(["ask", "hi", "--db", str(tmp_path / "x.db"), "--ref", str(tmp_path / "y.db")])
    assert e.value.code == 2
    err = capsys.readouterr().err
    assert "Genome database not found" in err and "Reference database not found" in err


def test_tools_degrade_when_core_sources_missing(tmp_path):
    """Only Reactome loaded: tools still answer, and say what's missing."""
    ref = tmp_path / "ref.db"
    reactome.load(reactome.connect(ref), reactome.local_files(FIX / "reactome"), "r")
    g = store.connect(tmp_path / "genome.db")
    store.load(g, [parser.parse_line("rs4988235\t2\t136608646\tAG")]); g.close()
    tb = Toolbox(tmp_path / "genome.db", ref)
    assert len(tb.missing_sources()) == 2
    for name, args in [("lookup_snp", {"rsid": "rs4988235"}), ("search_trait", {"query": "lactose"}),
                       ("clinvar_findings", {}), ("gene_info", {"symbol": "LCT"}), ("pathways", {})]:
        out, err = tb.run(name, args)
        assert not err, (name, out)
        assert out.startswith("NOTE: GWAS Catalog not loaded"), name
    assert "genotype=AG" in tb.run("lookup_snp", {"rsid": "rs4988235"})[0]
