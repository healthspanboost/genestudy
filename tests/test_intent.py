import json

from genestudy.agent.providers import Step
from genestudy.intent import classify as cls
from genestudy.intent import confirm, plan as pl, resolve
from genestudy.investigate.engine import Investigation
from genestudy.investigate.tree import EXPANDED, NO_DATA, PENDING, PRUNED, VISITED, Limits, Node

from test_agent import _toolbox
from test_investigate import FakeModel, answer, child
from test_investigate_cli import intake


class Once:
    """Provider that returns one fixed answer."""
    def __init__(self, out):
        self.out = out

    def start(self, system, tools, schema=None):
        self.system = system

    def add_user(self, text):
        self.user = text

    def step(self):
        return Step(json.dumps(self.out))


def _plan(tb, out, suggest=None):
    return pl.build_plan(cls.parse("q", out), tb, suggest)


# --- classify -----------------------------------------------------------------------

def test_classify_validates_and_falls_back():
    out = intake("lab_result", lab_test="homocysteine", lab_value="14")
    out["intents"].append({**intake("bogus")["intents"][0]})
    got = cls.classify(Once(out), "my homocysteine is 14")
    assert [i.intent for i in got.intents] == ["lab_result"] and got.primary.lab_value == "14"
    fallback = cls.parse("why am I tired?", {"intents": [], "main": 5})
    assert fallback.primary.intent == "root_cause" and fallback.main == 0
    assert "sort a person's question" in cls.INTAKE_SYSTEM
    for name in cls.SLOTS:
        assert name in cls.INTAKE_SCHEMA["properties"]["intents"]["items"]["required"]


# --- resolve ------------------------------------------------------------------------

def test_traits_resolve_to_catalog_terms_with_variant_counts(tmp_path):
    tb = _toolbox(tmp_path)
    terms = resolve.resolve_traits(tb.genome_db, tb.reference_db, ["coronary artery"])
    assert terms[0].name == "coronary artery disorder" and terms[0].picked
    assert terms[0].variants == 1 and terms[0].studies == 1  # rs7412 CT, risk T
    memory = resolve.resolve_traits(tb.genome_db, tb.reference_db, ["memory"])
    assert memory[0].variants == 0  # rs429358 TT, risk C: no risk copy


def test_no_match_uses_checked_suggestions(tmp_path):
    tb = _toolbox(tmp_path)
    asked = []

    def suggester(kind, words):
        asked.append((kind, words))
        return ["hippocampal volume", "made-up trait"]
    terms = resolve.resolve_traits(tb.genome_db, tb.reference_db, ["brain fog"], suggester)
    assert asked == [("trait", "brain fog")]
    assert [t.name for t in terms] == ["hippocampal volume"]  # only what exists
    assert not terms[0].picked and terms[0].query == "suggested: hippocampal volume"


def test_conditions_rank_what_the_person_carries(tmp_path):
    tb = _toolbox(tmp_path)
    conds = resolve.resolve_conditions(tb.genome_db, tb.reference_db, ["hemochromatosis"])
    assert conds[0].picked and conds[0].variants == 1  # rs1800562 AG
    assert all("hemochromatosis" in c.name.lower() for c in conds)


def test_lab_reading(tmp_path):
    tb = _toolbox(tmp_path)
    r, _ = resolve.lab_reading(tb.genome_db, tb.reference_db, "homocysteine", "14",
                               "umol/L", "high")
    assert r.places == {"clinical": "within", "functional": "high"}
    assert not r.outside_clinical and "functional range: high" in r.line()
    r, _ = resolve.lab_reading(tb.genome_db, tb.reference_db, "homocysteine", "14", "mg/dL", "")
    assert r.unit_mismatch and "not compared" in r.line()
    none, near = resolve.lab_reading(tb.genome_db, tb.reference_db, "unobtainium", "", "", "")
    assert none is None


# --- plan and seed -------------------------------------------------------------------

def test_root_cause_plan_seeds_genes_from_the_persons_variants(tmp_path):
    tb = _toolbox(tmp_path)
    plan = _plan(tb, intake(trait="coronary artery disease",
                            search_terms=["coronary artery disorder"]))
    assert plan.run_as == "root_cause" and not plan.direct
    seed = pl.seed(plan, tb)
    assert seed.traits == ["coronary artery disorder"]
    assert [c["name"] for c in seed.children] == ["APOE"]
    assert "rs7412" in seed.children[0]["reason"] and "rs7412 | CT | T | 1" in seed.genome_text
    assert seed.children[0]["source"] == "GWAS Catalog: your variants"


def _hit(rsid, gene, gt, allele, copies, freq, beta, ci, p=1e-20):
    return dict(rsid=rsid, genotype=gt, risk_allele=allele, copies=copies, note=None,
                trait="ApoB", gene=gene, p=p, or_beta=beta, pmid=None, ci=ci, freq=freq)


def test_shift_from_average():
    from genestudy.intent import shift
    # Typical: GG where G is 98% (rs11591147-like) -> tiny shift, however strong.
    d, sh = shift.of_hit(_hit("rs1", "PCSK9", "GG", "G", 2, 0.98, 0.35, "[0.33-0.36] unit increase"))
    assert d == 1 and abs(sh) < shift.MIN_SHIFT
    # Two copies of a lowering allele carried by 60%: lowers, clearly.
    d, sh = shift.of_hit(_hit("rs2", "HMGCR", "TT", "T", 2, 0.6, 0.055, "[0.05-0.06] unit decrease"))
    assert d == -1 and round(sh, 3) == -0.044
    # No copies of a raising allele: below average.
    assert shift.of_hit(_hit("rs3", "X", "CC", "T", 0, 0.5, 0.1, "[0.1] unit increase"))[0] == -1
    assert shift.direction("[1.1-1.3]", 1.2) == 1 and shift.size("[1.1-1.3]", 1.2) > 0
    assert shift.size("[1-2] mg/dl increase", 3.0) is None
    assert shift.of_hit(_hit("rs4", "X", "AG", "A", None, 0.5, 0.1, "unit increase")) == (None, None)


def test_gene_children_rank_by_shift_and_merge_neighbours():
    hits = [_hit("rs1", "PCSK9", "GG", "G", 2, 0.98, 0.35, "[0.3] unit increase"),
            _hit("rs2", "HMGCR", "CC", "T", 0, 0.6, 0.055, "[0.05] unit decrease"),
            _hit("rs3", "CETP - HERPUD1", "CC", "C", 2, 0.3, 0.04, "[0.04] unit increase"),
            _hit("rs4", "LPA", "AA", "A", 2, 0.2, 0.05, "[0.05] unit decrease"),
            _hit("rs5", "Y_RNA", "AA", "A", 2, 0.1, 0.2, "[0.2] unit increase")]
    kids = pl.gene_children(hits, [], set(), coding={"PCSK9", "HMGCR", "CETP", "HERPUD1", "LPA"})
    assert [(k["name"], k["direction"]) for k in kids] == [
        ("LPA", "lowers"), ("HMGCR", "raises"), ("CETP / HERPUD1", "raises")]
    assert "shift +0.066 vs average" in kids[1]["reason"]  # PCSK9 typical, Y_RNA non-coding
    assert "shift -0.080" in kids[0]["reason"]
    assert [k["rsids"] for k in kids] == [["rs4"], ["rs2"], ["rs3"]]
    kids = pl.gene_children(hits, [], {"HMGCR"}, coding=None)
    assert kids[0]["name"] == "HMGCR" and any(k["name"] == "Y_RNA" for k in kids)


def test_seed_mix():
    kids = [{"name": n, "direction": d} for n, d in
            [("A", "raises"), ("B", "raises"), ("C", "raises"), ("D", "lowers"), ("E", "lowers")]]
    mix = lambda n: [c["name"] for c in Investigation.seed_mix(kids, n)]  # noqa: E731
    assert mix(3) == ["A", "B", "D"] and mix(4) == ["A", "B", "C", "D"]
    assert mix(6) == ["A", "B", "C", "D", "E"]  # short: filled from what exists
    assert [c["name"] for c in Investigation.seed_mix(kids[:2], 3)] == ["A", "B"]


def test_risk_check_is_a_code_summary(tmp_path):
    tb = _toolbox(tmp_path)
    plan = _plan(tb, intake("risk_check", trait="coronary artery disorder",
                            condition="hemochromatosis"))
    assert plan.direct and [t.name for t in plan.traits if t.picked] == ["coronary artery disorder"]
    out = pl.answer_directly(plan, tb)
    assert "1 of its 1 significant SNPs are on your chip" in out
    assert "you carry 1 of 2 possible risk copies (50%)" in out
    assert "rs7412 CT in APOE: 1 of 2 risk copies (T)" in out
    assert "rs1800562 in HFE" in out and "not a validated risk score" in out


def _check(tmp_path, out, steps, pubmed=True):
    from genestudy.intent import check
    from genestudy.pubmed import PubMedTools
    from test_pubmed import FakePubMed
    from test_remedies import Scripted
    tb = _toolbox(tmp_path)
    plan = _plan(tb, out)
    record = []
    inv = Investigation(tb, None, Limits(max_cost=None),
                        pubmed=PubMedTools(FakePubMed(tmp_path / "pm.db")) if pubmed else None,
                        make_intervention=lambda: Scripted(steps, record),
                        model_names={"intervention": "m"})
    return plan, check.run(inv, plan, tb), record


def test_nutrient_fit_without_a_reason_is_not_researched(tmp_path):
    plan, tree, record = _check(tmp_path, intake("nutrient_fit", nutrient="iron"), [])
    assert plan.check and plan.root == "iron" and not record and tree.levers == []
    assert "not researched, because nothing in your genome" in tree.report
    for section in ("## Bottom line", "## Your genome", "## What may help",
                    "## Safe upper limit", "## Note"):
        assert section in tree.report
    assert "45 mg" in tree.report.split("## Safe upper limit")[1]  # from the IOM table


def test_single_remedy_is_researched_and_ruled(tmp_path):
    from test_remedies import remedy
    steps = [[("pubmed_search", {"query": "vitamin C iron absorption"})],
             {"remedies": [remedy(remedy="vitamin C with meals"),
                           remedy(remedy="megadose", studies=[
                               {"pmid": "999", "type": "cell", "finding": "f",
                                "direction": "for"}])], "notes": ""}]
    plan, tree, record = _check(tmp_path, intake("single_remedy", remedy="vitamin C with meals",
                                                 nutrient="vitamin C"), steps)
    lv = tree.levers[0]
    assert lv.status == "researched" and [r["remedy"] for r in lv.remedies] == \
        ["vitamin C with meals"]
    assert lv.rejected[0]["remedy"] == "megadose"
    assert "### Supported (human studies)" in tree.report and "PMID 1" in tree.report
    assert "Lever: vitamin C with meals" in record[0]["user"]


def test_tier_check():
    from genestudy.investigate.synthesis import tier_issues
    from genestudy.investigate.tree import Lever, Tree
    tree = Tree("q", "c", Limits())
    tree.levers = [Lever("L1", "fat", "", "", remedies=[
        {"remedy": "palm oil", "tier": "supported"}, {"remedy": "olive oil", "tier": "may_help"}])]
    report = ("## What may help\n### Root-cause remedies (supported or may help)\n"
              "- Olive oil may help, supported by trials [L1]\n"
              "### Less effective\n- Palm oil: mixed evidence [L1]\n## What we couldn't check\n")
    assert tier_issues(tree, report) == [
        "'palm oil' appears as less_effective but its checked tier is supported"]


def test_lab_plan_puts_the_value_in_every_nodes_context(tmp_path):
    tb = _toolbox(tmp_path)
    plan = _plan(tb, intake("lab_result", lab_test="homocysteine", lab_value="20",
                            lab_unit="µmol/L", lab_direction="high",
                            search_terms=["homocysteine measurement"]))
    assert plan.root == "Homocysteine (high)"
    seed = pl.seed(plan, tb)
    assert any(c.startswith("Measured: Homocysteine 20") and "counts as affected" in c
               for c in seed.context)


def test_direct_answers(tmp_path):
    tb = _toolbox(tmp_path)
    p = _plan(tb, {**intake("out_of_scope"), "out_of_scope_reason": "drug dosing"})
    assert p.direct and "(drug dosing)" in pl.answer_directly(p, tb)
    p = _plan(tb, intake("lookup", gene_or_rsid="rs1800562"))
    assert "genotype=AG" in pl.answer_directly(p, tb)
    p = _plan(tb, intake("carrier", condition="hemochromatosis"))
    out = pl.answer_directly(p, tb)
    assert "rs1800562 in HFE: AG, one copy (carrier pattern)" in out and "counsellor" in out


# --- confirmation ---------------------------------------------------------------------

def test_confirmation(tmp_path):
    tb = _toolbox(tmp_path)
    out = intake(trait="memory", search_terms=["hippocampal volume"])
    out["intents"].append(intake("lookup", gene_or_rsid="rs7412", summary="rs7412?")["intents"][0])
    plan = _plan(tb, out)
    shown = []
    replies = iter(["9", "2", ""])
    action, _ = confirm.confirm(plan, lambda _: next(replies), shown.append)
    assert action == "start"
    assert [t.name for t in plan.terms if t.picked] == ["hippocampal volume"]
    text = "\n".join(shown)
    assert "Choose numbers between 1 and 2" in text and "[2]* hippocampal volume" in text
    assert "Also asked (offered after this run): What does this SNP" in text
    replies = iter(["I meant short-term memory"])
    assert confirm.confirm(plan, lambda _: next(replies), shown.append) == \
        ("correct", "I meant short-term memory")
    assert plan.pick(["memory performance", "nope"]) == ["nope"]


# --- engine -----------------------------------------------------------------------

def test_engine_runs_seeded_children_first(tmp_path):
    tb = _toolbox(tmp_path)
    plan = _plan(tb, intake(trait="coronary artery disorder"))
    seed = pl.seed(plan, tb)
    seen = {}
    scripts = {"coronary artery disorder": [answer([child("APOE gene", genes=["APOE"]),
                                                    child("LDL receptor", genes=["LDLR"]),
                                                    child("inflammation")])]}
    inv = Investigation(tb, lambda: FakeModel(scripts, seen),
                        Limits(breadth=1, seeds=1, max_cost=None))
    tree = inv.run("coronary artery disorder", "why?", seed)
    kids = [tree.nodes[c] for c in tree.nodes["n0"].children]
    assert [(k.name, k.status) for k in kids][:2] == [("APOE", kids[0].status),
                                                     ("APOE gene", VISITED)]
    assert kids[0].rank_reason.startswith("rs7412") and kids[0].verified
    assert kids[2].status != PRUNED and kids[3].prune_reason.startswith("breadth")
    root_msg = seen["coronary artery disorder"]
    assert "Confirmed GWAS traits: coronary artery disorder" in root_msg


def test_direct_evidence_counts_as_affected(tmp_path):
    inv = Investigation(_toolbox(tmp_path), None, Limits())
    from genestudy.investigate.tree import Tree

    def node(evidence, text="rs1 | AG"):
        n = Node("n1", "APOB", "gene", 1, genes=["APOB"], affected="no data",
                 genome_text=text, genome_evidence=evidence)
        tree = Tree("q", "c", Limits())
        inv._decide(tree, n)
        return n
    n = node([{"rsid": "rs1", "label": "direct", "copies": "1"}])
    assert n.status == EXPANDED and "Code: counted as affected" in n.reasoning
    assert node([{"rsid": "rs9", "label": "direct", "copies": "1"}]).status == NO_DATA
    assert node([{"rsid": "rs1", "label": "direct", "copies": "0"}]).status == NO_DATA
    assert node([{"rsid": "rs1", "label": "weak", "copies": "2"}]).status == NO_DATA
    assert PENDING  # imported for readability of statuses


def test_missing_data_notes(tmp_path):
    from genestudy.investigate import run as inv_run
    notes = inv_run.data_notes(_toolbox(tmp_path))
    assert any("Gene regulation data" in n for n in notes)
    assert not any("Metabolism data" in n for n in notes)


def test_seed_cap_and_compact_tree(tmp_path):
    from genestudy.investigate import synthesis
    from genestudy.investigate.tree import Seed
    tb = _toolbox(tmp_path)
    kids = [dict(name=f"G{i}", genes=[f"G{i}"], source="GWAS Catalog: your variants")
            for i in range(10)]
    seen = {}
    inv = Investigation(tb, lambda: FakeModel({"c": [answer([child("lead", verified=False)])]},
                                              seen), Limits(seeds=1, max_cost=None))
    tree = inv.run("c", "q", Seed(children=kids, genome_text="x"))
    names = {n.name for n in tree.nodes.values()}
    assert {"G0", "G1"} <= names and "G2" not in names  # 2 x seeds kept as nodes
    assert tree.seed.other_genes == [f"G{i}" for i in range(2, 10)]
    c = synthesis.compact(tree)
    assert c["more_genes_with_your_risk_alleles"]["count"] == 8
    assert any(x.startswith("G1 [") for x in c["not_examined"]["seed limit"])
    assert c["not_examined"]["unverified lead"][0].startswith("lead [")
    assert all("path" not in n and n["status"] != "pruned" for n in c["nodes"])


def test_gene_cut_from_search_but_variants_read_is_not_reported_unchecked(tmp_path):
    """A seed gene pruned (or only listed) but whose variants an examined node read goes
    to its own group in the synthesis input, not under "not examined"."""
    from genestudy.investigate import synthesis
    from genestudy.investigate.tree import Seed
    tb = _toolbox(tmp_path)
    kids = [dict(name=f"G{i}", genes=[f"G{i}"], source="GWAS Catalog: your variants",
                 rsids=[f"rs10{i}"]) for i in range(6)]
    root = answer([child("G5", genes=["G5"])])  # G5 also reached by another path
    root["genome_evidence"] = [{"rsid": r, "genotype": "AG", "copies": "1", "label": "weak",
                                "reason": "r"} for r in ("rs101", "rs104")]
    inv = Investigation(tb, lambda: FakeModel({"c": [root], "G5": [answer()]}, {}), Limits(seeds=1, max_cost=None))
    tree = inv.run("c", "q", Seed(children=kids, genome_text="x"))
    c = synthesis.compact(tree)
    read = c["variants_read_gene_not_explored"]
    assert any(x.startswith("G1 [") and "rs101 read at [n0]" in x for x in read)  # pruned node
    assert "G4: rs104 read at [n0]" in read                                          # listed only
    assert not any(x.startswith("G1 [") for x in c["not_examined"].get("seed limit", []))
    assert c["more_genes_with_your_risk_alleles"] == {"count": 2, "first": ["G2", "G3"]}
