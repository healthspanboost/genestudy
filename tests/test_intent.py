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


def test_gene_children_order():
    hits = [dict(rsid="rs1", genotype="AG", risk_allele="A", copies=1, note=None, trait="t",
                 gene="AAA", p=1e-50, or_beta=None, pmid=None),
            dict(rsid="rs2", genotype="AA", risk_allele="A", copies=2, note=None, trait="t",
                 gene="BBB", p=1e-9, or_beta=None, pmid=None),
            dict(rsid="rs3", genotype="GG", risk_allele="A", copies=0, note=None, trait="t",
                 gene="CCC", p=1e-90, or_beta=None, pmid=None)]
    order = [c["name"] for c in pl.gene_children(hits, [], set())]
    assert order == ["BBB", "AAA"]  # more risk copies first; no copies: not seeded
    order = [c["name"] for c in pl.gene_children(hits, [], {"AAA"})]
    assert order == ["AAA", "BBB"]  # also touched by the exposure


def test_step_b_intents_run_as_nearest_tree(tmp_path):
    tb = _toolbox(tmp_path)
    plan = _plan(tb, intake("nutrient_fit", nutrient="iron", trait="iron"))
    assert plan.run_as == "trait_exposure" and any("own handling" in n for n in plan.notes)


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
