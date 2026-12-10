from pathlib import Path

from genestudy import cofactors, reactions

FIX = Path(__file__).parent / "fixtures" / "reactions"


def _ref(tmp_path):
    c = reactions.connect(tmp_path / "ref.db")
    reactions.load(c, reactions.local_files(FIX), "test")
    cofactors.load(cofactors.connect(tmp_path / "ref.db"), FIX / cofactors.FILENAME, "test")
    return c


def test_parse_sources(tmp_path):
    rows = set(cofactors.parse(FIX / cofactors.FILENAME))
    assert ("CBS", "vitamin B6 (pyridoxine)", "pyridoxal 5'-phosphate", "cofactor") in rows
    assert ("CBS", "iron", "heme", "binding site") in rows
    assert ("FADS2", "iron", "heme", "domain") in rows        # cytochrome b5 heme-binding domain
    assert not any(r[0] == "ELOVL2" for r in rows)            # no cofactor
    assert not any(r[1] == "zinc" and r[3] == "domain" for r in rows)  # zinc fingers excluded


def test_needs_and_trace(tmp_path):
    c = _ref(tmp_path)
    assert cofactors.needs(c, ["FADS1", "ACSL1", "ELOVL2"]) == {
        "FADS1": ["iron (heme)"], "ACSL1": ["magnesium"]}
    t = reactions.trace(c, "ALA")
    step = next(s for s in t.steps if s.enzymes == ["FADS1"])
    assert step.needs == {"FADS1": ["iron (heme)"]}
    assert "FADS1: iron (heme)" in reactions.format_trace(t)


def test_uses(tmp_path):
    c = _ref(tmp_path)
    nutrients, rows = cofactors.uses(c, "iron")
    assert nutrients == ["iron"]
    assert ("alpha-linolenic acid (ALA) metabolism", 3, ["FADS1", "FADS2"]) in rows
    assert ("Biosynthesis of DHA-derived SPMs", 1, ["ALOX15"]) in rows
    _, rows = cofactors.uses(c, "iron", pathway_like="linolenic")
    assert [r[0] for r in rows] == ["alpha-linolenic acid (ALA) metabolism"]
    assert cofactors.uses(c, "B2")[0] == ["vitamin B2 (riboflavin)"]
    assert "No enzyme cofactor" in cofactors.format_uses(*cofactors.uses(c, "kryptonite"))
