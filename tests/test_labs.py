import sqlite3

from genestudy import labs, parser, store

from test_agent import _toolbox


def conn():
    c = sqlite3.connect(":memory:")
    labs.ensure(c)
    return c


def test_table_loads_and_is_well_formed():
    c = conn()
    n = c.execute("SELECT COUNT(*) FROM lab_tests").fetchone()[0]
    assert n == 129
    for test, sex, kind, lo, hi in c.execute("SELECT * FROM lab_ranges"):
        assert lo is not None or hi is not None
        assert lo is None or hi is None or lo <= hi, test
    # every numeric test has both sexes; text-only tests have an expected result
    for test, expected in c.execute("SELECT test, expected FROM lab_tests"):
        k = c.execute("SELECT COUNT(DISTINCT sex) FROM lab_ranges WHERE test=?", (test,)).fetchone()[0]
        assert k == 2 or expected or test == "PSA", test


def test_conversion_fixes():
    c = conn()
    h = labs.find(c, "homocysteine")
    assert h.ranges[("male", "clinical")].text() == "4-15" and "Changed" in h.notes
    assert labs.find(c, "IL-6").ranges[("female", "clinical")].text() == "below 5"
    assert labs.find(c, "AMA").expected.startswith("clinical: below 1:40")
    assert labs.find(c, "ALT").panel.startswith("Comprehensive metabolic panel; Liver")
    assert c.execute("SELECT COUNT(*) FROM lab_tests WHERE test LIKE 'Urine glucose'").fetchone()[0] == 1


def test_find_by_alias_and_partial():
    c = conn()
    assert labs.find(c, "ApoB").test == "Apolipoprotein B"
    assert labs.find(c, "hs-crp").test == "High-Sensitivity C-Reactive Protein"
    assert labs.find(c, "25(OH)D").test == "Vitamin D"
    assert labs.find(c, "TNF-α").test == "Tumor Necrosis Factor Alpha"
    assert labs.find(c, "brain fog") is None
    assert "Ferritin" in labs.candidates(c, "ferritin level")


def test_classify_clinical_and_functional():
    c = conn()
    hcy = labs.find(c, "homocysteine")
    assert labs.classify(hcy, 11, "male") == {"clinical": "within", "functional": "high"}
    assert labs.classify(hcy, 16, None) == {"clinical": "high", "functional": "high"}
    fer = labs.find(c, "ferritin")
    assert labs.classify(fer, 15, None)["clinical"] == "depends on sex"
    assert "below 4" in labs.describe(labs.find(c, "PSA"), sex="male")


def test_reloads_when_file_changes(monkeypatch):
    c = conn()
    first = c.execute("SELECT release FROM sources WHERE name='lab_ranges'").fetchone()[0]
    labs.ensure(c)
    assert c.execute("SELECT release FROM sources WHERE name='lab_ranges'").fetchone()[0] == first
    text = labs._text().replace("Homocysteine\tHcy", "Homocysteine\tHcy; tHcy")
    monkeypatch.setattr(labs, "_text", lambda: text)
    labs.ensure(c)
    assert labs.find(c, "tHcy").test == "Homocysteine"


def test_genome_sex(tmp_path):
    male = store.connect(tmp_path / "m.db")
    store.load(male, (parser.parse_line(f"rs{i}\tY\t{i}\tA") for i in range(100)))
    assert labs.genome_sex(tmp_path / "m.db") == "male"
    fem = store.connect(tmp_path / "f.db")
    store.load(fem, [parser.parse_line("rs1\tX\t1\tAG"), parser.parse_line("rs2\tY\t2\t--")])
    assert labs.genome_sex(tmp_path / "f.db") == "female"


def test_tool(tmp_path):
    tb = _toolbox(tmp_path)
    out = tb.lab_range("homocysteine", 11)
    assert "functional range: high" in out and "not a medical standard" in out
    assert "Similar:" in tb.lab_range("cholesterol stuff") or "No lab test" in tb.lab_range("cholesterol stuff")
