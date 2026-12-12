from pathlib import Path

from genestudy import regulation

from test_agent import _toolbox

FIX = Path(__file__).parent / "fixtures"


def _loaded(tmp_path):
    tb = _toolbox(tmp_path)
    conn = regulation.connect(tb.reference_db)
    regulation.load(conn, FIX / "collectri_sample.tsv", "2026-12")
    return tb, conn


def test_parse_effects_complexes_and_pmids(tmp_path):
    _, conn = _loaded(tmp_path)
    links = {l.label(): l for l in regulation.regulators_of(conn, "hmox1")}
    assert list(links) == ["NFE2L2", "BACH1", "FOS (as JUN_FOS)", "JUN (as JUN_FOS)"]
    assert links["NFE2L2"].effect == "activates" and links["BACH1"].effect == "represses"
    assert links["NFE2L2"].pmids == ["111", "222"]  # most cited first
    vdr = regulation.targets_of(conn, "VDR")[0]
    assert vdr.effect == "unknown" and vdr.pmids == []
    assert regulation.current_release(conn) == "2026-12"


def test_fetch_skips_within_month_and_uses_local_file(tmp_path, monkeypatch):
    conn = regulation.connect(tmp_path / "ref.db")
    local = tmp_path / "in"
    local.mkdir()
    (local / regulation.FILENAME).write_bytes((FIX / "collectri_sample.tsv").read_bytes())
    updated, n = regulation.fetch(conn, tmp_path / "cache", local_dir=local)
    assert updated and n == 6 and regulation.current_release(conn) == "local file"
    monkeypatch.setattr(regulation, "current_release", lambda c: __import__(
        "datetime").datetime.now(__import__("datetime").timezone.utc).strftime("%Y-%m"))
    assert regulation.fetch(conn, tmp_path / "cache") == (False, 0)


def test_curated_tables_are_well_formed():
    sensors = regulation.nutrient_sensors()
    assert len(sensors) >= 20
    for s in sensors:
        assert s.pmid.isdigit() and s.title and s.signal and s.food_or_source
        assert s.effect in ("activated by", "activated by lack of", "repressed by")
        assert all(r == r.upper() for r in s.regulators)
    limits = regulation.upper_limits()
    assert len({u.nutrient for u in limits}) == len(limits)
    for u in limits:
        assert (u.ul == "") or (float(u.ul) > 0 and u.unit and u.applies_to)


def test_upper_limit_lookup():
    f = regulation.find_upper_limit
    assert f("Zinc").ul == "40"
    assert f("vitamin D3").nutrient == "vitamin D"
    assert f("folic acid").nutrient == "folate"
    assert f("Vitamin B-6").nutrient == "vitamin B6"
    assert f("magnesium").applies_to.startswith("supplements")
    assert f("B12").ul == "" and "no official upper limit" in f("B12").text()
    assert f("unobtainium") is None and f("") is None


def test_sensor_lookup():
    assert regulation.sensor_for("nfe2l2").signal.startswith("sulforaphane")
    assert regulation.sensor_for("CDX2") is None
    assert [s.regulators for s in regulation.find_sensors("zinc")] == [("MTF1",)]


def test_tools(tmp_path):
    tb, _ = _loaded(tmp_path)
    out = tb.gene_regulators("hmox1")
    assert out.startswith("NUTRIENT LEVER: NFE2L2")
    assert "NUTRIENT LEVER: BACH1/NR1D1" in out and "represses" in out
    assert "CDX2\tactivates\t26\t555" in tb.gene_regulators("LCT")
    assert "No curated transcription factors" in tb.gene_regulators("XYZ1")
    targets = tb.gene_regulators("VDR", targets=True)
    assert targets.startswith("NUTRIENT LEVER: VDR") and "SRC" in targets
    assert "MTF1" in tb.nutrient_sensors("zinc")
    assert len(tb.nutrient_sensors("").splitlines()) == len(regulation.nutrient_sensors())
    assert "40 mg" in tb.upper_limit("zinc") and "Institute of Medicine" in tb.upper_limit("zinc")
    assert "not evidence of safety" in tb.upper_limit("omega-3")


def test_regulators_tool_without_data(tmp_path):
    tb = _toolbox(tmp_path)
    assert "not loaded" in tb.gene_regulators("LCT")
