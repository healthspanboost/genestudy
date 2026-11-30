from pathlib import Path

from genestudy import clinvar, match, parser, store

FIXTURE = Path(__file__).parent / "fixtures" / "clinvar_sample.tsv"


def _ref(tmp_path):
    conn = clinvar.connect(tmp_path / "ref.db")
    clinvar.load(conn, FIXTURE, release="test")
    return conn


def test_load_filters(tmp_path):
    conn = _ref(tmp_path)
    rows = conn.execute("SELECT rsid, ref_allele, alt_allele FROM clinvar_variants").fetchall()
    rsids = {r[0] for r in rows}
    assert "rs1800758" not in rsids        # benign-only skipped
    assert "rs397704709" not in rsids      # deletion skipped
    assert ("rs6025", "C", "T") in rows    # Factor V Leiden from GRCh38: C>T
    assert all(r[1] != r[2] for r in rows)
    assert clinvar.current_release(conn) == "test"


def _genome(tmp_path, lines):
    g = store.connect(tmp_path / "genome.db")
    store.load(g, (parser.parse_line(l) for l in lines)); g.close()
    return tmp_path / "genome.db"


def test_find_clinvar_carrier(tmp_path):
    _ref(tmp_path).close()
    db = _genome(tmp_path, ["rs1800562\t6\t26093141\tAG", "rs6025\t1\t169519049\tCC"])
    hits = match.find_clinvar(db, tmp_path / "ref.db")
    assert [(h.rsid, h.copies) for h in hits] == [("rs1800562", 1)]
    assert hits[0].gene == "HFE" and hits[0].stars == 2


def test_find_clinvar_skips_mismatched_alleles(tmp_path):
    _ref(tmp_path).close()
    db = _genome(tmp_path, ["rs1800562\t6\t26093141\tCT"])  # fits neither G nor A
    assert match.find_clinvar(db, tmp_path / "ref.db") == []


def test_is_notable():
    assert match.is_notable("Pathogenic")
    assert match.is_notable("Pathogenic/Pathogenic, low penetrance; risk factor")
    assert match.is_notable("drug response")
    assert not match.is_notable("Conflicting classifications of pathogenicity; other; risk factor")
    assert not match.is_notable("Uncertain significance")


def test_factor_v_leiden_surfaces(tmp_path):
    _ref(tmp_path).close()
    db = _genome(tmp_path, ["rs6025\t1\t169519049\tCT"])
    hits = match.find_clinvar(db, tmp_path / "ref.db")
    assert [(h.rsid, h.copies, h.significance) for h in hits] == [("rs6025", 1, "drug response")]
