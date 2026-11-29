import pytest

from genestudy import parser, store, synthetic


def test_parse_line_variants():
    v = parser.parse_line("rs1\t1\t100\tAG")
    assert (v.rsid, v.chromosome, v.position, v.genotype) == ("rs1", "1", 100, "AG")
    assert parser.parse_line("rs2\tMT\t5\tA").genotype == "A"
    assert parser.parse_line("rs3\tX\t5\t--").genotype is None
    assert parser.parse_line("i700\t2\t9\tDI").genotype == "DI"


@pytest.mark.parametrize("bad", [
    "rs1\t1\t100",          # too few columns
    "rs1\t23\t100\tAA",     # bad chromosome
    "rs1\t1\tabc\tAA",      # bad position
    "rs1\t1\t100\tAZ",      # bad allele
])
def test_parse_line_rejects(bad):
    with pytest.raises(parser.ParseError):
        parser.parse_line(bad)


def test_roundtrip_synthetic(tmp_path):
    raw = synthetic.generate(tmp_path / "s.txt", n=500, seed=1)
    variants = list(parser.parse_file(raw))
    assert len(variants) == 500

    conn = store.connect(tmp_path / "g.db")
    assert store.load(conn, variants) == 500
    v = store.get(conn, "rs762551")
    assert v and v.chromosome == "15"
    assert store.get(conn, "rs_missing") is None


def test_synthetic_is_deterministic(tmp_path):
    a = synthetic.generate(tmp_path / "a.txt", seed=7).read_text()
    b = synthetic.generate(tmp_path / "b.txt", seed=7).read_text()
    assert a == b
