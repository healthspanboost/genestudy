from pathlib import Path

from genestudy import gwas, match, store, synthetic, parser

FIXTURE = Path(__file__).parent / "fixtures" / "gwas_sample.tsv"


def test_load_skips_interactions_and_keeps_unknown_alleles(tmp_path):
    conn = gwas.connect(tmp_path / "ref.db")
    n = gwas.load(conn, FIXTURE, release="test")
    assert n == 14  # 15 data rows minus the SNP x SNP interaction
    unknown = conn.execute(
        "SELECT risk_allele FROM gwas_associations WHERE rsid='rs2075650'").fetchone()
    assert unknown == (None,)
    assert gwas.current_release(conn) == "test"


def test_reload_replaces_rather_than_duplicates(tmp_path):
    conn = gwas.connect(tmp_path / "ref.db")
    gwas.load(conn, FIXTURE)
    assert gwas.load(conn, FIXTURE) == 14


def test_count_copies():
    assert match.count_copies("CT", "T") == (1, None)
    assert match.count_copies("CC", "T") == (0, None)
    assert match.count_copies("AG", "C") == (1, "matched on opposite strand")
    assert match.count_copies("AT", "A")[1] == "A/T or C/G SNP: strand ambiguous"
    assert match.count_copies("AG", None) == (None, "risk allele not reported")
    assert match.count_copies("CC", "C") == (2, None)


def test_find_matches_end_to_end(tmp_path):
    raw = synthetic.generate(tmp_path / "s.txt", n=200, seed=3)
    g = store.connect(tmp_path / "genome.db")
    store.load(g, parser.parse_file(raw)); g.close()
    gwas.load(gwas.connect(tmp_path / "ref.db"), FIXTURE)

    hits = match.find_matches(tmp_path / "genome.db", tmp_path / "ref.db", max_p=1)
    assert {h.rsid for h in hits} >= {"rs429358", "rs7412"}
    apoe = match.find_matches(tmp_path / "genome.db", tmp_path / "ref.db",
                              max_p=1, trait_like="coronary")
    assert apoe and all("oronary" in h.trait for h in apoe)
