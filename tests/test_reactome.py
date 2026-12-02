from pathlib import Path

from genestudy import clinvar, gwas, parser, pathways, reactome, store

FIX = Path(__file__).parent / "fixtures"


def _ref(tmp_path):
    db = tmp_path / "ref.db"
    gwas.load(gwas.connect(db), FIX / "gwas_sample.tsv")
    clinvar.load(clinvar.connect(db), FIX / "clinvar_sample.tsv")
    counts = reactome.load(reactome.connect(db), reactome.local_files(FIX / "reactome"), "test")
    return db, counts


def test_load_and_top_levels(tmp_path):
    db, counts = _ref(tmp_path)
    assert counts["genes"] == 4 and counts["gene_pathways"] > 0
    conn = reactome.connect(db)
    assert conn.execute("SELECT symbol FROM genes WHERE gene_id='4524'").fetchone() == ("MTHFR",)
    # every pathway resolves to a named root category
    tops = {r[0] for r in conn.execute("SELECT DISTINCT top_level FROM pathways")}
    assert "" not in tops and "Metabolism" in tops
    roots = conn.execute("SELECT COUNT(*) FROM pathways WHERE name = top_level").fetchone()[0]
    assert roots >= 1


def test_split_genes():
    assert pathways.split_genes("APOE") == {"APOE"}
    assert pathways.split_genes("A - B") == {"A", "B"}
    assert pathways.split_genes("A, B") == {"A", "B"}
    assert pathways.split_genes(None) == set()


def test_pathway_hits(tmp_path):
    db, _ = _ref(tmp_path)
    g = store.connect(tmp_path / "genome.db")
    store.load(g, (parser.parse_line(l) for l in [
        "rs1800562\t6\t26093141\tAG",   # HFE carrier (ClinVar)
        "rs7412\t19\t45412079\tCT",     # APOE risk allele T (GWAS) + ClinVar
    ])); g.close()
    hits = pathways.pathway_hits(tmp_path / "genome.db", db, max_p=1)
    genes = {s for h in hits for s in h.genes}
    assert {"HFE", "APOE"} <= genes
    assert all(h.top_level for h in hits)
    metab = pathways.pathway_hits(tmp_path / "genome.db", db, max_p=1, top_level="Metabolism")
    assert metab and all("Metabolism" in h.top_level for h in metab)
