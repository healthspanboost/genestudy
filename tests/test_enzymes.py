from pathlib import Path

from genestudy import enzymes, gwas, parser, reactions, store

FIX = Path(__file__).parent / "fixtures" / "reactions"

# (rsid, effect allele, trait, gene, beta, ci_text, p, pmid)
GWAS = [
    ("rs174547", "C", "Plasma omega-3 polyunsaturated fatty acid levels (eicosapentaenoic acid)",
     "FADS2, FADS1", 0.1, "unit decrease", 1e-60, "1"),
    ("rs174547", "C", "HDL cholesterol", "FADS2, FADS1", 0.05, "unit increase", 1e-90, "2"),
    ("rs174547", "C", "Docosahexaenoic acid levels", "FADS2, FADS1", None, None, 1e-200, "3"),
    ("rs953413", "A", "Docosahexaenoic acid levels", "ELOVL2", 0.08, "unit increase", 1e-20, "4"),
    ("rs1234", "G", "Height", "ELOVL2", 0.01, "cm increase", 1e-9, "5"),   # not on the chip
    ("rs5678", "T", "Weak", "FADS1", 0.01, "unit increase", 1e-3, "6"),     # not significant
]


def _setup(tmp_path, hubs):
    ref = tmp_path / "ref.db"
    c = reactions.connect(ref)
    reactions.load(c, reactions.local_files(FIX), "test")
    hubs(c)
    g = gwas.connect(ref)
    g.executemany("""INSERT INTO gwas_associations (rsid, risk_allele, trait, gene, or_beta,
                     ci_text, p_value, pubmed_id) VALUES (?,?,?,?,?,?,?,?)""", GWAS)
    g.commit()
    s = store.connect(tmp_path / "genome.db")
    store.load(s, (parser.parse_line(l) for l in ["rs174547\t11\t61570783\tTC",
                                                   "rs953413\t6\t11013197\tGG"]))
    s.close()
    return c, ref, tmp_path / "genome.db"


def test_relevance_from_pathway_molecules(tmp_path, fixture_hubs):
    c, _, _ = _setup(tmp_path, fixture_hubs)
    rel = enzymes.relevance(c, reactions.trace(c, "ALA").mol_keys)
    assert rel("Docosahexaenoic acid levels")
    assert rel("Plasma omega-3 polyunsaturated fatty acid levels")
    assert rel("Stearidonate (18:4n3) levels")
    assert not rel("HDL cholesterol") and not rel("Height")
    assert not rel("3'-phosphoadenosine diphosphate levels")  # generic chemistry from CoA


def test_gene_genotypes(tmp_path, fixture_hubs):
    c, ref, genome = _setup(tmp_path, fixture_hubs)
    t = reactions.trace(c, "ALA")
    found = enzymes.gene_genotypes(genome, ref, t.genes, enzymes.relevance(c, t.mol_keys))
    fads1 = found["FADS1"]
    assert fads1.catalog_snps == 1 and [s.rsid for s in fads1.snps] == ["rs174547"]
    traits = [a.trait for a in fads1.snps[0].associations]
    # relevant + effect size known first; then relevant without effect; HDL (not relevant) dropped
    assert traits[0].startswith("Plasma omega-3") and traits[1] == "Docosahexaenoic acid levels"
    assert fads1.snps[0].associations[0].copies == 1
    assert found["ELOVL2"].catalog_snps == 2 and found["ELOVL2"].snps[0].associations[0].copies == 0
    text = enzymes.format_genotypes(found)
    assert "rs174547 TC  *Plasma omega-3" in text and "C x1; 0.1 unit decrease" in text
    assert "ACOT8" in text.split("No significant")[1]
