from pathlib import Path

import pytest

from genestudy import reactions

FIX = Path(__file__).parent / "fixtures" / "reactions"


@pytest.fixture
def conn(tmp_path, monkeypatch):
    c = reactions.connect(tmp_path / "ref.db")
    counts = reactions.load(c, reactions.local_files(FIX), "test")
    assert counts["reactions"] == 16 and counts["pathway_summaries"] == 2
    # Too few reactions here for degree-based detection: name the currency molecules.
    currency = ("ATP", "ADP", "PPi", "adenosine 5'-monophosphate", "CoA-SH", "H2O", "O2", "NADH",
                "NAD+", "NADPH", "NADP+", "CO2", "Malonyl-CoA", "H2O2", "Ac-CoA", "PI")
    hubs = {k for (k,) in c.execute(f"SELECT mol_key FROM entities WHERE name IN "
                                    f"({','.join('?' * len(currency))})", currency)}
    monkeypatch.setattr(reactions, "_hubs", lambda _: hubs)
    return c


def test_load_maps_enzymes_to_genes(conn):
    genes = {g for (g,) in conn.execute("""
        SELECT symbol FROM entity_genes JOIN participants USING (entity_id)
        WHERE role = 'catalyst'""")}
    assert {"FADS1", "FADS2", "ELOVL2", "ELOVL5", "ACSL1", "ALOX15"} <= genes
    # one entity row per compartment, shared molecule key across compartments
    keys = {k for (k,) in conn.execute("SELECT mol_key FROM entities WHERE name = 'DHA'")}
    assert keys == {"CHEBI:77016"}


def test_trace_ala_to_dha(conn):
    t = reactions.trace(conn, "alpha-linolenic acid")  # found via reaction names -> ALA
    assert t.start == ["ALA"] and not t.truncated
    assert t.core_pathways == ["alpha-linolenic acid (ALA) metabolism"]
    chain = [(s.inputs, s.outputs, s.enzymes) for s in t.steps]
    assert chain[0] == (["ALA"], ["ALA-CoA"], ["ACSL1"])
    assert chain[1] == (["ALA-CoA"], ["SDA-CoA"], ["FADS2"])
    assert (["ETA-CoA"], ["EPA-CoA"], ["FADS1"]) in chain
    assert (["EPA-CoA"], ["DPA-CoA"], ["ELOVL2", "ELOVL5"]) in chain
    assert t.steps[-1].outputs == ["DHA"]  # moved back to the ER
    assert [s.depth for s in t.steps] == sorted(s.depth for s in t.steps)
    assert "NADH" in t.steps[1].cofactors
    # DHA's use in another pathway is reported, not followed
    assert t.exits["DHA"] == {"Biosynthesis of DHA-derived SPMs": 1}


def test_trace_unknown(conn):
    t = reactions.trace(conn, "unobtainium")
    assert t.steps == [] and t.start == []


def _found(conn, query):
    keys, others = reactions.find_molecules(conn, query)
    names = {n for (n,) in conn.execute(
        f"SELECT name FROM entities WHERE mol_key IN ({','.join('?' * len(keys))})", tuple(keys))}
    return names, others


def test_lookup_by_chebi_names(conn):
    assert _found(conn, "ALA")[0] == {"ALA"}                     # Reactome's own name
    assert _found(conn, "alpha-linolenic acid")[0] == {"ALA"}    # acid -> Reactome's anion
    assert _found(conn, "α-linolenic acid")[0] == {"ALA"}        # Greek letters
    assert _found(conn, "  Docosahexaenoic   ACID ")[0] == {"DHA"}
    assert _found(conn, "stearidonic acid")[0] == {"SDA-CoA"}    # only the CoA form is in Reactome
    assert _found(conn, "omega-3 fatty acid")[0] >= {"ALA", "DHA"}  # class -> members


def test_lookup_suggestions(conn):
    names, others = _found(conn, "omega-3")
    assert not names and others[0] == "omega-3 fatty acid"
    names, others = _found(conn, "docosahexaenoic acid")
    assert not any(o.lower() == "docosahexaenoic acid" for o in others)


def test_lookup_class_too_broad(conn, monkeypatch):
    monkeypatch.setattr(reactions, "MAX_CLASS_MEMBERS", 1)
    names, others = _found(conn, "omega-3 fatty acid")
    assert not names and {"ALA", "DHA"} <= set(others)
