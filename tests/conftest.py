import pytest

from genestudy import reactions

# The reactions fixture is too small for degree-based currency detection: name them.
CURRENCY = ("ATP", "ADP", "PPi", "adenosine 5'-monophosphate", "CoA-SH", "H2O", "O2", "NADH",
            "NAD+", "NADPH", "NADP+", "CO2", "Malonyl-CoA", "H2O2", "Ac-CoA", "PI")


@pytest.fixture
def fixture_hubs(monkeypatch):
    """Call with a reactions connection to treat CURRENCY molecules as hubs."""
    def apply(conn):
        hubs = {k for (k,) in conn.execute(
            f"SELECT mol_key FROM entities WHERE name IN ({','.join('?' * len(CURRENCY))})",
            CURRENCY)}
        monkeypatch.setattr(reactions, "_hubs", lambda _: hubs)
    return apply
