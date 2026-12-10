"""Which nutrients (minerals, vitamins) each enzyme needs, from UniProt (CC BY 4.0).

Three UniProt fields are used, most reliable first:
- cofactor: curated cofactor annotations (e.g. CBS needs pyridoxal 5'-phosphate),
- binding site: ligands seen bound to the protein (e.g. CBS binds heme),
- domain: domains named for what they bind (e.g. FADS2's cytochrome b5 heme-binding domain).

Only cofactors that map to a nutrient are kept; ATP, substrates and the like are not.
"""
from __future__ import annotations

import csv
import gzip
import re
import sqlite3
import urllib.request
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

from .download import _open, obtain, release_or_local, USER_AGENT
from .gwas import connect as _connect_ref, current_release as _release

URL = ("https://rest.uniprot.org/uniprotkb/stream?query=organism_id:9606+AND+reviewed:true"
       "&fields=accession,gene_primary,cc_cofactor,ft_binding,ft_domain&format=tsv&compressed=true")
FILENAME = "uniprot_human_cofactors.tsv.gz"

# ChEBI cofactor -> nutrient the body needs to make or supply it.
NUTRIENTS = {
    "CHEBI:29033": "iron", "CHEBI:29034": "iron", "CHEBI:24875": "iron",
    "CHEBI:30413": "iron", "CHEBI:60344": "iron", "CHEBI:61717": "iron",       # heme, heme b/c
    "CHEBI:49883": "iron", "CHEBI:190135": "iron", "CHEBI:21137": "iron",      # iron-sulfur clusters
    "CHEBI:29105": "zinc",
    "CHEBI:18420": "magnesium",
    "CHEBI:29035": "manganese",
    "CHEBI:29108": "calcium",
    "CHEBI:29036": "copper", "CHEBI:23378": "copper",
    "CHEBI:71302": "molybdenum",
    "CHEBI:58937": "vitamin B1 (thiamine)",
    "CHEBI:57692": "vitamin B2 (riboflavin)", "CHEBI:58210": "vitamin B2 (riboflavin)",
    "CHEBI:57540": "vitamin B3 (niacin)", "CHEBI:58349": "vitamin B3 (niacin)",
    "CHEBI:597326": "vitamin B6 (pyridoxine)",
    "CHEBI:57586": "vitamin B7 (biotin)",
    "CHEBI:15636": "vitamin B9 (folate)",
    "CHEBI:18408": "vitamin B12 (cobalamin)", "CHEBI:28115": "vitamin B12 (cobalamin)",
    "CHEBI:38290": "vitamin C (ascorbate)",
}
# NAD(P) is bound by hundreds of enzymes as a substrate; count it only when curated as a cofactor.
_CURATED_ONLY = {"CHEBI:57540", "CHEBI:58349"}

# Domain name -> (cofactor, nutrient). Zinc fingers and LIM domains are left out: their
# zinc is structural, and they would add most transcription factors.
DOMAINS = [
    (re.compile(r"heme-binding", re.I), "heme", "iron"),
    (re.compile(r"diiron|iron-sulfur|\b2Fe-2S\b|\b4Fe-4S\b", re.I), "iron", "iron"),
    (re.compile(r"\bFAD-binding|\bFMN", re.I), "FAD/FMN", "vitamin B2 (riboflavin)"),
    (re.compile(r"biotinyl-binding|biotin carboxylation", re.I), "biotin", "vitamin B7 (biotin)"),
]

SCHEMA = """
CREATE TABLE IF NOT EXISTS enzyme_cofactors (
    symbol    TEXT NOT NULL,   -- gene symbol (UniProt primary gene name)
    nutrient  TEXT NOT NULL,   -- e.g. 'iron', 'vitamin B6 (pyridoxine)'
    cofactor  TEXT NOT NULL,   -- e.g. 'heme', "pyridoxal 5'-phosphate"
    source    TEXT NOT NULL,   -- cofactor, binding site or domain
    PRIMARY KEY (symbol, nutrient, cofactor, source)
);
CREATE INDEX IF NOT EXISTS idx_cofactors_nutrient ON enzyme_cofactors(nutrient);
"""

_COFACTOR = re.compile(r'Name=([^;]+); Xref=ChEBI:(CHEBI:\d+)')
_LIGAND = re.compile(r'/ligand="([^"]+)"; /ligand_id="ChEBI:(CHEBI:\d+)"')
_DOMAIN = re.compile(r'/note="([^"]+)"')
_ION = re.compile(r"^[A-Z][a-z]?(\(\d\+\)| cation)$")  # Zn(2+), Fe cation


def connect(db_path: str | Path) -> sqlite3.Connection:
    conn = _connect_ref(db_path)
    conn.executescript(SCHEMA)
    return conn


def parse(path: Path):
    """Yield (symbol, nutrient, cofactor, source) rows."""
    with gzip.open(path, "rt", encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            sym = (r.get("Gene Names (primary)") or "").split(";")[0].strip()
            if not sym:
                continue
            for name, chebi in _COFACTOR.findall(r.get("Cofactor") or ""):
                if chebi in NUTRIENTS:
                    yield sym, NUTRIENTS[chebi], name, "cofactor"
            for name, chebi in _LIGAND.findall(r.get("Binding site") or ""):
                if chebi in NUTRIENTS and chebi not in _CURATED_ONLY:
                    yield sym, NUTRIENTS[chebi], name, "binding site"
            for note in _DOMAIN.findall(r.get("Domain [FT]") or ""):
                for pattern, cofactor, nutrient in DOMAINS:
                    if pattern.search(note):
                        yield sym, nutrient, cofactor, "domain"


def load(conn: sqlite3.Connection, path: Path, release: str | None = None) -> int:
    rows = set(parse(path))
    with conn:
        conn.execute("DELETE FROM enzyme_cofactors")
        conn.executemany("INSERT INTO enzyme_cofactors VALUES (?,?,?,?)", rows)
        n = conn.execute("SELECT COUNT(*) FROM enzyme_cofactors").fetchone()[0]
        conn.execute("INSERT OR REPLACE INTO sources VALUES ('uniprot-cofactors', ?, ?, ?)",
                     (release or "local", datetime.now(timezone.utc).isoformat(timespec="seconds"), n))
    return n


def current_release(conn: sqlite3.Connection) -> str | None:
    return _release(conn, "uniprot-cofactors")


def remote_uniprot_release() -> str:
    req = urllib.request.Request(URL.replace("/stream?", "/search?") + "&size=1", method="HEAD",
                                 headers={"User-Agent": USER_AGENT})
    with _open(req, 60) as resp:
        return resp.headers.get("X-UniProt-Release", "unknown")


def fetch(conn: sqlite3.Connection, cache_dir: Path, force: bool = False,
          local_dir: Path | None = None) -> tuple[bool, int]:
    release = release_or_local(remote_uniprot_release, local_dir)
    if not force and not local_dir and release != "unknown" and release == current_release(conn):
        return False, 0
    return True, load(conn, obtain(URL, cache_dir, local_dir, FILENAME), release)


def needs(conn: sqlite3.Connection, symbols: list[str]) -> dict[str, list[str]]:
    """Gene symbol -> nutrients its protein needs, e.g. {'FADS2': ['iron (heme)']}."""
    out: dict[str, set[str]] = defaultdict(set)
    if not symbols:
        return {}
    for sym, nutrient, cofactor in conn.execute(f"""
            SELECT symbol, nutrient, cofactor FROM enzyme_cofactors
            WHERE symbol IN ({','.join('?' * len(symbols))})""", symbols):
        short = nutrient.split(" (")[0]
        plain_ion = _ION.match(cofactor) or cofactor.lower() == short.lower()
        out[sym].add(short if plain_ion else f"{short} ({cofactor})")
    return {s: sorted(v) for s, v in out.items()}


def format_uses(nutrients: list[str], rows: list[tuple[str, int, list[str]]],
                limit: int = 25) -> str:
    if not nutrients:
        return ("No enzyme cofactor matches that. Try a mineral or vitamin, e.g. zinc, iron, "
                "magnesium, vitamin B6, B12, folate.")
    if not rows:
        return f"Nutrient(s) {', '.join(nutrients)}: no matching pathways."
    out = [f"Pathways whose enzymes need {', '.join(nutrients)} (UniProt cofactors; "
           f"{len(rows)} pathways, most reactions first):",
           "pathway\treactions\tenzyme genes"]
    out += [f"{name}\t{n}\t{', '.join(genes)}" for name, n, genes in rows[:limit]]
    if len(rows) > limit:
        out.append(f"... {len(rows) - limit} more pathways; narrow with a pathway filter.")
    return "\n".join(out)


def find_nutrients(conn: sqlite3.Connection, query: str) -> list[str]:
    q = query.strip().lower()
    return [n for (n,) in conn.execute("""
        SELECT DISTINCT nutrient FROM enzyme_cofactors
        WHERE lower(nutrient) LIKE ? OR lower(cofactor) LIKE ? ORDER BY nutrient""",
        (f"%{q}%", f"%{q}%"))]


def uses(conn: sqlite3.Connection, query: str, pathway_like: str | None = None
         ) -> tuple[list[str], list[tuple[str, int, list[str]]]]:
    """Pathways with reactions catalysed by enzymes needing this nutrient.
    Returns (matched nutrients, [(pathway name, reaction count, gene symbols)])."""
    nutrients = find_nutrients(conn, query)
    if not nutrients:
        return [], []
    size = dict(conn.execute("SELECT pathway_id, COUNT(*) FROM reaction_pathways GROUP BY pathway_id"))
    sql = f"""
        SELECT DISTINCT eg.symbol, p.reaction_id, rp.pathway_id, ps.name
        FROM enzyme_cofactors c
        JOIN entity_genes eg ON eg.symbol = c.symbol
        JOIN participants p ON p.entity_id = eg.entity_id AND p.role = 'catalyst'
        JOIN reaction_pathways rp ON rp.reaction_id = p.reaction_id
        JOIN pathway_summaries ps ON ps.pathway_id = rp.pathway_id
        WHERE c.nutrient IN ({','.join('?' * len(nutrients))})"""
    # Each reaction counts once, under its most specific pathway.
    best: dict[str, tuple[str, str]] = {}
    genes_of: dict[str, set[str]] = defaultdict(set)
    for sym, rid, pid, name in conn.execute(sql, nutrients):
        genes_of[rid].add(sym)
        if rid not in best or size.get(pid, 1 << 30) < size.get(best[rid][0], 1 << 30):
            best[rid] = (pid, name)
    by_pw: dict[str, tuple[set[str], set[str]]] = defaultdict(lambda: (set(), set()))
    for rid, (_, name) in best.items():
        if pathway_like and pathway_like.lower() not in name.lower():
            continue
        by_pw[name][0].add(rid)
        by_pw[name][1].update(genes_of[rid])
    rows = sorted(((n, len(r), sorted(g)) for n, (r, g) in by_pw.items()),
                  key=lambda x: (-x[1], x[0]))
    return nutrients, rows
