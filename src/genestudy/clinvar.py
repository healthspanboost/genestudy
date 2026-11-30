"""Import NCBI ClinVar into the local reference database.

Source: https://www.ncbi.nlm.nih.gov/clinvar/  (public domain).
Only single-nucleotide variants with an rsid are kept, and variants classified
solely as benign are skipped. Alleles come from the GRCh38 rows: we match on
rsid, and allele letters on the plus strand are the same as 23andMe's (GRCh37)
genotypes, but GRCh37 has sites where the reference itself carries the risk
allele (e.g. rs6025, Factor V Leiden), which garbles ref/alt there.
"""
from __future__ import annotations

import csv
import gzip
import sqlite3
from datetime import datetime, timezone
from pathlib import Path
from typing import Iterator

from .download import download, remote_release
from .gwas import connect as _connect_ref, current_release as _release

URL = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz"

SCHEMA = """
CREATE TABLE IF NOT EXISTS clinvar_variants (
    rsid            TEXT NOT NULL,
    ref_allele      TEXT NOT NULL,   -- GRCh38 plus strand
    alt_allele      TEXT NOT NULL,
    gene            TEXT,
    significance    TEXT,            -- e.g. "Pathogenic", "Uncertain significance"
    review_status   TEXT,
    stars           INTEGER,         -- ClinVar review stars, 0-4
    conditions      TEXT,            -- '|'-separated phenotype list
    origin          TEXT,
    last_evaluated  TEXT,
    variation_id    TEXT
);
CREATE INDEX IF NOT EXISTS idx_clinvar_rsid ON clinvar_variants(rsid);
"""

STARS = {
    "practice guideline": 4,
    "reviewed by expert panel": 3,
    "criteria provided, multiple submitters, no conflicts": 2,
    "criteria provided, single submitter": 1,
    "criteria provided, conflicting classifications": 1,
}
BENIGN_ONLY = {"Benign", "Likely benign", "Benign/Likely benign"}


def connect(db_path: str | Path) -> sqlite3.Connection:
    conn = _connect_ref(db_path)
    conn.executescript(SCHEMA)
    return conn


def parse_rows(lines: Iterator[str]) -> Iterator[tuple]:
    reader = csv.reader(lines, delimiter="\t")
    header = next(reader)
    ix = {name.lstrip("#"): i for i, name in enumerate(header)}
    for row in reader:
        if (row[ix["Assembly"]] != "GRCh38" or row[ix["RS# (dbSNP)"]] == "-1"
                or row[ix["Type"]] != "single nucleotide variant"):
            continue
        ref, alt = row[ix["ReferenceAlleleVCF"]], row[ix["AlternateAlleleVCF"]]
        if len(ref) != 1 or len(alt) != 1 or ref == alt or not {ref, alt} <= set("ACGT"):
            continue
        sig = row[ix["ClinicalSignificance"]]
        if sig in BENIGN_ONLY:
            continue
        review = row[ix["ReviewStatus"]]
        yield (
            "rs" + row[ix["RS# (dbSNP)"]], ref, alt, row[ix["GeneSymbol"]] or None,
            sig, review, STARS.get(review, 0), row[ix["PhenotypeList"]] or None,
            row[ix["OriginSimple"]] or None, row[ix["LastEvaluated"]] or None,
            row[ix["VariationID"]] or None,
        )


def load(conn: sqlite3.Connection, source: Path, release: str | None = None) -> int:
    source = Path(source)
    opener = gzip.open if source.suffix == ".gz" else open
    with opener(source, "rt", encoding="utf-8", errors="replace", newline="") as f, conn:
        conn.execute("DELETE FROM clinvar_variants")
        conn.executemany(f"INSERT INTO clinvar_variants VALUES ({','.join('?' * 11)})",
                         parse_rows(f))
        n = conn.execute("SELECT COUNT(*) FROM clinvar_variants").fetchone()[0]
        conn.execute("INSERT OR REPLACE INTO sources VALUES ('clinvar', ?, ?, ?)",
                     (release or source.name,
                      datetime.now(timezone.utc).isoformat(timespec="seconds"), n))
    return n


def current_release(conn: sqlite3.Connection) -> str | None:
    return _release(conn, "clinvar")


def fetch(conn: sqlite3.Connection, cache_dir: Path, force: bool = False) -> tuple[bool, int]:
    release = remote_release(URL)
    if not force and release == current_release(conn):
        return False, conn.execute("SELECT COUNT(*) FROM clinvar_variants").fetchone()[0]
    dest = download(URL, cache_dir / "clinvar_variant_summary.txt.gz")
    return True, load(conn, dest, release)
