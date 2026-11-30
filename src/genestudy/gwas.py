"""Import the NHGRI-EBI GWAS Catalog into a local reference database.

The reference DB is public data, kept separate from the private genome DB.
Source: https://www.ebi.ac.uk/gwas/  (free to use; cite the Catalog).
"""
from __future__ import annotations

import csv
import io
import re
import sqlite3
import urllib.request
import zipfile
from datetime import datetime, timezone
from pathlib import Path
from typing import Iterator

RELEASE_DIR = "https://ftp.ebi.ac.uk/pub/databases/gwas/releases/latest/"
ASSOC_FILE = "gwas-catalog-associations_ontology-annotated-full.zip"
USER_AGENT = "genestudy (open-source; https://github.com/healthspanboost/genestudy)"

SCHEMA = """
CREATE TABLE IF NOT EXISTS gwas_associations (
    rsid            TEXT NOT NULL,
    risk_allele     TEXT,          -- NULL when the Catalog reports '?'
    risk_allele_freq REAL,
    trait           TEXT NOT NULL, -- as reported by the study
    mapped_trait    TEXT,          -- EFO ontology term(s)
    mapped_trait_uri TEXT,
    gene            TEXT,
    p_value         REAL,
    pvalue_mlog     REAL,
    or_beta         REAL,
    ci_text         TEXT,          -- distinguishes OR vs beta (e.g. "[1.1-1.3]" vs "unit increase")
    sample_size     TEXT,
    pubmed_id       TEXT,
    study_accession TEXT,
    date_added      TEXT
);
CREATE INDEX IF NOT EXISTS idx_gwas_rsid ON gwas_associations(rsid);
CREATE TABLE IF NOT EXISTS sources (
    name        TEXT PRIMARY KEY,
    release     TEXT,   -- server Last-Modified of the downloaded file
    fetched_at  TEXT,
    row_count   INTEGER
);
"""

_RSID = re.compile(r"^rs\d+$")


def connect(db_path: str | Path) -> sqlite3.Connection:
    conn = sqlite3.connect(db_path)
    conn.executescript(SCHEMA)
    return conn


def _float(s: str) -> float | None:
    try:
        return float(s)
    except (TypeError, ValueError):
        return None


def parse_rows(lines: Iterator[str]) -> Iterator[tuple]:
    """Yield DB rows from the Catalog TSV. Keeps single-SNP associations only
    (haplotypes and SNP-SNP interactions are skipped for now)."""
    csv.field_size_limit(1 << 30)
    for row in csv.DictReader(lines, delimiter="\t"):
        rsid = row["SNPS"].strip()
        if not _RSID.match(rsid):
            continue
        strongest = row["STRONGEST SNP-RISK ALLELE"].strip()
        allele = strongest.rsplit("-", 1)[-1] if "-" in strongest else ""
        risk_allele = allele if allele and set(allele) <= set("ACGT") else None
        yield (
            rsid, risk_allele, _float(row["RISK ALLELE FREQUENCY"]),
            row["DISEASE/TRAIT"], row["MAPPED_TRAIT"] or None,
            row["MAPPED_TRAIT_URI"] or None, row["MAPPED_GENE"] or None,
            _float(row["P-VALUE"]), _float(row["PVALUE_MLOG"]),
            _float(row["OR or BETA"]), row["95% CI (TEXT)"] or None,
            row["INITIAL SAMPLE SIZE"] or None, row["PUBMEDID"] or None,
            row["STUDY ACCESSION"] or None, row["DATE ADDED TO CATALOG"] or None,
        )


def _iter_zip_tsv(zip_path: Path) -> Iterator[str]:
    with zipfile.ZipFile(zip_path) as zf:
        name = next(n for n in zf.namelist() if n.endswith(".tsv"))
        with zf.open(name) as raw:
            yield from io.TextIOWrapper(raw, encoding="utf-8", errors="replace", newline="")


def load(conn: sqlite3.Connection, source: Path, release: str | None = None) -> int:
    """Replace the GWAS table with the contents of `source` (.zip or .tsv)."""
    source = Path(source)
    if source.suffix == ".zip":
        lines = _iter_zip_tsv(source)
    else:
        lines = open(source, encoding="utf-8", errors="replace", newline="")
    with conn:
        conn.execute("DELETE FROM gwas_associations")
        conn.executemany(
            f"INSERT INTO gwas_associations VALUES ({','.join('?' * 15)})",
            parse_rows(lines),
        )
        n = conn.execute("SELECT COUNT(*) FROM gwas_associations").fetchone()[0]
        conn.execute(
            "INSERT OR REPLACE INTO sources VALUES ('gwas_catalog', ?, ?, ?)",
            (release or source.name, datetime.now(timezone.utc).isoformat(timespec="seconds"), n),
        )
    return n


def current_release(conn: sqlite3.Connection) -> str | None:
    row = conn.execute("SELECT release FROM sources WHERE name='gwas_catalog'").fetchone()
    return row[0] if row else None


def remote_release(url: str = RELEASE_DIR + ASSOC_FILE) -> str:
    req = urllib.request.Request(url, method="HEAD", headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=60) as resp:
        return resp.headers.get("Last-Modified", "unknown")


def fetch(conn: sqlite3.Connection, cache_dir: Path, force: bool = False) -> tuple[bool, int]:
    """Download and import the latest Catalog if it changed. Returns (updated, rows)."""
    url = RELEASE_DIR + ASSOC_FILE
    release = remote_release(url)
    if not force and release == current_release(conn):
        n = conn.execute("SELECT COUNT(*) FROM gwas_associations").fetchone()[0]
        return False, n
    cache_dir.mkdir(parents=True, exist_ok=True)
    dest = cache_dir / ASSOC_FILE
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=600) as resp, open(dest, "wb") as out:
        while chunk := resp.read(1 << 20):
            out.write(chunk)
    return True, load(conn, dest, release)
