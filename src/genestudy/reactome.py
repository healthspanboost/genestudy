"""Import Reactome pathways and NCBI human gene info into the reference DB.

Reactome (https://reactome.org, CC0) maps NCBI gene IDs to pathways.
NCBI Gene (public domain) maps gene symbols to IDs and gives a short
description, letting us link GWAS/ClinVar gene symbols to pathways.
"""
from __future__ import annotations

import csv
import gzip
import sqlite3
from datetime import datetime, timezone
from pathlib import Path

from .download import obtain, release_or_local, remote_release
from .gwas import connect as _connect_ref, current_release as _release

REACTOME = "https://reactome.org/download/current/"
FILES = {
    "gene_pathway": REACTOME + "NCBI2Reactome.txt",
    "pathways": REACTOME + "ReactomePathways.txt",
    "relations": REACTOME + "ReactomePathwaysRelation.txt",
    "genes": "https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz",
}

SCHEMA = """
CREATE TABLE IF NOT EXISTS genes (
    gene_id     TEXT PRIMARY KEY,   -- NCBI Gene ID
    symbol      TEXT NOT NULL,
    description TEXT,
    gene_type   TEXT
);
CREATE INDEX IF NOT EXISTS idx_genes_symbol ON genes(symbol);
CREATE TABLE IF NOT EXISTS pathways (
    pathway_id  TEXT PRIMARY KEY,   -- e.g. R-HSA-196849
    name        TEXT NOT NULL,
    top_level   TEXT                -- root category, e.g. "Metabolism"
);
CREATE TABLE IF NOT EXISTS gene_pathways (
    gene_id     TEXT NOT NULL,
    pathway_id  TEXT NOT NULL,
    PRIMARY KEY (gene_id, pathway_id)
);
CREATE INDEX IF NOT EXISTS idx_gene_pathways_pw ON gene_pathways(pathway_id);
"""


def connect(db_path: str | Path) -> sqlite3.Connection:
    conn = _connect_ref(db_path)
    conn.executescript(SCHEMA)
    return conn


def _tsv(path: Path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", errors="replace", newline="") as f:
        yield from csv.reader(f, delimiter="\t")


def _top_levels(names: dict[str, str], relations: list[tuple[str, str]]) -> dict[str, str]:
    parents: dict[str, list[str]] = {}
    for parent, child in relations:
        parents.setdefault(child, []).append(parent)

    def root(pid: str, seen: set[str]) -> str:
        ps = [p for p in parents.get(pid, []) if p not in seen]
        if not ps:
            return pid
        return root(sorted(ps)[0], seen | {pid})  # first parent; deterministic

    return {pid: names.get(root(pid, set()), "") for pid in names}


def load(conn: sqlite3.Connection, files: dict[str, Path], release: str | None = None) -> dict[str, int]:
    names = {r[0]: r[1].strip() for r in _tsv(files["pathways"])
             if len(r) >= 3 and r[2] == "Homo sapiens"}
    relations = [(r[0], r[1]) for r in _tsv(files["relations"])
                 if len(r) >= 2 and r[0] in names and r[1] in names]
    tops = _top_levels(names, relations)
    gene_rows = (
        (r[1], r[2], r[8] if r[8] != "-" else None, r[9])
        for r in _tsv(files["genes"]) if r and r[0] == "9606"
    )
    gp_rows = {(r[0], r[1]) for r in _tsv(files["gene_pathway"])
               if len(r) >= 6 and r[5] == "Homo sapiens" and r[1] in names}
    with conn:
        for t in ("genes", "pathways", "gene_pathways"):
            conn.execute(f"DELETE FROM {t}")
        conn.executemany("INSERT OR REPLACE INTO genes VALUES (?,?,?,?)", gene_rows)
        conn.executemany("INSERT INTO pathways VALUES (?,?,?)",
                         ((pid, n, tops[pid]) for pid, n in names.items()))
        conn.executemany("INSERT INTO gene_pathways VALUES (?,?)", sorted(gp_rows))
        counts = {t: conn.execute(f"SELECT COUNT(*) FROM {t}").fetchone()[0]
                  for t in ("genes", "pathways", "gene_pathways")}
        conn.execute("INSERT OR REPLACE INTO sources VALUES ('reactome', ?, ?, ?)",
                     (release or "local", datetime.now(timezone.utc).isoformat(timespec="seconds"),
                      counts["gene_pathways"]))
    return counts


def current_release(conn: sqlite3.Connection) -> str | None:
    return _release(conn, "reactome")


def local_files(directory: Path) -> dict[str, Path]:
    return {k: Path(directory) / url.rsplit("/", 1)[-1] for k, url in FILES.items()}


def fetch(conn: sqlite3.Connection, cache_dir: Path, force: bool = False,
          local_dir: Path | None = None) -> tuple[bool, dict]:
    """Download what's needed; files already in `local_dir` are used instead."""
    release = release_or_local(lambda: remote_release(FILES["gene_pathway"]), local_dir)
    if not force and not local_dir and release == current_release(conn):
        return False, {}
    files = {k: obtain(url, cache_dir, local_dir) for k, url in FILES.items()}
    return True, load(conn, files, release)
