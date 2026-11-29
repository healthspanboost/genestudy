"""SQLite storage for a user's genotypes."""
from __future__ import annotations

import sqlite3
from pathlib import Path
from typing import Iterable

from .parser import Variant

SCHEMA = """
CREATE TABLE IF NOT EXISTS genotypes (
    rsid        TEXT PRIMARY KEY,
    chromosome  TEXT NOT NULL,
    position    INTEGER NOT NULL,
    genotype    TEXT            -- NULL = no-call
);
CREATE INDEX IF NOT EXISTS idx_genotypes_locus ON genotypes(chromosome, position);
"""


def connect(db_path: str | Path) -> sqlite3.Connection:
    conn = sqlite3.connect(db_path)
    conn.executescript(SCHEMA)
    return conn


def load(conn: sqlite3.Connection, variants: Iterable[Variant]) -> int:
    with conn:
        cur = conn.executemany(
            "INSERT OR REPLACE INTO genotypes VALUES (?, ?, ?, ?)",
            ((v.rsid, v.chromosome, v.position, v.genotype) for v in variants),
        )
    return cur.rowcount


def get(conn: sqlite3.Connection, rsid: str) -> Variant | None:
    row = conn.execute(
        "SELECT rsid, chromosome, position, genotype FROM genotypes WHERE rsid = ?",
        (rsid,),
    ).fetchone()
    return Variant(*row) if row else None
