"""Group a user's findings by Reactome pathway."""
from __future__ import annotations

import re
import sqlite3
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path

from .match import find_clinvar, find_matches

_SPLIT = re.compile(r"\s+-\s+|\s*[,;]\s*")


def split_genes(mapped: str | None) -> set[str]:
    """GWAS MAPPED_GENE can be 'A', 'A, B' or 'A - B' (intergenic, between A and B)."""
    return {g for g in _SPLIT.split(mapped or "") if g and g != "NR"}


@dataclass
class PathwayHit:
    pathway_id: str
    name: str
    top_level: str
    genes: dict[str, list[str]] = field(default_factory=dict)  # symbol -> rsids


def finding_genes(genome_db: str | Path, reference_db: str | Path,
                  max_p: float = 5e-8) -> dict[str, set[str]]:
    """Gene symbol -> rsids where the user carries a risk/ClinVar allele."""
    genes: dict[str, set[str]] = defaultdict(set)
    for m in find_matches(genome_db, reference_db, max_p=max_p):
        if m.copies:
            for g in split_genes(m.gene):
                genes[g].add(m.rsid)
    for c in find_clinvar(genome_db, reference_db):
        for g in split_genes(c.gene):
            genes[g].add(c.rsid)
    return genes


def pathway_hits(genome_db: str | Path, reference_db: str | Path,
                 max_p: float = 5e-8, top_level: str | None = None) -> list[PathwayHit]:
    genes = finding_genes(genome_db, reference_db, max_p)
    if not genes:
        return []
    ref = sqlite3.connect(reference_db)
    ref.execute("CREATE TEMP TABLE my_genes(symbol TEXT PRIMARY KEY)")
    ref.executemany("INSERT INTO my_genes VALUES (?)", ((g,) for g in genes))
    sql = """
        SELECT p.pathway_id, p.name, p.top_level, g.symbol
        FROM my_genes m
        JOIN genes g ON g.symbol = m.symbol
        JOIN gene_pathways gp ON gp.gene_id = g.gene_id
        JOIN pathways p ON p.pathway_id = gp.pathway_id
    """
    params: list = []
    if top_level:
        sql += " WHERE p.top_level LIKE ?"; params.append(f"%{top_level}%")
    hits: dict[str, PathwayHit] = {}
    for pid, name, top, symbol in ref.execute(sql, params):
        h = hits.setdefault(pid, PathwayHit(pid, name, top))
        h.genes[symbol] = sorted(genes[symbol])
    return sorted(hits.values(), key=lambda h: (-len(h.genes), h.name))
