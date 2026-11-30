"""Match a user's genotypes against reference associations, locally."""
from __future__ import annotations

import sqlite3
from dataclasses import dataclass
from pathlib import Path

COMPLEMENT = str.maketrans("ACGT", "TGCA")


@dataclass
class Match:
    rsid: str
    genotype: str
    risk_allele: str | None
    copies: int | None      # risk-allele copies in genotype; None if unknown
    strand_note: str | None  # set when strand can't be trusted
    trait: str
    gene: str | None
    or_beta: float | None
    p_value: float | None
    pubmed_id: str | None


def count_copies(genotype: str, risk: str | None) -> tuple[int | None, str | None]:
    if not risk or len(risk) != 1:
        return None, "risk allele not reported"
    # A/T and C/G SNPs read the same on both strands, so a match can't be trusted.
    alleles = set(genotype) | {risk}
    ambiguous = alleles in ({"A", "T"}, {"C", "G"})
    if risk in genotype:
        return genotype.count(risk), "A/T or C/G SNP: strand ambiguous" if ambiguous else None
    comp = risk.translate(COMPLEMENT)
    if comp in genotype and not ambiguous:
        return genotype.count(comp), "matched on opposite strand"
    return 0, "A/T or C/G SNP: strand ambiguous" if ambiguous else None


def find_matches(genome_db: str | Path, reference_db: str | Path,
                 max_p: float = 5e-8, rsid: str | None = None,
                 trait_like: str | None = None) -> list[Match]:
    """Join genome with GWAS associations. Defaults to genome-wide significance."""
    conn = sqlite3.connect(genome_db)
    conn.execute("ATTACH DATABASE ? AS ref", (str(reference_db),))
    sql = """
        SELECT g.rsid, g.genotype, a.risk_allele, a.trait, a.gene,
               a.or_beta, a.p_value, a.pubmed_id
        FROM genotypes g JOIN ref.gwas_associations a ON a.rsid = g.rsid
        WHERE g.genotype IS NOT NULL AND (a.p_value IS NULL OR a.p_value <= ?)
    """
    params: list = [max_p]
    if rsid:
        sql += " AND g.rsid = ?"; params.append(rsid)
    if trait_like:
        sql += " AND (a.trait LIKE ? OR a.mapped_trait LIKE ?)"
        params += [f"%{trait_like}%"] * 2
    sql += " ORDER BY a.p_value"
    out = []
    for r in conn.execute(sql, params):
        copies, note = count_copies(r[1], r[2])
        out.append(Match(r[0], r[1], r[2], copies, note, *r[3:]))
    return out
