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


def _has_table(conn: sqlite3.Connection, table: str) -> bool:
    return conn.execute("SELECT 1 FROM ref.sqlite_master WHERE type='table' AND name=?",
                        (table,)).fetchone() is not None


def find_matches(genome_db: str | Path, reference_db: str | Path,
                 max_p: float = 5e-8, rsid: str | None = None,
                 trait_like: str | None = None,
                 mapped_traits: list[str] | None = None) -> list[Match]:
    """Join genome with GWAS associations. Defaults to genome-wide significance.
    `mapped_traits` restricts to exact GWAS Catalog (EFO) trait terms."""
    conn = sqlite3.connect(genome_db)
    conn.execute("ATTACH DATABASE ? AS ref", (str(reference_db),))
    if not _has_table(conn, "gwas_associations"):
        return []  # source not loaded; the agent's tools report that separately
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
    if mapped_traits is not None:
        sql += f" AND a.mapped_trait IN ({','.join('?' * len(mapped_traits)) or "''"})"
        params += list(mapped_traits)
    sql += " ORDER BY a.p_value"
    out = []
    for r in conn.execute(sql, params):
        copies, note = count_copies(r[1], r[2])
        out.append(Match(r[0], r[1], r[2], copies, note, *r[3:]))
    return out


@dataclass
class ClinVarMatch:
    rsid: str
    genotype: str
    gene: str | None
    alt_allele: str
    copies: int          # copies of the ClinVar (alternate) allele
    significance: str
    stars: int
    conditions: str | None
    variation_id: str | None


# Significance terms worth surfacing by default. ClinVar labels some well-known
# variants only as "risk factor" or "drug response" (e.g. Factor V Leiden).
NOTABLE = ("pathogenic", "likely pathogenic", "risk factor", "drug response")


def is_notable(significance: str) -> bool:
    s = significance.lower()
    if s.startswith("conflicting"):
        return False
    terms = {t.strip() for part in s.split(";") for t in part.split("/")}
    terms |= {t.split(",")[0].strip() for t in terms}  # "pathogenic, low penetrance"
    return bool(terms & set(NOTABLE))


def find_clinvar(genome_db: str | Path, reference_db: str | Path, min_stars: int = 1,
                 notable_only: bool = True, carriers_only: bool = True,
                 rsid: str | None = None) -> list[ClinVarMatch]:
    """Variants where the user carries the ClinVar allele. Both are plus strand,
    so no strand flipping is needed. Defaults to notable significance
    (see NOTABLE) with at least one review star."""
    conn = sqlite3.connect(genome_db)
    conn.execute("ATTACH DATABASE ? AS ref", (str(reference_db),))
    if not _has_table(conn, "clinvar_variants"):
        return []  # source not loaded; the agent's tools report that separately
    sql = """
        SELECT g.rsid, g.genotype, c.gene, c.alt_allele, c.significance,
               c.stars, c.conditions, c.variation_id, c.ref_allele
        FROM genotypes g JOIN ref.clinvar_variants c ON c.rsid = g.rsid
        WHERE g.genotype IS NOT NULL AND c.stars >= ?
    """
    params: list = [min_stars]
    if rsid:
        sql += " AND g.rsid = ?"; params.append(rsid)
    sql += " ORDER BY c.stars DESC, g.rsid"
    out = []
    for r in conn.execute(sql, params):
        genotype, alt, ref = r[1], r[3], r[8]
        if notable_only and not is_notable(r[4] or ""):
            continue
        if not set(genotype) <= {ref, alt}:
            continue  # genotype doesn't fit this record's alleles: skip, don't guess
        copies = genotype.count(alt)
        if carriers_only and copies == 0:
            continue
        out.append(ClinVarMatch(r[0], genotype, r[2], alt, copies, r[4], r[5], r[6], r[7]))
    return out
