"""The user's genotype at the enzyme genes of a traced pathway.

For each gene: the user's SNPs with genome-wide significant GWAS associations
mapped to that gene, and notable ClinVar variants they carry in it. Associations
whose trait names a molecule of the traced pathway (e.g. 'docosahexaenoic acid
levels' for the ALA -> DHA chain) are marked relevant and shown first.
"""
from __future__ import annotations

import re
import sqlite3
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path

from . import match, reactions
from .pathways import split_genes

STEM = 9  # letters compared when matching a molecule's name against a trait


@dataclass
class Association:
    trait: str
    effect_allele: str | None
    copies: int | None
    or_beta: float | None
    ci_text: str | None     # says whether or_beta is an OR or a beta, and its direction
    p_value: float | None
    pubmed_id: str | None
    strand_note: str | None
    relevant: bool

    @property
    def rank(self) -> tuple:
        """Most useful first: about this pathway, strand trustworthy, effect size known, strongest."""
        return (not self.relevant, self.copies is None or self.strand_note is not None,
                self.or_beta is None, self.p_value if self.p_value is not None else 1.0)


@dataclass
class Snp:
    rsid: str
    genotype: str
    associations: list[Association]  # most useful first (see Association.rank)

    @property
    def best(self) -> tuple:
        return self.associations[0].rank


@dataclass
class GeneGenotype:
    symbol: str
    snps: list[Snp] = field(default_factory=list)  # best first
    catalog_snps: int = 0                           # significant SNPs the Catalog maps to the gene
    clinvar: list[match.ClinVarMatch] = field(default_factory=list)


# --- which traits are about this pathway -----------------------------------

def _tokens(text: str) -> set[str]:
    return {t.lower()[:STEM] for t in re.findall(r"[A-Za-z]+", text) if len(t) >= STEM}


_OMEGA = {"3": re.compile(r"\b(omega|n|ω)[- ]?3\b", re.I), "6": re.compile(r"\b(omega|n|ω)[- ]?6\b", re.I)}


@dataclass
class Relevance:
    stems: set[str]
    omegas: list[re.Pattern]

    def __call__(self, trait: str) -> bool:
        return bool(_tokens(trait) & self.stems) or any(p.search(trait) for p in self.omegas)


def relevance(conn: sqlite3.Connection, mol_keys: set[str]) -> Relevance:
    """Distinctive name stems of the pathway's molecules ('docosahex', 'linolenic', ...).
    Stems that also occur in names of currency molecules (CoA, ATP, ...) are generic
    chemistry ('phosphoadenosine', 'diphosphate') and are dropped."""
    def names(keys: set[str]) -> list[str]:
        if not keys:
            return []
        m = ",".join("?" * len(keys))
        return [n for (n,) in conn.execute(
            f"SELECT name FROM molecule_names WHERE via = 'same' AND mol_key IN ({m}) "
            f"UNION SELECT name FROM entities WHERE mol_key IN ({m})", (*keys, *keys))]
    mine = names(mol_keys)
    generic = {t for n in names(reactions._hubs(conn) - mol_keys) for t in _tokens(n)}
    stems = {t for n in mine for t in _tokens(n)} - generic
    return Relevance(stems, [p for p in _OMEGA.values() if any(p.search(n) for n in mine)])


# --- the user's variants ----------------------------------------------------

def gene_genotypes(genome_db: str | Path, reference_db: str | Path, genes: list[str],
                   is_relevant=lambda trait: False, max_p: float = 5e-8,
                   per_snp: int = 2) -> dict[str, GeneGenotype]:
    out = {g: GeneGenotype(g) for g in genes}
    if not genes:
        return out
    conn = sqlite3.connect(genome_db)
    conn.execute("ATTACH DATABASE ? AS ref", (str(reference_db),))
    like = " OR ".join("a.gene LIKE ?" for _ in genes)
    rows = conn.execute(f"""
        SELECT a.rsid, a.gene, g.genotype, a.risk_allele, a.trait, a.or_beta, a.ci_text,
               a.p_value, a.pubmed_id
        FROM ref.gwas_associations a LEFT JOIN genotypes g ON g.rsid = a.rsid
        WHERE (a.p_value IS NULL OR a.p_value <= ?) AND ({like})""",
        (max_p, *(f"%{g}%" for g in genes))).fetchall()
    catalog: dict[str, set[str]] = defaultdict(set)
    assoc: dict[tuple[str, str], list[Association]] = defaultdict(list)
    genotype_of: dict[str, str] = {}
    for rsid, gene_field, gt, risk, trait, or_beta, ci, p, pmid in rows:
        for g in split_genes(gene_field) & set(genes):
            catalog[g].add(rsid)
            if gt:  # on the user's chip and called
                genotype_of[rsid] = gt
                copies, note = match.count_copies(gt, risk)
                assoc[(g, rsid)].append(Association(trait, risk, copies, or_beta, ci, p, pmid,
                                                    note, is_relevant(trait)))
    for (g, rsid), items in assoc.items():
        seen, best = set(), []
        for a in sorted(items, key=lambda a: a.rank):
            if a.trait.lower() not in seen:  # the same trait from several studies: keep strongest
                seen.add(a.trait.lower())
                best.append(a)
        out[g].snps.append(Snp(rsid, genotype_of[rsid], best[:per_snp]))
    for g in genes:
        out[g].snps.sort(key=lambda s: s.best)
        out[g].catalog_snps = len(catalog[g])
    has_clinvar = conn.execute(
        "SELECT 1 FROM ref.sqlite_master WHERE name = 'clinvar_variants'").fetchone()
    for v in match.find_clinvar(genome_db, reference_db) if has_clinvar else []:
        for g in split_genes(v.gene) & set(genes):
            out[g].clinvar.append(v)
    return out


def _num(v: float | None) -> str:
    return "" if v is None else f"{v:.3g}"


def _p(p: float) -> str:
    return "<1e-300" if p == 0 else f"{p:.0e}"  # the Catalog stores underflowed p-values as 0


def format_genotypes(found: dict[str, GeneGenotype], per_gene: int = 3) -> str:
    out = ["Your genotype at these enzymes (GWAS, genome-wide significant; * = trait about "
           "molecules in this pathway; 'x2' = copies of the effect allele you carry):"]
    silent = []
    for g, gg in found.items():
        if not gg.snps and not gg.clinvar:
            silent.append(f"{g} ({gg.catalog_snps} known SNPs, none on your chip)"
                          if gg.catalog_snps else g)
            continue
        out.append(f"{g}: {len(gg.snps)} of your SNPs have associations "
                   f"(the Catalog maps {gg.catalog_snps} significant SNPs here; nearby SNPs "
                   "often carry the same signal)")
        for s in gg.snps[:per_gene]:
            for i, a in enumerate(s.associations):
                lead = f"  {s.rsid} {s.genotype}" if i == 0 else "  " + " " * (len(s.rsid) + len(s.genotype) + 1)
                copies = "?" if a.copies is None else a.copies
                effect = " ".join(x for x in (_num(a.or_beta), a.ci_text or "") if x)
                note = f" [{a.strand_note}]" if a.strand_note else ""
                out.append(f"{lead}  {'*' if a.relevant else ' '}{a.trait}: "
                           f"{a.effect_allele or '?'} x{copies}; {effect or 'effect n/a'}; "
                           f"p={_p(a.p_value)}; PMID {a.pubmed_id}{note}"
                           if a.p_value is not None else f"{lead}  {a.trait}")
        if len(gg.snps) > per_gene:
            out.append(f"  ... {len(gg.snps) - per_gene} more of your SNPs (use lookup_snp)")
        for v in gg.clinvar:
            out.append(f"  ClinVar: {v.rsid} {v.genotype} {v.significance} ({v.stars} stars), "
                       f"{v.alt_allele} x{v.copies}: {(v.conditions or '').split('|')[0]}. "
                       "Consumer chips often mis-call these; confirm clinically.")
    if silent:
        out.append("No significant GWAS or notable ClinVar findings on your chip for: "
                   + ", ".join(silent) + ". That means no data, not 'normal'.")
    return "\n".join(out)
