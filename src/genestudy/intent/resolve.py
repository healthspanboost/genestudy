"""Step 2: match each slot to real database vocabulary, by code.

Traits are GWAS Catalog (EFO) terms, conditions are ClinVar condition names, exposures
are Reactome/ChEBI molecules or entries of the nutrient-sensor table, lab tests come
from data/lab_ranges.tsv. Each term shows how many of the person's variants it
touches. When nothing matches, the model may suggest related names; code keeps only
those that exist. Later steps only ever see real database terms."""
from __future__ import annotations

import re
import sqlite3
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Callable

from .. import labs, match, reactions, regulation
from ..agent.providers import Provider
from ..investigate.engine import parse_json

MAX_P = 5e-8
PER_QUERY = 4      # candidates kept per search word
MAX_TERMS = 8      # candidates shown per slot
_STOP = {"the", "and", "for", "with", "level", "levels", "high", "low", "my", "of", "in"}


@dataclass
class Term:
    kind: str           # trait | condition | molecule | sensor
    name: str           # exactly as the database has it
    source: str
    studies: int = 0    # catalog SNPs (traits) or records (conditions)
    variants: int = 0   # the person's variants with a finding for it
    picked: bool = False
    query: str = ""     # what found it; "suggested: x" when a model suggestion did

    def line(self) -> str:
        if self.kind == "trait":
            return (f"{self.name}  ({self.variants} of your variants; "
                    f"{self.studies} catalog SNPs)")
        if self.kind == "condition":
            return f"{self.name}  ({self.variants} variants you carry; {self.studies} records)"
        return f"{self.name}  ({self.source})"


def _words(q: str) -> list[str]:
    return [w for w in re.findall(r"[a-z0-9]+", q.lower()) if w not in _STOP] \
        or [q.lower().strip()]


def _has_words(text: str, words: list[str]) -> bool:
    """Every word present as a word: short ones whole ('apob' is not 'apobec', 'b' is
    not any b), longer ones at least at a word start ('cholesterol' in 'cholesterols')."""
    t = text.lower()
    return all(re.search(rf"\b{re.escape(w)}\b" if len(w) <= 4 else rf"\b{re.escape(w)}", t)
               for w in words)


def _connect(genome_db: Path, reference_db: Path) -> sqlite3.Connection:
    conn = sqlite3.connect(genome_db)
    conn.execute("ATTACH DATABASE ? AS ref", (str(reference_db),))
    return conn


def _tables(conn: sqlite3.Connection) -> set[str]:
    return {r[0] for r in conn.execute("SELECT name FROM ref.sqlite_master WHERE type='table'")}


# --- traits (GWAS Catalog) --------------------------------------------------------

def trait_terms(conn: sqlite3.Connection, query: str, limit: int = PER_QUERY) -> list[Term]:
    """GWAS traits containing every word of the query. Exact matches first, then the
    phrase, then the most-studied (canonical EFO terms collect the most SNPs)."""
    if "gwas_associations" not in _tables(conn):
        return []
    ws = _words(query)
    where = " AND ".join("mapped_trait LIKE ?" for _ in ws)
    rows = conn.execute(f"""
        SELECT mapped_trait, COUNT(DISTINCT rsid) FROM ref.gwas_associations
        WHERE {where} AND (p_value IS NULL OR p_value <= ?) GROUP BY mapped_trait""",
        (*(f"%{w}%" for w in ws), MAX_P)).fetchall()
    rows = [r for r in rows if _has_words(r[0], ws)]
    q = query.lower().strip()
    rows.sort(key=lambda r: (r[0].lower() != q, q not in r[0].lower(), -r[1], r[0]))
    return [Term("trait", name, "GWAS Catalog", n, query=query) for name, n in rows[:limit]]


def trait_hits(conn: sqlite3.Connection, traits: list[str]) -> list[dict]:
    """The person's significant variants for exact trait terms, with risk copies."""
    if not traits or "gwas_associations" not in _tables(conn):
        return []
    marks = ",".join("?" * len(traits))
    out = []
    for rsid, gt, risk, mapped, gene, p, or_beta, pmid, ci, freq in conn.execute(f"""
            SELECT a.rsid, g.genotype, a.risk_allele, a.mapped_trait, a.gene, a.p_value,
                   a.or_beta, a.pubmed_id, a.ci_text, a.risk_allele_freq
            FROM ref.gwas_associations a JOIN genotypes g ON g.rsid = a.rsid
            WHERE a.mapped_trait IN ({marks}) AND (a.p_value IS NULL OR a.p_value <= ?)
              AND g.genotype IS NOT NULL AND g.genotype NOT IN ('', '--')
            ORDER BY a.p_value""", (*traits, MAX_P)):
        copies, note = match.count_copies(gt, risk)
        out.append(dict(rsid=rsid, genotype=gt, risk_allele=risk, copies=copies, note=note,
                        trait=mapped, gene=gene, p=p, or_beta=or_beta, pmid=pmid, ci=ci,
                        freq=freq if freq and 0 < freq < 1 else None))
    return out


def _count_variants(conn: sqlite3.Connection, terms: list[Term]) -> None:
    by = defaultdict(set)
    for h in trait_hits(conn, [t.name for t in terms]):
        if h["copies"] != 0:  # carries a risk copy, or copies unknown
            by[h["trait"]].add(h["rsid"])
    for t in terms:
        t.variants = len(by[t.name])


# --- conditions (ClinVar) -----------------------------------------------------------

def condition_terms(conn: sqlite3.Connection, query: str, carried: dict[str, int],
                    limit: int = PER_QUERY) -> list[Term]:
    if "clinvar_variants" not in _tables(conn):
        return []
    ws = _words(query)
    where = " AND ".join("conditions LIKE ?" for _ in ws)
    counts: dict[str, int] = defaultdict(int)
    for (conds,) in conn.execute(f"SELECT conditions FROM ref.clinvar_variants WHERE {where}",
                                 tuple(f"%{w}%" for w in ws)):
        for c in (conds or "").split("|"):
            if c and _has_words(c, ws):
                counts[c] += 1
    q = query.lower().strip()
    names = sorted(counts, key=lambda c: (c.lower() != q, -carried.get(c, 0), -counts[c], c))
    return [Term("condition", c, "ClinVar", counts[c], carried.get(c, 0), query=query)
            for c in names[:limit]]


def carried_conditions(genome_db: Path, reference_db: Path) -> dict[str, int]:
    """Notable ClinVar variants the person carries, counted per condition name."""
    out: dict[str, int] = defaultdict(int)
    for v in match.find_clinvar(genome_db, reference_db):
        for c in (v.conditions or "").split("|"):
            if c:
                out[c] += 1
    return out


# --- exposures (molecules, nutrient sensors) ---------------------------------------

def exposure_terms(reference_db: Path, query: str) -> list[Term]:
    out = []
    with sqlite3.connect(reference_db) as c:
        has = {r[0] for r in c.execute("SELECT name FROM sqlite_master WHERE type='table'")}
        if {"entities", "molecule_names"} <= has:
            keys, _ = reactions.find_molecules(c, query)
            if keys:
                out.append(Term("molecule", query, "Reactome/ChEBI", len(keys), query=query))
    q = query.lower().strip()
    for s in regulation.nutrient_sensors():  # the whole query, not any word: "acid" is everywhere
        if not (q in s.signal.lower() or q in s.food_or_source.lower()
                or q.upper() in s.regulators):
            continue
        name = f"{'/'.join(s.regulators)} ({s.signal})"
        if all(t.name != name for t in out):
            out.append(Term("sensor", name, f"nutrient sensors, PMID {s.pmid}", query=query))
    return out[:PER_QUERY]


def exposure_genes(reference_db: Path, terms: list[Term]) -> tuple[list[str], list[str]]:
    """Enzyme genes in the metabolism of the picked molecules, and the regulators of
    the picked sensors."""
    enzymes_, sensors = [], []
    with sqlite3.connect(reference_db) as c:
        for t in terms:
            if t.kind == "molecule" and t.picked:
                enzymes_ += reactions.trace(c, t.name).genes
    for t in terms:
        if t.kind == "sensor" and t.picked:
            sensors += [g for g in t.name.split(" (")[0].split("/")]
    return list(dict.fromkeys(enzymes_)), list(dict.fromkeys(sensors))


def has_reactions(reference_db: Path) -> bool:
    with sqlite3.connect(reference_db) as c:
        return c.execute("SELECT 1 FROM sqlite_master WHERE name='entities'").fetchone() \
            is not None


# --- lab values ---------------------------------------------------------------------

@dataclass
class LabReading:
    test: labs.LabTest
    value: float | None
    unit: str
    direction: str        # as the person said: high / low / ""
    places: dict[str, str]
    sex: str | None
    unit_mismatch: bool = False

    @property
    def outside_clinical(self) -> bool:
        return self.places.get("clinical") in ("high", "low")

    def line(self) -> str:
        unit = self.unit or self.test.unit
        head = (f"{self.test.test} {self.value:g} {unit}".strip() if self.value is not None
                else f"{self.test.test} reported {self.direction or 'abnormal'}")
        if self.unit_mismatch:
            return (f"{head}: not compared, because the ranges are in {self.test.unit} "
                    f"(the range on the person's own lab report takes precedence)")
        if not self.places:
            return head
        ranges = labs.describe(self.test, None, self.sex).splitlines()[1:-1]
        where = "; ".join(f"{k} range: {v}" for k, v in self.places.items())
        return f"{head}: {where} ({'; '.join(ranges)})"


def _unit_key(u: str) -> str:
    return re.sub(r"[^a-z0-9/%]", "", u.lower().replace("µ", "u").replace("μ", "u"))


def lab_reading(genome_db: Path, reference_db: Path, test: str, value: str, unit: str,
                direction: str) -> tuple[LabReading | None, list[str]]:
    """The lab test and where the value falls; else (None, similar test names)."""
    with labs.connect(reference_db) as c:
        t = labs.find(c, test)
        if t is None:
            return None, labs.candidates(c, test)
    try:
        v = float(value.replace(",", "")) if value else None
    except ValueError:
        v = None
    sex = labs.genome_sex(genome_db)
    mismatch = bool(unit and t.unit and _unit_key(unit) != _unit_key(t.unit))
    places = labs.classify(t, v, sex) if v is not None and not mismatch else {}
    return LabReading(t, v, unit, direction.lower(), places, sex, mismatch), []


# --- suggestions --------------------------------------------------------------------

SUGGEST_SYSTEM = """\
A genetics database has no entry matching the person's words. Suggest up to 8 names
the database might use for the same or closely related concepts. For traits, use GWAS
Catalog (EFO) style, e.g. "sleep duration", "chronotype", "ferritin measurement",
"lactose intolerance". For foods and exposures, name the main molecules they contain,
e.g. ghee -> "butyric acid", "palmitic acid", "saturated fatty acid", "cholesterol".
Return names only; code checks each one against the database."""

SUGGEST_SCHEMA = {"type": "object", "properties": {
    "terms": {"type": "array", "items": {"type": "string"}}},
    "required": ["terms"], "additionalProperties": False}


def suggest(provider: Provider, kind: str, words: str) -> list[str]:
    provider.start(SUGGEST_SYSTEM, [], SUGGEST_SCHEMA)
    provider.add_user(f"Kind: {kind}\nThe person's words: {words}")
    step = provider.step()
    if step.stopped:
        return []
    try:
        return [t.strip() for t in parse_json(step.text).get("terms") or [] if t.strip()][:8]
    except ValueError:
        return []


Suggester = Callable[[str, str], list[str]]


def resolve_traits(genome_db: Path, reference_db: Path, queries: list[str],
                   suggester: Suggester | None = None) -> list[Term]:
    """Candidates for every query (the trait and the classifier's search terms); the best
    per query is picked. With no match at all, suggested names are tried."""
    conn = _connect(genome_db, reference_db)
    found: dict[str, Term] = {}
    for q in dict.fromkeys(q for q in queries if q):
        for i, t in enumerate(trait_terms(conn, q)):
            if t.name not in found:
                t.picked = i == 0
                found[t.name] = t
    if not found and suggester and queries:
        for s in suggester("trait", ", ".join(queries)):
            for i, t in enumerate(trait_terms(conn, s, limit=2)):
                if t.name not in found:
                    t.query, t.picked = f"suggested: {s}", False
                    found[t.name] = t
    terms = list(found.values())[:MAX_TERMS]
    _count_variants(conn, terms)
    return terms


def resolve_conditions(genome_db: Path, reference_db: Path, queries: list[str]) -> list[Term]:
    conn = _connect(genome_db, reference_db)
    if "clinvar_variants" not in _tables(conn):
        return []
    carried = carried_conditions(genome_db, reference_db)
    found: dict[str, Term] = {}
    for q in dict.fromkeys(q for q in queries if q):
        for i, t in enumerate(condition_terms(conn, q, carried, limit=2)):
            if t.name not in found:
                t.picked = i == 0
                found[t.name] = t
    return list(found.values())[:MAX_TERMS // 2]


def resolve_exposure(reference_db: Path, query: str,
                     suggester: Suggester | None = None) -> list[Term]:
    found = {t.name: t for t in exposure_terms(reference_db, query)}
    if not any(t.kind == "molecule" for t in found.values()) and suggester:
        for s in suggester("food or exposure", query):
            for t in exposure_terms(reference_db, s):
                if t.name not in found:
                    t.query = f"suggested: {s}"
                    found[t.name] = t
    terms = list(found.values())[:MAX_TERMS]
    for t in terms:  # molecules: the first few; sensors: all that matched
        t.picked = t.kind == "sensor" or sum(x.picked for x in terms if x.kind == "molecule") < 3
    return terms
