"""Gene regulation: which transcription factors switch a gene on or off.

- CollecTRI (via OmniPath): ~64k curated transcription factor -> target gene links,
  each with a direction (activates/represses) and supporting PMIDs. Downloaded into
  reference.db like the other public sources.
- Nutrient-sensing regulators: a small curated table shipped with genestudy
  (data/nutrient_regulators.tsv) naming the nutrient that switches each regulator.
- Upper intake limits: a curated table of official safe upper limits
  (data/upper_limits.tsv).
"""
from __future__ import annotations

import csv
import re
import sqlite3
from dataclasses import dataclass
from datetime import datetime, timezone
from functools import cache
from importlib import resources
from pathlib import Path

from .download import obtain
from .gwas import connect as _connect_ref, current_release as _release

URL = ("https://omnipathdb.org/interactions?datasets=collectri&genesymbols=yes"
       "&organisms=9606&fields=references,curation_effort&license=commercial")
FILENAME = "collectri_human.tsv"

SCHEMA = """
CREATE TABLE IF NOT EXISTS tf_targets (
    tf       TEXT NOT NULL,   -- regulator gene symbol (each member of a complex gets a row)
    target   TEXT NOT NULL,   -- regulated gene symbol
    complex  TEXT,            -- e.g. 'FOS_JUN' when the regulator acts as a complex
    effect   TEXT NOT NULL,   -- activates, represses, both, unknown
    effort   INTEGER,         -- curation effort: number of supporting source records
    pmids    TEXT,            -- comma-separated, most cited first
    PRIMARY KEY (tf, target, complex)
);
CREATE INDEX IF NOT EXISTS idx_tf_targets_target ON tf_targets(target);
"""


def connect(db_path: str | Path) -> sqlite3.Connection:
    conn = _connect_ref(db_path)
    conn.executescript(SCHEMA)
    return conn


def _effect(stim: str, inhib: str) -> str:
    s, i = stim == "True", inhib == "True"
    return {(True, False): "activates", (False, True): "represses",
            (True, True): "both"}.get((s, i), "unknown")


def parse(path: Path):
    """Yield (tf, target, complex, effect, effort, pmids) rows."""
    with open(path, encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            target = r["target_genesymbol"]
            src = r["source_genesymbol"]
            is_complex = r["source"].startswith("COMPLEX:")
            members = src.split("_") if is_complex else [src]
            counts: dict[str, int] = {}
            for ref in (r.get("references") or "").split(";"):
                pmid = ref.rpartition(":")[2]
                if pmid.isdigit():
                    counts[pmid] = counts.get(pmid, 0) + 1
            pmids = ",".join(sorted(counts, key=lambda p: (-counts[p], p)))
            effect = _effect(r["consensus_stimulation"], r["consensus_inhibition"])
            effort = int(r["curation_effort"]) if r.get("curation_effort", "").isdigit() else None
            for tf in members:
                yield tf, target, src if is_complex else "", effect, effort, pmids


def load(conn: sqlite3.Connection, path: Path, release: str | None = None) -> int:
    with conn:
        conn.execute("DELETE FROM tf_targets")
        conn.executemany("INSERT OR REPLACE INTO tf_targets VALUES (?,?,?,?,?,?)", parse(path))
        n = conn.execute("SELECT COUNT(*) FROM tf_targets").fetchone()[0]
        conn.execute("INSERT OR REPLACE INTO sources VALUES ('collectri', ?, ?, ?)",
                     (release or "local",
                      datetime.now(timezone.utc).isoformat(timespec="seconds"), n))
    return n


def current_release(conn: sqlite3.Connection) -> str | None:
    return _release(conn, "collectri")


def fetch(conn: sqlite3.Connection, cache_dir: Path, force: bool = False,
          local_dir: Path | None = None) -> tuple[bool, int]:
    """OmniPath publishes no release number; refresh at most once a month."""
    month = datetime.now(timezone.utc).strftime("%Y-%m")
    local = local_dir and (Path(local_dir) / FILENAME).exists()
    if not force and not local and current_release(conn) == month:
        return False, 0
    if not local:  # a stale cached download would defeat the monthly refresh
        (Path(cache_dir) / FILENAME).unlink(missing_ok=True)
    return True, load(conn, obtain(URL, cache_dir, local_dir, FILENAME),
                      "local file" if local else month)


# --- queries -----------------------------------------------------------------------

@dataclass
class Link:
    tf: str
    target: str
    complex: str
    effect: str
    effort: int | None
    pmids: list[str]

    def label(self) -> str:
        return f"{self.tf} (as {self.complex})" if self.complex else self.tf


def _links(conn, column: str, symbol: str) -> list[Link]:
    rows = conn.execute(f"""
        SELECT tf, target, complex, effect, effort, pmids FROM tf_targets
        WHERE {column} = ? COLLATE NOCASE
        ORDER BY effort DESC, tf, target""", (symbol.strip(),))
    return [Link(t, g, c, e, f, p.split(",") if p else []) for t, g, c, e, f, p in rows]


def regulators_of(conn, gene: str) -> list[Link]:
    return _links(conn, "target", gene)


def targets_of(conn, tf: str) -> list[Link]:
    return _links(conn, "tf", tf)


# --- curated tables ------------------------------------------------------------------

def _read_tsv(name: str) -> list[dict[str, str]]:
    text = resources.files("genestudy.data").joinpath(name).read_text(encoding="utf-8")
    lines = [ln for ln in text.splitlines() if ln and not ln.startswith("#")]
    return [{k: (v or "").strip() for k, v in r.items()}
            for r in csv.DictReader(lines, delimiter="\t")]


@dataclass(frozen=True)
class NutrientSensor:
    regulators: tuple[str, ...]
    signal: str
    effect: str
    food_or_source: str
    pmid: str
    title: str

    def line(self) -> str:
        return (f"{'/'.join(self.regulators)} is {self.effect} {self.signal} "
                f"[{self.food_or_source}] (PMID {self.pmid})")


@cache
def nutrient_sensors() -> tuple[NutrientSensor, ...]:
    return tuple(NutrientSensor(tuple(s.strip() for s in r["regulator"].split(",")),
                                r["signal"], r["effect"], r["food_or_source"], r["pmid"],
                                r["title"]) for r in _read_tsv("nutrient_regulators.tsv"))


def sensor_for(regulator: str) -> NutrientSensor | None:
    reg = regulator.upper()
    return next((s for s in nutrient_sensors() if reg in s.regulators), None)


def find_sensors(query: str) -> list[NutrientSensor]:
    """Sensors whose regulator, signal or food matches any word of the query."""
    words = [w for w in re.findall(r"[\w-]+", query.lower()) if len(w) > 2 or w.isdigit()]
    return [s for s in nutrient_sensors()
            if any(w in " ".join((*s.regulators, s.signal, s.food_or_source)).lower()
                   for w in words)]


@dataclass(frozen=True)
class UpperLimit:
    nutrient: str
    aliases: tuple[str, ...]
    ul: str
    unit: str
    applies_to: str
    note: str

    def text(self) -> str:
        if not self.ul:
            head = f"{self.nutrient}: no official upper limit."
        else:
            head = f"{self.nutrient}: upper limit {self.ul} {self.unit} per day ({self.applies_to})."
        return " ".join(filter(None, [head, self.note]))


SOURCE_NOTE = ("Source: Institute of Medicine / National Academies Dietary Reference Intakes, "
               "adults 19+, as summarised by the NIH Office of Dietary Supplements. "
               "Lower limits can apply in pregnancy, to children and with some medicines.")


@cache
def upper_limits() -> tuple[UpperLimit, ...]:
    return tuple(UpperLimit(r["nutrient"], tuple(a.strip() for a in r["aliases"].split(",")
                                                 if a.strip()),
                            r["ul"], r["unit"], r["applies_to"], r["note"])
                 for r in _read_tsv("upper_limits.tsv"))


def _norm(s: str) -> str:
    return re.sub(r"[^a-z0-9]", "", s.lower())


def find_upper_limit(nutrient: str) -> UpperLimit | None:
    q = _norm(nutrient)
    if not q:
        return None
    for u in upper_limits():  # exact name or alias first, then partial
        if q in (_norm(u.nutrient), *map(_norm, u.aliases)):
            return u
    for u in upper_limits():
        if any(q in _norm(n) or _norm(n) in q for n in (u.nutrient, *u.aliases) if len(_norm(n)) > 3):
            return u
    return None
