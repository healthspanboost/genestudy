"""Laboratory reference ranges: clinical (conventional lab range) and functional (narrower,
holistic 'optimal' range), by sex. Source: data/lab_ranges.tsv, compiled by the genestudy
maintainers. It is loaded into reference.db automatically and reloaded when the file changes.

Functional ranges are not medical standards: a value outside one is a hint worth exploring,
never strong evidence. The range printed on the person's own lab report takes precedence.
"""
from __future__ import annotations

import csv
import hashlib
import re
import sqlite3
from dataclasses import dataclass
from datetime import datetime, timezone
from importlib import resources
from pathlib import Path

FILE = "lab_ranges.tsv"
SOURCE = "lab_ranges"
SEXES = ("male", "female")
KINDS = ("clinical", "functional")

SCHEMA = """
CREATE TABLE IF NOT EXISTS lab_tests (
    test      TEXT PRIMARY KEY,
    aliases   TEXT,            -- '; '-separated
    panel     TEXT,
    unit      TEXT,
    expected  TEXT,            -- text result, e.g. 'Negative'
    notes     TEXT
);
CREATE TABLE IF NOT EXISTS lab_ranges (
    test  TEXT NOT NULL,
    sex   TEXT NOT NULL,       -- male | female
    kind  TEXT NOT NULL,       -- clinical | functional
    low   REAL,                -- NULL = no lower limit
    high  REAL,                -- NULL = no upper limit
    PRIMARY KEY (test, sex, kind)
);
CREATE TABLE IF NOT EXISTS lab_names (
    name  TEXT PRIMARY KEY,    -- normalised test name or alias
    test  TEXT NOT NULL
);
CREATE TABLE IF NOT EXISTS sources (
    name TEXT PRIMARY KEY, release TEXT, fetched_at TEXT, row_count INTEGER
);
"""


def norm(s: str) -> str:
    return re.sub(r"[^a-z0-9]+", "", s.lower().replace("α", "alpha").replace("µ", "u"))


def _text() -> str:
    return resources.files("genestudy.data").joinpath(FILE).read_text(encoding="utf-8")


def _num(v: str) -> float | None:
    try:
        return float(v) if v.strip() else None
    except ValueError:
        return None


def load(conn: sqlite3.Connection, text: str | None = None) -> int:
    text = text if text is not None else _text()
    rows = list(csv.DictReader([l for l in text.splitlines() if l and not l.startswith("#")],
                               delimiter="\t"))
    with conn:
        conn.executescript(SCHEMA)
        for t in ("lab_tests", "lab_ranges", "lab_names"):
            conn.execute(f"DELETE FROM {t}")
        for r in rows:
            test = r["test"].strip()
            conn.execute("INSERT INTO lab_tests VALUES (?,?,?,?,?,?)",
                         (test, r["aliases"], r["panel"], r["unit"], r["expected"], r["notes"]))
            for sex in SEXES:
                for kind in KINDS:
                    lo, hi = _num(r[f"{sex}_{kind}_low"]), _num(r[f"{sex}_{kind}_high"])
                    if lo is not None or hi is not None:
                        conn.execute("INSERT INTO lab_ranges VALUES (?,?,?,?,?)",
                                     (test, sex, kind, lo, hi))
            for name in [test, *(a for a in r["aliases"].split(";") if a.strip())]:
                conn.execute("INSERT OR IGNORE INTO lab_names VALUES (?,?)", (norm(name), test))
        conn.execute("INSERT OR REPLACE INTO sources VALUES (?,?,?,?)",
                     (SOURCE, hashlib.sha256(text.encode()).hexdigest()[:12],
                      datetime.now(timezone.utc).isoformat(timespec="seconds"), len(rows)))
    return len(rows)


def ensure(conn: sqlite3.Connection) -> None:
    """Load the table if it is missing or the shipped file has changed."""
    text = _text()
    digest = hashlib.sha256(text.encode()).hexdigest()[:12]
    conn.executescript(SCHEMA)
    row = conn.execute("SELECT release FROM sources WHERE name=?", (SOURCE,)).fetchone()
    if not row or row[0] != digest:
        load(conn, text)


def connect(db_path: str | Path) -> sqlite3.Connection:
    conn = sqlite3.connect(db_path)
    ensure(conn)
    return conn


# --- lookups -------------------------------------------------------------------

@dataclass
class Range:
    low: float | None
    high: float | None

    def text(self) -> str:
        f = lambda v: f"{v:g}"  # noqa: E731
        if self.low is not None and self.high is not None:
            return f"{f(self.low)}-{f(self.high)}"
        return f"below {f(self.high)}" if self.high is not None else f"{f(self.low)} or more"

    def place(self, v: float) -> str:
        if self.low is not None and v < self.low:
            return "low"
        if self.high is not None and v > self.high:
            return "high"
        return "within"


@dataclass
class LabTest:
    test: str
    aliases: list[str]
    panel: str
    unit: str
    expected: str
    notes: str
    ranges: dict[tuple[str, str], Range]  # (sex, kind) -> Range


def find(conn: sqlite3.Connection, name: str) -> LabTest | None:
    """Exact name or alias, ignoring case and punctuation; else a unique partial match."""
    n = norm(name)
    if not n:
        return None
    row = conn.execute("SELECT test FROM lab_names WHERE name=?", (n,)).fetchone()
    if not row:
        hits = {t for (t,) in conn.execute("SELECT test FROM lab_names WHERE name LIKE ?",
                                           (f"%{n}%",))}
        if len(hits) != 1:
            return None
        row = (hits.pop(),)
    t = conn.execute("SELECT test, aliases, panel, unit, expected, notes FROM lab_tests "
                     "WHERE test=?", row).fetchone()
    ranges = {(s, k): Range(lo, hi) for s, k, lo, hi in conn.execute(
        "SELECT sex, kind, low, high FROM lab_ranges WHERE test=?", row)}
    return LabTest(t[0], [a.strip() for a in (t[1] or "").split(";") if a.strip()],
                   t[2] or "", t[3] or "", t[4] or "", t[5] or "", ranges)


def candidates(conn: sqlite3.Connection, name: str, limit: int = 5) -> list[str]:
    """Tests whose name or alias shares a word with `name`, for suggestions."""
    words = [w for w in re.findall(r"[a-z0-9]{3,}", name.lower())]
    found: list[str] = []
    for w in words:
        for (t,) in conn.execute("SELECT DISTINCT test FROM lab_names WHERE name LIKE ?",
                                 (f"%{w}%",)):
            if t not in found:
                found.append(t)
    return found[:limit]


def classify(t: LabTest, value: float, sex: str | None) -> dict[str, str]:
    """{'clinical': 'low'|'within'|'high', 'functional': ...} for one value."""
    out = {}
    for kind in KINDS:
        sexes = [sex] if sex in SEXES else list(SEXES)
        places = {t.ranges[(s, kind)].place(value) for s in sexes if (s, kind) in t.ranges}
        if places:
            out[kind] = places.pop() if len(places) == 1 else "depends on sex"
    return out


def describe(t: LabTest, value: float | None = None, sex: str | None = None) -> str:
    sexes = [sex] if sex in SEXES else list(SEXES)
    unit = f" {t.unit}" if t.unit and t.unit not in ("ratio",) else ""
    lines = [f"{t.test}" + (f" ({', '.join(t.aliases)})" if t.aliases else "")
             + (f", unit {t.unit}" if t.unit else "")]
    if t.expected:
        lines.append(f"Expected result: {t.expected}")
    for s in sexes:
        parts = [f"{k} {t.ranges[(s, k)].text()}{unit}" for k in KINDS if (s, k) in t.ranges]
        if parts:
            lines.append(f"{s}: " + "; ".join(parts))
    if value is not None:
        c = classify(t, value, sex)
        if c:
            lines.append(f"Value {value:g}{unit}: " + "; ".join(f"{k} range: {v}" for k, v in c.items())
                         + ("" if sex in SEXES else " (sex unknown: both sexes checked)"))
    lines.append("Clinical = conventional lab range. Functional = narrower holistic range, not a "
                 "medical standard: outside it is a hint, not strong evidence. The range on the "
                 "person's own lab report takes precedence.")
    return "\n".join(lines)


def genome_sex(genome_db: str | Path) -> str | None:
    """'male' if the chip has Y-chromosome calls, 'female' if it has X calls but none on Y."""
    with sqlite3.connect(genome_db) as c:
        y = c.execute("SELECT COUNT(*) FROM genotypes WHERE chromosome='Y' "
                      "AND genotype IS NOT NULL AND genotype != ''").fetchone()[0]
        x = c.execute("SELECT COUNT(*) FROM genotypes WHERE chromosome='X'").fetchone()[0]
    if y > 50:
        return "male"
    return "female" if x else None
