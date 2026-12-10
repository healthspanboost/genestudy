"""Reactome reactions: what goes in, what comes out, and which genes catalyse it.

Source: Reactome's human SBML export (https://reactome.org, CC0), one file per
pathway. Enzymes are given as UniProt IDs; HGNC (free to use) maps them to gene
symbols so they can be joined to the user's GWAS/ClinVar findings.

`trace` walks the reaction graph forward from a molecule (e.g. ALA -> ... -> DHA).
"""
from __future__ import annotations

import csv
import re
import sqlite3
import tarfile
import xml.etree.ElementTree as ET
from collections import defaultdict
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path

from .download import download, remote_release
from .gwas import connect as _connect_ref, current_release as _release

FILES = {
    "sbml": "https://reactome.org/download/current/homo_sapiens.3.1.sbml.tgz",
    "hgnc": "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt",
}

SCHEMA = """
CREATE TABLE IF NOT EXISTS reactions (
    reaction_id TEXT PRIMARY KEY,   -- e.g. R-HSA-2046089
    name        TEXT NOT NULL,
    summary     TEXT
);
CREATE TABLE IF NOT EXISTS reaction_pathways (
    reaction_id TEXT NOT NULL,
    pathway_id  TEXT NOT NULL,      -- every pathway (at any level) containing the reaction
    PRIMARY KEY (reaction_id, pathway_id)
);
CREATE INDEX IF NOT EXISTS idx_rp_pw ON reaction_pathways(pathway_id);
CREATE TABLE IF NOT EXISTS entities (
    entity_id   TEXT PRIMARY KEY,   -- Reactome physical entity, compartment-specific
    name        TEXT NOT NULL,      -- display name without the [compartment] suffix
    compartment TEXT,
    mol_key     TEXT NOT NULL       -- 'CHEBI:n' for small molecules, else 'name:<lowercase name>'
);
CREATE INDEX IF NOT EXISTS idx_entities_key ON entities(mol_key);
CREATE INDEX IF NOT EXISTS idx_entities_name ON entities(name);
CREATE TABLE IF NOT EXISTS participants (
    reaction_id TEXT NOT NULL,
    entity_id   TEXT NOT NULL,
    role        TEXT NOT NULL,      -- input, output, catalyst, activator, inhibitor
    PRIMARY KEY (reaction_id, entity_id, role)
);
CREATE INDEX IF NOT EXISTS idx_part_entity ON participants(entity_id, role);
CREATE TABLE IF NOT EXISTS entity_genes (
    entity_id   TEXT NOT NULL,      -- protein or complex/set containing the gene product
    symbol      TEXT NOT NULL,
    PRIMARY KEY (entity_id, symbol)
);
CREATE TABLE IF NOT EXISTS pathway_summaries (
    pathway_id  TEXT PRIMARY KEY,
    name        TEXT NOT NULL,
    summary     TEXT
);
"""

_SBML = "{http://www.sbml.org/sbml/level3/version1/core}"
_RDF = "{http://www.w3.org/1999/02/22-rdf-syntax-ns#}"
_BQ = "{http://biomodels.net/biology-qualifiers/}"
_NAME = re.compile(r"^(.*?)\s*\[([^\]]+)\]$")
_ROLES = {"SBO:0000013": "catalyst", "SBO:0000020": "inhibitor", "SBO:0000459": "activator"}


def connect(db_path: str | Path) -> sqlite3.Connection:
    conn = _connect_ref(db_path)
    conn.executescript(SCHEMA)
    return conn


def _text(el: ET.Element | None) -> str | None:
    if el is None:
        return None
    t = " ".join("".join(el.itertext()).split())
    return t or None


def _refs(el: ET.Element) -> dict[str, list[str]]:
    """Annotation resources by qualifier: {'is': [...], 'hasPart': [...]}."""
    out: dict[str, list[str]] = defaultdict(list)
    for q in ("is", "hasPart"):
        for node in el.iter(_BQ + q):
            out[q] += [li.get(_RDF + "resource", "") for li in node.iter(_RDF + "li")]
    return out


def _stable_id(resources: list[str], fallback: str) -> str:
    for r in resources:
        if "reactome:R-HSA-" in r:
            return r.rsplit(":", 1)[1]
    return "R-HSA-" + fallback.split("_", 1)[1]


def _parse_model(f, uniprot: dict[str, str]):
    """Yield rows from one pathway SBML file."""
    root = ET.parse(f).getroot()
    model = root.find(_SBML + "model")
    pathway_id = "R-HSA-" + model.get("id").split("_", 1)[1]
    yield "pathway", (pathway_id, model.get("name"), _text(model.find(_SBML + "notes")))
    ids: dict[str, str] = {}
    for sp in model.iter(_SBML + "species"):
        refs = _refs(sp)
        eid = _stable_id(refs["is"], sp.get("id"))
        ids[sp.get("id")] = eid
        m = _NAME.match(sp.get("name", ""))
        name, comp = (m.group(1), m.group(2)) if m else (sp.get("name", ""), None)
        chebi = next((r.rsplit("=", 1)[1] for r in refs["is"] if "chebiId=" in r), None)
        yield "entity", (eid, name, comp, chebi or f"name:{name.lower()}")
        for r in refs["is"] + refs["hasPart"]:
            if "uniprot:" in r:
                sym = uniprot.get(r.rsplit(":", 1)[1].split("-")[0])
                if sym:
                    yield "gene", (eid, sym)
    for rx in model.iter(_SBML + "reaction"):
        rid = _stable_id(_refs(rx)["is"], rx.get("id"))
        yield "reaction", (rid, rx.get("name"), _text(rx.find(_SBML + "notes")))
        yield "rp", (rid, pathway_id)
        for tag, role in (("listOfReactants", "input"), ("listOfProducts", "output")):
            for ref in rx.iterfind(f"{_SBML}{tag}/{_SBML}speciesReference"):
                yield "part", (rid, ids[ref.get("species")], role)
        for ref in rx.iterfind(f"{_SBML}listOfModifiers/{_SBML}modifierSpeciesReference"):
            role = _ROLES.get(ref.get("sboTerm"))
            if role:
                yield "part", (rid, ids[ref.get("species")], role)


def load_uniprot(hgnc_path: Path) -> dict[str, str]:
    """UniProt accession -> HGNC gene symbol."""
    out = {}
    with open(hgnc_path, encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            for acc in (row.get("uniprot_ids") or "").replace('"', "").split("|"):
                if acc:
                    out[acc] = row["symbol"]
    return out


def load(conn: sqlite3.Connection, files: dict[str, Path], release: str | None = None) -> dict[str, int]:
    uniprot = load_uniprot(files["hgnc"])
    rows: dict[str, set] = defaultdict(set)
    with tarfile.open(files["sbml"]) as tar:
        for member in tar:
            if member.isfile() and member.name.endswith(".sbml"):
                for kind, row in _parse_model(tar.extractfile(member), uniprot):
                    rows[kind].add(row)
    # The same reaction/entity appears in every ancestor pathway's file: keep one row each.
    entities = {r[0]: r for r in rows["entity"]}
    reactions = {r[0]: r for r in rows["reaction"]}
    tables = ("reactions", "reaction_pathways", "entities", "participants", "entity_genes",
              "pathway_summaries")
    with conn:
        for t in tables:
            conn.execute(f"DELETE FROM {t}")
        conn.executemany("INSERT INTO reactions VALUES (?,?,?)", reactions.values())
        conn.executemany("INSERT INTO reaction_pathways VALUES (?,?)", rows["rp"])
        conn.executemany("INSERT INTO entities VALUES (?,?,?,?)", entities.values())
        conn.executemany("INSERT INTO participants VALUES (?,?,?)", rows["part"])
        conn.executemany("INSERT INTO entity_genes VALUES (?,?)", rows["gene"])
        conn.executemany("INSERT OR REPLACE INTO pathway_summaries VALUES (?,?,?)", rows["pathway"])
        counts = {t: conn.execute(f"SELECT COUNT(*) FROM {t}").fetchone()[0] for t in tables}
        conn.execute("INSERT OR REPLACE INTO sources VALUES ('reactome-reactions', ?, ?, ?)",
                     (release or "local", datetime.now(timezone.utc).isoformat(timespec="seconds"),
                      counts["reactions"]))
    return counts


def current_release(conn: sqlite3.Connection) -> str | None:
    return _release(conn, "reactome-reactions")


def local_files(directory: Path) -> dict[str, Path]:
    return {k: Path(directory) / url.rsplit("/", 1)[-1] for k, url in FILES.items()}


def fetch(conn: sqlite3.Connection, cache_dir: Path, force: bool = False) -> tuple[bool, dict]:
    release = remote_release(FILES["sbml"])
    if not force and release == current_release(conn):
        return False, {}
    files = {k: download(url, cache_dir / url.rsplit("/", 1)[-1]) for k, url in FILES.items()}
    return True, load(conn, files, release)


# --- walking the reaction graph -------------------------------------------

# Molecules taking part in more reactions than this are treated as currency
# (ATP, H2O, CoA, NADPH, O2, ...): shown as cofactors, never followed.
HUB_DEGREE = 60


@dataclass
class Step:
    depth: int
    reaction_id: str
    name: str
    inputs: list[str]
    outputs: list[str]
    cofactors: list[str]
    enzymes: list[str]
    inhibitors: list[str] = field(default_factory=list)
    activators: list[str] = field(default_factory=list)
    pathway: str = ""


@dataclass
class Trace:
    start: list[str]                       # matched molecule names
    steps: list[Step]                      # reactions inside the starting pathway(s), in order
    core_pathways: list[str] = field(default_factory=list)
    # Where products leave the core pathways: molecule -> {pathway name: reaction count}
    exits: dict[str, dict[str, int]] = field(default_factory=dict)
    truncated: bool = False
    candidates: list[str] = field(default_factory=list)  # other names matching the query


def find_molecules(conn: sqlite3.Connection, query: str) -> tuple[set[str], list[str]]:
    """Molecule keys for a name; falls back to inputs of reactions named after it."""
    q = query.strip()
    keys = {r[0] for r in conn.execute(
        "SELECT DISTINCT mol_key FROM entities WHERE name = ? COLLATE NOCASE", (q,))}
    if not keys:  # e.g. 'alpha-linolenic acid' -> 'Activation of alpha-linolenic acid to ...' -> ALA
        hubs = _hubs(conn)
        counts: dict[str, int] = defaultdict(int)
        for (k,) in conn.execute("""
                SELECT e.mol_key FROM reactions r
                JOIN participants p ON p.reaction_id = r.reaction_id AND p.role IN ('input', 'output')
                JOIN entities e ON e.entity_id = p.entity_id
                WHERE r.name LIKE ? AND e.mol_key LIKE 'CHEBI:%' AND e.name NOT LIKE '%-CoA'""",
                (f"%{q}%",)):
            if k not in hubs:
                counts[k] += 1
        if counts:  # most often named; ties go to the most specific (fewest reactions)
            degree = lambda k: conn.execute("""
                SELECT COUNT(DISTINCT reaction_id) FROM participants JOIN entities USING (entity_id)
                WHERE mol_key = ?""", (k,)).fetchone()[0]
            keys = {min(counts, key=lambda k: (-counts[k], degree(k)))}
    others = [r[0] for r in conn.execute(
        "SELECT DISTINCT name FROM entities WHERE name LIKE ? AND mol_key NOT IN "
        f"({','.join('?' * len(keys)) or 'NULL'}) ORDER BY length(name) LIMIT 10",
        (f"%{q}%", *keys))]
    return keys, others


def _hubs(conn: sqlite3.Connection) -> set[str]:
    return {k for (k,) in conn.execute("""
        SELECT e.mol_key FROM participants p JOIN entities e USING (entity_id)
        WHERE p.role IN ('input','output') GROUP BY e.mol_key
        HAVING COUNT(DISTINCT p.reaction_id) > ?""", (HUB_DEGREE,))}


def trace(conn: sqlite3.Connection, query: str, max_steps: int = 40, max_depth: int = 20) -> Trace:
    """Walk forward from a molecule. Reactions in the pathway(s) that consume the starting
    molecule are followed step by step; where a product is used by another pathway, that
    is recorded as an exit and not followed (call trace again on that product)."""
    start, others = find_molecules(conn, query)
    if not start:
        return Trace([], [], candidates=others)
    hubs = _hubs(conn) - start
    hub = lambda k: k in hubs
    size = dict(conn.execute("SELECT pathway_id, COUNT(*) FROM reaction_pathways GROUP BY pathway_id"))
    pw_names = dict(conn.execute("SELECT pathway_id, name FROM pathway_summaries"))

    def pathway_of(rid: str) -> str:  # most specific = the pathway with the fewest reactions
        return min((p for (p,) in conn.execute(
            "SELECT pathway_id FROM reaction_pathways WHERE reaction_id=?", (rid,))),
            key=lambda p: size.get(p, 1 << 30), default="")

    def consumers(keys: set[str]) -> list[tuple[str, str]]:
        """(reaction_id, consumed mol_key) for reactions taking any of these molecules as input."""
        return conn.execute(f"""
            SELECT DISTINCT p.reaction_id, e.mol_key FROM participants p JOIN entities e USING (entity_id)
            WHERE p.role = 'input' AND e.mol_key IN ({','.join('?' * len(keys))})
            ORDER BY p.reaction_id""", tuple(keys)).fetchall()

    first = consumers(start)
    core = {pathway_of(rid) for rid, _ in first}
    key_name = lambda k: conn.execute("SELECT name FROM entities WHERE mol_key=?", (k,)).fetchone()[0]

    steps: list[Step] = []
    exits: dict[str, dict[str, int]] = defaultdict(lambda: defaultdict(int))
    seen_keys, seen_rx = set(start), set()
    frontier, depth, truncated = set(start), 1, False
    while frontier and depth <= max_depth:
        nxt: set[str] = set()
        for rid, via in consumers(frontier):
            if rid in seen_rx:
                continue
            pw = pathway_of(rid)
            if pw not in core:
                exits[key_name(via)][pw_names.get(pw, pw)] += 1
                continue
            if len(steps) >= max_steps:
                truncated = True
                break
            seen_rx.add(rid)
            parts = conn.execute("""
                SELECT p.role, e.name, e.mol_key, e.entity_id FROM participants p
                JOIN entities e USING (entity_id) WHERE p.reaction_id = ?""", (rid,)).fetchall()

            def genes(role: str) -> list[str]:
                return sorted({g for r, _, _, eid in parts if r == role for (g,) in conn.execute(
                    "SELECT symbol FROM entity_genes WHERE entity_id=?", (eid,))})

            main = lambda role: [n for r, n, k, _ in parts if r == role and not hub(k)]
            name = conn.execute("SELECT name FROM reactions WHERE reaction_id=?", (rid,)).fetchone()[0]
            steps.append(Step(
                depth, rid, name, main("input"), main("output"),
                sorted({n for r, n, k, _ in parts if r in ("input", "output") and hub(k)}),
                genes("catalyst"), genes("inhibitor"), genes("activator"), pw_names.get(pw, "")))
            nxt |= {k for r, _, k, _ in parts if r == "output" and not hub(k)}
        if truncated:
            break
        frontier = nxt - seen_keys
        seen_keys |= nxt
        depth += 1
    start_names = sorted({r[0] for r in conn.execute(
        f"SELECT name FROM entities WHERE mol_key IN ({','.join('?' * len(start))})", tuple(start))})
    return Trace(start_names, steps, sorted(pw_names.get(p, p) for p in core),
                 {m: dict(v) for m, v in exits.items()},
                 truncated or bool(frontier and depth > max_depth), others)


def format_trace(t: Trace, max_exits: int = 4) -> str:
    """Compact text for the CLI and the agent."""
    if not t.start:
        hint = f" Similar names: {', '.join(t.candidates)}." if t.candidates else ""
        return f"No molecule by that name in Reactome.{hint} Try an abbreviation (e.g. ALA, EPA)."
    out = [f"Start: {', '.join(t.start)}. Pathway(s): {'; '.join(t.core_pathways)}.",
           "step\tinputs -> outputs\tenzyme genes\tcofactors\treaction"]
    for s in t.steps:
        enz = ", ".join(s.enzymes) or "(none listed)"
        if s.inhibitors:
            enz += f"; inhibited by {', '.join(s.inhibitors)}"
        if s.activators:
            enz += f"; activated by {', '.join(s.activators)}"
        out.append(f"{s.depth}\t{' + '.join(s.inputs) or '-'} -> {' + '.join(s.outputs) or '-'}"
                   f"\t{enz}\t{', '.join(s.cofactors)}\t{s.name} [{s.reaction_id}]")
    if t.truncated:
        out.append("... stopped early: more steps not shown.")
    if t.exits:
        out.append("Products used by other pathways (not followed; trace them to continue):")
        for mol, pws in t.exits.items():
            top = sorted(pws.items(), key=lambda kv: (-kv[1], kv[0]))
            more = f" +{len(top) - max_exits} more" if len(top) > max_exits else ""
            out.append(f"  {mol} -> " + "; ".join(p for p, _ in top[:max_exits]) + more)
    return "\n".join(out)
