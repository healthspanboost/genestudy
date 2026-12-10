"""Reactome reactions: what goes in, what comes out, and which genes catalyse it.

Source: Reactome's human SBML export (https://reactome.org, CC0), one file per
pathway. Enzymes are given as UniProt IDs; HGNC (free to use) maps them to gene
symbols so they can be joined to the user's GWAS/ClinVar findings.

`trace` walks the reaction graph forward from a molecule (e.g. ALA -> ... -> DHA).
"""
from __future__ import annotations

import csv
import gzip
import re
import sqlite3
import tarfile
import xml.etree.ElementTree as ET
from collections import defaultdict
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path

from . import cofactors
from .download import obtain, release_or_local, remote_release
from .gwas import connect as _connect_ref, current_release as _release

FILES = {
    "sbml": "https://reactome.org/download/current/homo_sapiens.3.1.sbml.tgz",
    "hgnc": "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt",
    # ChEBI (CC BY 4.0): names and synonyms, so 'eicosapentaenoic acid' finds Reactome's 'EPA'.
    "chebi_compounds": "https://ftp.ebi.ac.uk/pub/databases/chebi/flat_files/compounds.tsv.gz",
    "chebi_names": "https://ftp.ebi.ac.uk/pub/databases/chebi/flat_files/names.tsv.gz",
    "chebi_relations": "https://ftp.ebi.ac.uk/pub/databases/chebi/flat_files/relation.tsv.gz",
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
CREATE TABLE IF NOT EXISTS molecule_names (
    name        TEXT NOT NULL COLLATE NOCASE,  -- ChEBI name or synonym
    mol_key     TEXT NOT NULL,                 -- a Reactome molecule (CHEBI:n)
    via         TEXT NOT NULL,                 -- same: the molecule itself (any charge form)
                                               -- derivative: it is derived from the named one
                                               --   (e.g. SDA-CoA for 'stearidonic acid')
                                               -- member: it belongs to the named class
                                               --   (e.g. EPA for 'omega-3 fatty acid')
    PRIMARY KEY (name, mol_key, via)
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


def _gz_rows(path: Path):
    with gzip.open(path, "rt", encoding="utf-8", errors="replace", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


# ChEBI relation types (init_id <relation> final_id).
_SAME_MOLECULE = {"6", "7", "11"}  # is_conjugate_acid_of, is_conjugate_base_of, is_tautomer_of
_IS_A, _FUNCTIONAL_PARENT = "5", "1"
CLASS_DEPTH = 3  # how many is_a levels up a molecule counts as a class member


def load_chebi_names(files: dict[str, Path], wanted: set[str]) -> set[tuple[str, str, str]]:
    """(name, 'CHEBI:n', via) rows linking ChEBI names to Reactome's molecules (`wanted`).

    Reactome uses the ionised form ('alpha-linolenate') under an abbreviation ('ALA');
    people say 'alpha-linolenic acid', 'omega-3 fatty acid' or 'stearidonic acid'.
    """
    names: dict[str, set[str]] = defaultdict(set)
    parent: dict[str, str] = {}
    for r in _gz_rows(files["chebi_compounds"]):
        if r.get("parent_id"):
            parent[r["id"]] = r["parent_id"]
        names[r["parent_id"] or r["id"]].add(r["ascii_name"] or r["name"])
    for r in _gz_rows(files["chebi_names"]):
        if r.get("language_code", "en") == "en":
            names[parent.get(r["compound_id"], r["compound_id"])].add(r["ascii_name"] or r["name"])
    same: dict[str, set[str]] = defaultdict(set)
    is_a: dict[str, set[str]] = defaultdict(set)
    derived_from: dict[str, set[str]] = defaultdict(set)
    for r in _gz_rows(files["chebi_relations"]):
        a, b = (parent.get(x, x) for x in (r["init_id"], r["final_id"]))
        t = r["relation_type_id"]
        if t in _SAME_MOLECULE:
            same[a].add(b)
            same[b].add(a)
        elif t == _IS_A:
            is_a[a].add(b)
        elif t == _FUNCTIONAL_PARENT:
            derived_from[a].add(b)

    def group(ids: set[str]) -> set[str]:
        out, todo = set(ids), list(ids)
        while todo:
            for nb in same[todo.pop()] - out:
                out.add(nb)
                todo.append(nb)
        return out

    rows = set()
    for key in wanted:
        me = group({key.split(":", 1)[1]})
        classes, level = set(), me
        for _ in range(CLASS_DEPTH):
            level = group({p for c in level for p in is_a[c]}) - classes - me
            classes |= level
        linked = (("same", me), ("member", classes),
                  ("derivative", group({p for c in me for p in derived_from[c]}) - me))
        for via, ids in linked:
            rows |= {(" ".join(n.split()), key, via) for c in ids for n in names[c] if n}
    return rows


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
    chebi = {e[3] for e in entities.values() if e[3].startswith("CHEBI:")}
    mol_names = load_chebi_names(files, chebi) if files.get("chebi_compounds") else set()
    tables = ("reactions", "reaction_pathways", "entities", "participants", "entity_genes",
              "pathway_summaries", "molecule_names")
    with conn:
        for t in tables:
            conn.execute(f"DELETE FROM {t}")
        conn.executemany("INSERT INTO reactions VALUES (?,?,?)", reactions.values())
        conn.executemany("INSERT INTO reaction_pathways VALUES (?,?)", rows["rp"])
        conn.executemany("INSERT INTO entities VALUES (?,?,?,?)", entities.values())
        conn.executemany("INSERT INTO participants VALUES (?,?,?)", rows["part"])
        conn.executemany("INSERT INTO entity_genes VALUES (?,?)", rows["gene"])
        conn.executemany("INSERT OR IGNORE INTO molecule_names VALUES (?,?,?)", mol_names)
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


def fetch(conn: sqlite3.Connection, cache_dir: Path, force: bool = False,
          local_dir: Path | None = None) -> tuple[bool, dict]:
    """Download what's needed; files already in `local_dir` are used instead."""
    release = release_or_local(lambda: remote_release(FILES["sbml"]), local_dir)
    if not force and not local_dir and release == current_release(conn):
        return False, {}
    files = {k: obtain(url, cache_dir, local_dir) for k, url in FILES.items()}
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
    needs: dict[str, list[str]] = field(default_factory=dict)  # enzyme gene -> nutrients
    mol_keys: list[str] = field(default_factory=list)          # non-currency inputs and outputs


@dataclass
class Trace:
    start: list[str]                       # matched molecule names
    steps: list[Step]                      # reactions inside the starting pathway(s), in order
    core_pathways: list[str] = field(default_factory=list)
    # Where products leave the core pathways: molecule -> {pathway name: reaction count}
    exits: dict[str, dict[str, int]] = field(default_factory=dict)
    truncated: bool = False
    candidates: list[str] = field(default_factory=list)  # other names matching the query
    start_keys: list[str] = field(default_factory=list)

    @property
    def mol_keys(self) -> set[str]:
        return set(self.start_keys) | {k for s in self.steps for k in s.mol_keys}

    @property
    def genes(self) -> list[str]:
        """Enzyme genes in step order."""
        return list(dict.fromkeys(g for s in self.steps for g in s.enzymes))


_GREEK = {"α": "alpha", "β": "beta", "γ": "gamma", "δ": "delta", "ω": "omega"}
MAX_CLASS_MEMBERS = 12  # a class with more members than this is too broad to trace


def find_molecules(conn: sqlite3.Connection, query: str) -> tuple[set[str], list[str]]:
    """Molecule keys for a name, most direct match first: Reactome's own name, a ChEBI
    name of the molecule, of what it is derived from, or of a class it belongs to.
    Also returns other names containing the query, as suggestions."""
    q = " ".join(query.split())
    for g, word in _GREEK.items():
        q = q.replace(g, word)
    keys = {r[0] for r in conn.execute(
        "SELECT DISTINCT mol_key FROM entities WHERE name = ? COLLATE NOCASE", (q,))}
    for via in ("same", "derivative", "member"):
        if keys:
            break
        keys = {r[0] for r in conn.execute(
            "SELECT DISTINCT mol_key FROM molecule_names WHERE name = ? AND via = ?", (q, via))}
    too_broad = len(keys) > MAX_CLASS_MEMBERS
    marks = ",".join("?" * len(keys))
    if too_broad:  # suggest members instead
        others = [r[0] for r in conn.execute(f"""
            SELECT name, MIN(length(name)) FROM entities WHERE mol_key IN ({marks})
            GROUP BY mol_key ORDER BY 2 LIMIT 10""", tuple(keys))]
        return set(), others
    # Suggestions: other names containing the query (classes included); prefix matches first.
    others = [r[0] for r in conn.execute(f"""
        SELECT name FROM (
            SELECT name, mol_key FROM entities UNION SELECT name, mol_key FROM molecule_names)
        WHERE name LIKE ? AND name <> ? COLLATE NOCASE
          AND lower(name) NOT IN (   -- not another spelling of what was found
              SELECT lower(name) FROM molecule_names WHERE mol_key IN ({marks or "''"})
              UNION SELECT lower(name) FROM entities WHERE mol_key IN ({marks or "''"}))
        GROUP BY lower(name) ORDER BY name NOT LIKE ?, length(name), name LIMIT 10""",
        (f"%{q}%", q, *keys, *keys, f"{q}%"))]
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
                genes("catalyst"), genes("inhibitor"), genes("activator"), pw_names.get(pw, ""),
                mol_keys=sorted({k for r, _, k, _ in parts if r in ("input", "output") and not hub(k)})))
            nxt |= {k for r, _, k, _ in parts if r == "output" and not hub(k)}
        if truncated:
            break
        frontier = nxt - seen_keys
        seen_keys |= nxt
        depth += 1
    has_cofactors = conn.execute("SELECT 1 FROM sqlite_master WHERE name='enzyme_cofactors'").fetchone()
    if has_cofactors:
        need = cofactors.needs(conn, sorted({g for s in steps for g in s.enzymes}))
        for s in steps:
            s.needs = {g: need[g] for g in s.enzymes if g in need}
    start_names = sorted({r[0] for r in conn.execute(
        f"SELECT name FROM entities WHERE mol_key IN ({','.join('?' * len(start))})", tuple(start))})
    return Trace(start_names, steps, sorted(pw_names.get(p, p) for p in core),
                 {m: dict(v) for m, v in exits.items()},
                 truncated or bool(frontier and depth > max_depth), others, sorted(start))


def _needs(needs: dict[str, list[str]]) -> str:
    """{'FADS2': ['iron (heme)']} -> 'FADS2: iron (heme)'."""
    return "; ".join(f"{g}: {', '.join(n)}" for g, n in needs.items())


def format_trace(t: Trace, max_exits: int = 4) -> str:
    """Compact text for the CLI and the agent."""
    if not t.start:
        hint = f" Similar names: {', '.join(t.candidates)}." if t.candidates else ""
        return f"No molecule by that name in Reactome.{hint} Try an abbreviation (e.g. ALA, EPA)."
    out = [f"Start: {', '.join(t.start)}. Pathway(s): {'; '.join(t.core_pathways)}.",
           "step\tinputs -> outputs\tenzyme genes\tenzymes need\tcofactors\treaction"]
    for s in t.steps:
        enz = ", ".join(s.enzymes) or "(none listed)"
        if s.inhibitors:
            enz += f"; inhibited by {', '.join(s.inhibitors)}"
        if s.activators:
            enz += f"; activated by {', '.join(s.activators)}"
        out.append(f"{s.depth}\t{' + '.join(s.inputs) or '-'} -> {' + '.join(s.outputs) or '-'}"
                   f"\t{enz}\t{_needs(s.needs)}\t{', '.join(s.cofactors)}\t{s.name} [{s.reaction_id}]")
    if t.truncated:
        out.append("... stopped early: more steps not shown.")
    if any(s.needs for s in t.steps):
        out.append("'enzymes need' = nutrients the enzyme depends on as cofactors (UniProt). "
                   "Whether low intake actually slows a step in a person is a separate question.")
    if t.exits:
        out.append("Products used by other pathways (not followed; trace them to continue):")
        for mol, pws in t.exits.items():
            top = sorted(pws.items(), key=lambda kv: (-kv[1], kv[0]))
            more = f" +{len(top) - max_exits} more" if len(top) > max_exits else ""
            out.append(f"  {mol} -> " + "; ".join(p for p, _ in top[:max_exits]) + more)
    return "\n".join(out)
