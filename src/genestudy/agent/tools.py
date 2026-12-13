"""Local tools the agent may call. Each returns compact text for the LLM."""
from __future__ import annotations

import sqlite3
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Callable

from .. import cofactors, enzymes, files, labs, match, pathways, reactions, regulation

MAX_ROWS = 30


def _obj(props: dict, required: list[str]) -> dict:
    return {"type": "object", "properties": props, "required": required,
            "additionalProperties": False}


# Provider-neutral tool specs (JSON Schema). Adapters translate these.
SPECS: list[dict[str, Any]] = [
    {
        "name": "lookup_snp",
        "description": "The user's genotype at one SNP plus everything the reference data says "
                       "about it: GWAS associations, ClinVar classifications, and the gene.",
        "parameters": _obj({"rsid": {"type": "string", "description": "e.g. rs762551"}}, ["rsid"]),
    },
    {
        "name": "search_trait",
        "description": "Find the user's SNPs associated with a trait or condition (GWAS Catalog, "
                       "genome-wide significant by default) and any ClinVar variants they carry "
                       "for matching conditions. Use plain trait words, e.g. 'caffeine', 'lactose', "
                       "'LDL cholesterol', 'type 2 diabetes'.",
        "parameters": _obj({
            "query": {"type": "string"},
            "max_p": {"type": "number", "description": "P-value cutoff; default 5e-8"},
        }, ["query"]),
    },
    {
        "name": "clinvar_findings",
        "description": "ClinVar variants the user carries that are classified pathogenic, likely "
                       "pathogenic, risk factor or drug response (conflicting ones excluded).",
        "parameters": _obj({
            "min_stars": {"type": "integer", "description": "ClinVar review stars 0-4; default 1"},
        }, []),
    },
    {
        "name": "pathways",
        "description": "Reactome pathways touched by genes where the user carries risk or ClinVar "
                       "alleles. Counts are not enrichment: large pathways collect more genes.",
        "parameters": _obj({
            "category": {"type": "string",
                         "description": "Optional top-level category, e.g. 'Metabolism'"},
        }, []),
    },
    {
        "name": "trace_metabolism",
        "description": "Follow a molecule step by step through its metabolic reactions (Reactome): "
                       "each step's inputs -> outputs, the enzyme genes that catalyse it, and "
                       "cofactors. Stays within the pathway(s) that use the starting molecule and "
                       "lists where products go next; trace a product to continue. Accepts common "
                       "or chemical names, abbreviations and classes, e.g. 'alpha-linolenic acid', "
                       "'EPA', 'omega-3 fatty acid', 'vitamin B12'. If nothing matches, it suggests "
                       "similar names. Also gives the user's genotype at each enzyme gene: their "
                       "SNPs with GWAS associations there (traits about the pathway's molecules "
                       "first) and ClinVar variants. Use for 'how does my body process X' questions.",
        "parameters": _obj({"molecule": {"type": "string"}}, ["molecule"]),
    },
    {
        "name": "cofactor_uses",
        "description": "Where in metabolism a mineral or vitamin is needed: pathways whose enzymes "
                       "need it as a cofactor (UniProt), with the enzyme genes. E.g. 'zinc', "
                       "'iron', 'magnesium', 'vitamin B6', 'B12'. Optionally only pathways whose "
                       "name contains `pathway`, e.g. 'linolenic'. trace_metabolism already shows "
                       "what each step's enzymes need.",
        "parameters": _obj({
            "nutrient": {"type": "string"},
            "pathway": {"type": "string", "description": "Optional pathway-name filter"},
        }, ["nutrient"]),
    },
    {
        "name": "gene_info",
        "description": "Description of a gene and the user's findings within it.",
        "parameters": _obj({"symbol": {"type": "string", "description": "e.g. MTHFR"}}, ["symbol"]),
    },
    {
        "name": "gene_regulators",
        "description": "Transcription factors that switch a gene on or off (CollecTRI, curated "
                       "from the literature): effect (activates/represses), evidence (number of "
                       "supporting source records) and PMIDs. Regulators known to sense a nutrient "
                       "are flagged as NUTRIENT LEVER with the nutrient and a citation. Set "
                       "targets=true to list the genes a transcription factor controls instead.",
        "parameters": _obj({
            "gene": {"type": "string", "description": "Gene symbol, e.g. LCT, HMOX1"},
            "targets": {"type": "boolean", "description": "Default false"},
        }, ["gene"]),
    },
    {
        "name": "nutrient_sensors",
        "description": "Curated list of gene regulators that a nutrient (or its lack) switches: "
                       "e.g. VDR by vitamin D, NRF2 (NFE2L2) by sulforaphane, MTF1 by zinc. "
                       "Search by nutrient, food or regulator; an empty query lists all.",
        "parameters": _obj({"query": {"type": "string"}}, ["query"]),
    },
    {
        "name": "upper_limit",
        "description": "Official safe upper intake limit for a vitamin or mineral (adults; "
                       "Institute of Medicine / NIH Office of Dietary Supplements), with what it "
                       "applies to (e.g. supplements only) and key cautions.",
        "parameters": _obj({"nutrient": {"type": "string", "description": "e.g. zinc, vitamin D"}},
                           ["nutrient"]),
    },
    {
        "name": "lab_range",
        "description": "Reference ranges for a blood or urine test: the clinical range (conventional "
                       "lab range) and the functional range (narrower holistic range; not a medical "
                       "standard), for the user's sex as inferred from their genome. Give a value "
                       "to see where it falls. E.g. 'homocysteine', 'ApoB', 'ferritin', 'TSH'.",
        "parameters": _obj({
            "test": {"type": "string"},
            "value": {"type": "number", "description": "Optional measured value, in the test's unit"},
        }, ["test"]),
    },
    {
        "name": "data_sources",
        "description": "Which reference databases are loaded, their release dates and sizes.",
        "parameters": _obj({}, []),
    },
]


def _table(header: list[str], rows: list[list[Any]], total: int | None = None) -> str:
    if not rows:
        return "No results."
    fmt = lambda v: "" if v is None else (f"{v:.2g}" if isinstance(v, float) else str(v))
    lines = ["\t".join(header)] + ["\t".join(fmt(v) for v in r) for r in rows[:MAX_ROWS]]
    total = len(rows) if total is None else total
    if total > MAX_ROWS:
        lines.append(f"... {total - MAX_ROWS} more not shown (strongest first).")
    return "\n".join(lines)


def _first(conds: str | None, n: int = 3) -> str:
    items = [c for c in (conds or "").split("|") if c and c != "not provided"]
    return "; ".join(items[:n])


INVESTIGATE_SPEC = {
    "name": "investigate",
    "description": "Investigate a question about the user's genome in depth: why they have "
                   "a trait or condition, how a food or exposure affects a trait, how to "
                   "improve something, or why a lab value is high or low. A multi-step search "
                   "through the biology, the user's variants and research-backed remedies; "
                   "takes minutes and costs more than other tools. Two calls: first with "
                   "confirmed=false, which returns how the question was understood and the "
                   "database terms found (no cost beyond a small classification); confirm "
                   "that with the user, then call with confirmed=true and the terms they "
                   "chose. Lookups, carrier and out-of-scope questions are answered by the "
                   "first call directly. Use the quicker tools for simple lookups.",
    "parameters": _obj({
        "question": {"type": "string", "description": "The user's question, in their words"},
        "confirmed": {"type": "boolean",
                      "description": "true only after the user confirmed the framing"},
        "terms": {"type": "array", "items": {"type": "string"},
                  "description": "Exact term names the user chose; [] keeps the defaults"},
    }, ["question", "confirmed", "terms"]),
}


@dataclass
class Toolbox:
    genome_db: Path
    reference_db: Path
    # Set by chat to allow the agent to start an investigation:
    # (question, confirmed, terms) -> text.
    investigator: Callable[..., str] | None = None

    def specs(self) -> list[dict[str, Any]]:
        return SPECS + ([INVESTIGATE_SPEC] if self.investigator else [])

    def investigate(self, question: str, confirmed: bool = False,
                    terms: list[str] | None = None) -> str:
        if not self.investigator:
            return "Investigations are not available here."
        return self.investigator(question, confirmed, terms or [])

    def check(self) -> list[str]:
        """Problems that would make every tool fail; empty when ready. Run before the agent
        starts, so a bad path is reported plainly instead of through the model."""
        problems = []
        for label, path, table, fix in (
                ("Genome database", self.genome_db, "genotypes",
                 "import your raw file first: genestudy import <raw file> --db <path>"),
                ("Reference database", self.reference_db, "sources",
                 "download reference data first: genestudy fetch-gwas --ref <path>")):
            p = Path(path).resolve()
            if not p.exists():
                where = f" (current folder: {Path.cwd()})"
                problems.append(f"{label} not found: {p}{where}. Pass --db/--ref, or {fix}.")
                continue
            if msg := files.diagnose(p, label):
                problems.append(msg)
                continue
            try:
                with sqlite3.connect(f"{p.as_uri()}?mode=ro", uri=True) as c:
                    tables = {r[0] for r in c.execute("SELECT name FROM sqlite_master")}
            except sqlite3.Error as e:
                problems.append(f"{label} can't be opened: {p}: {e}.")
                continue
            if table not in tables:
                problems.append(f"{label} {p} has no '{table}' table: wrong file? {fix}.")
        return problems

    SOURCES = (("gwas_catalog", "GWAS Catalog", "genestudy fetch-gwas"),
               ("clinvar", "ClinVar", "genestudy fetch-clinvar"))

    def missing_sources(self) -> list[str]:
        """Core sources never imported (tables may exist but be empty), with the fix for each."""
        loaded = set()
        if "sources" in self._tables():
            with self._conn() as c:
                loaded = {r[0] for r in c.execute("SELECT name FROM ref.sources WHERE row_count > 0")}
        return [f"{name} not loaded (run: {cmd})" for key, name, cmd in self.SOURCES
                if key not in loaded]

    def _caveat(self, out: str) -> str:
        """Prefix a tool result with missing-source warnings, so 'no results' isn't read as normal."""
        if missing := self.missing_sources():
            return ("NOTE: " + "; ".join(missing) + ". Findings from missing sources are absent "
                    "below; that is not evidence of a normal result.\n\n" + out)
        return out

    def _conn(self) -> sqlite3.Connection:
        conn = sqlite3.connect(self.genome_db)
        conn.execute("ATTACH DATABASE ? AS ref", (str(self.reference_db),))
        return conn

    def _tables(self) -> set[str]:
        with self._conn() as c:
            return {r[0] for r in c.execute("SELECT name FROM ref.sqlite_master WHERE type='table'")}

    # --- tools -----------------------------------------------------------
    def lookup_snp(self, rsid: str) -> str:
        rsid = rsid.strip().lower()
        with self._conn() as c:
            g = c.execute("SELECT chromosome, position, genotype FROM genotypes WHERE rsid=?",
                          (rsid,)).fetchone()
        if not g:
            return f"{rsid} is not on the user's chip."
        out = [f"{rsid} chr{g[0]}:{g[1]} genotype={g[2] or 'no-call'}"]
        if g[2] is None:
            return out[0]
        gw = match.find_matches(self.genome_db, self.reference_db, max_p=1.0, rsid=rsid)
        out.append("GWAS associations:\n" + _table(
            ["trait", "risk_allele", "copies", "or_beta", "p", "gene", "pmid", "note"],
            [[m.trait, m.risk_allele, m.copies, m.or_beta, m.p_value, m.gene, m.pubmed_id,
              m.strand_note] for m in gw]))
        cv = match.find_clinvar(self.genome_db, self.reference_db, min_stars=0,
                                notable_only=False, carriers_only=False, rsid=rsid)
        out.append("ClinVar:\n" + _table(
            ["gene", "alt_allele", "copies", "significance", "stars", "conditions"],
            [[v.gene, v.alt_allele, v.copies, v.significance, v.stars, _first(v.conditions)]
             for v in cv]))
        return self._caveat("\n\n".join(out))

    def search_trait(self, query: str, max_p: float = 5e-8) -> str:
        gw = match.find_matches(self.genome_db, self.reference_db, max_p=max_p, trait_like=query)
        seen, rows = set(), []
        for m in gw:
            key = (m.rsid, m.trait)
            if key not in seen:
                seen.add(key)
                rows.append([m.rsid, m.genotype, m.risk_allele, m.copies, m.trait, m.gene,
                             m.or_beta, m.p_value, m.pubmed_id, m.strand_note])
        parts = ["GWAS (copies = how many risk alleles the user has):\n" + _table(
            ["rsid", "genotype", "risk_allele", "copies", "trait", "gene", "or_beta", "p",
             "pmid", "note"], rows)]
        cv = [v for v in match.find_clinvar(self.genome_db, self.reference_db)
              if query.lower() in (v.conditions or "").lower()]
        parts.append("ClinVar variants carried for matching conditions:\n" + _table(
            ["rsid", "genotype", "gene", "copies", "significance", "stars", "conditions"],
            [[v.rsid, v.genotype, v.gene, v.copies, v.significance, v.stars,
              _first(v.conditions)] for v in cv]))
        return self._caveat("\n\n".join(parts))

    def clinvar_findings(self, min_stars: int = 1) -> str:
        cv = match.find_clinvar(self.genome_db, self.reference_db, min_stars=min_stars)
        return self._caveat("Consumer-chip calls for rare variants are often false positives; "
                "these need clinical confirmation.\n" + _table(
                    ["rsid", "genotype", "gene", "alt_allele", "copies", "significance", "stars",
                     "conditions"],
                    [[v.rsid, v.genotype, v.gene, v.alt_allele, v.copies, v.significance,
                      v.stars, _first(v.conditions)] for v in cv]))

    def pathways(self, category: str | None = None) -> str:
        if "pathways" not in self._tables():
            return "Reactome data not loaded (run: genestudy fetch-reactome)."
        hits = pathways.pathway_hits(self.genome_db, self.reference_db, top_level=category)
        return self._caveat(_table(["genes", "category", "pathway", "gene_symbols"],
                      [[len(h.genes), h.top_level, h.name, ", ".join(sorted(h.genes))]
                       for h in hits]))

    def trace_metabolism(self, molecule: str) -> str:
        if "reactions" not in self._tables():
            return "Reactome reactions not loaded (run: genestudy fetch-reactome)."
        with sqlite3.connect(self.reference_db) as c:
            t = reactions.trace(c, molecule)
            out = reactions.format_trace(t)
            if t.genes and "gwas_associations" in self._tables():
                found = enzymes.gene_genotypes(self.genome_db, self.reference_db, t.genes,
                                               enzymes.relevance(c, t.mol_keys))
                out += "\n\n" + enzymes.format_genotypes(found)
        return out

    def cofactor_uses(self, nutrient: str, pathway: str | None = None) -> str:
        if not {"enzyme_cofactors", "reactions"} <= self._tables():
            return "Cofactor data not loaded (run: genestudy fetch-reactome)."
        with sqlite3.connect(self.reference_db) as c:
            return cofactors.format_uses(*cofactors.uses(c, nutrient, pathway))

    def gene_info(self, symbol: str) -> str:
        symbol = symbol.strip().upper()
        out = []
        if "genes" in self._tables():
            with self._conn() as c:
                g = c.execute("SELECT description, gene_type FROM ref.genes WHERE symbol=?",
                              (symbol,)).fetchone()
            out.append(f"{symbol}: {g[0]} ({g[1]})" if g else f"{symbol}: no description loaded")
        findings = pathways.finding_genes(self.genome_db, self.reference_db).get(symbol, set())
        out.append(f"User's SNPs with risk/ClinVar alleles in {symbol}: "
                   + (", ".join(sorted(findings)) or "none")
                   + ". Use lookup_snp for details.")
        return self._caveat("\n".join(out))

    def gene_regulators(self, gene: str, targets: bool = False) -> str:
        if "tf_targets" not in self._tables():
            return "Gene regulation data not loaded (run: genestudy fetch-reactome)."
        gene = gene.strip().upper()
        with sqlite3.connect(self.reference_db) as c:
            links = (regulation.targets_of if targets else regulation.regulators_of)(c, gene)
        if not links:
            return (f"No curated targets for {gene}: it may not be a transcription factor."
                    if targets else f"No curated transcription factors regulate {gene}.")
        out = []
        if targets:
            if s := regulation.sensor_for(gene):
                out.append(f"NUTRIENT LEVER: {s.line()}")
            out.append(f"Genes regulated by {gene} ({len(links)}, best supported first):")
            rows = [[l.target + (f" (as {l.complex})" if l.complex else ""), l.effect,
                     l.effort, ", ".join(l.pmids[:3])] for l in links]
            out.append(_table(["target", "effect", "evidence", "PMIDs"], rows))
            return "\n".join(out)
        sensors = {l.tf: s for l in links if (s := regulation.sensor_for(l.tf))}
        for tf, s in sensors.items():
            out.append(f"NUTRIENT LEVER: {s.line()}")
        out.append(f"Transcription factors regulating {gene} ({len(links)}, best supported "
                   "first; evidence = supporting source records):")
        rows = [[l.label(), l.effect, l.effort, ", ".join(l.pmids[:3]),
                 "yes" if l.tf in sensors else ""] for l in links]
        out.append(_table(["regulator", "effect", "evidence", "PMIDs", "nutrient lever"], rows))
        return "\n".join(out)

    def nutrient_sensors(self, query: str) -> str:
        found = regulation.find_sensors(query) if query.strip() else regulation.nutrient_sensors()
        if not found:
            return "No nutrient-sensing regulator matches that. Try an empty query to list all."
        return "\n".join(s.line() for s in found)

    def upper_limit(self, nutrient: str) -> str:
        u = regulation.find_upper_limit(nutrient)
        if u is None:
            return (f"No official upper limit on file for {nutrient!r}. That is not evidence of "
                    "safety; check the NIH Office of Dietary Supplements fact sheet.")
        return f"{u.text()}\n{regulation.SOURCE_NOTE}"

    def lab_range(self, test: str, value: float | None = None) -> str:
        with labs.connect(self.reference_db) as c:
            t = labs.find(c, test)
            if t is None:
                near = labs.candidates(c, test)
                return (f"No lab test matches {test!r}."
                        + (f" Similar: {', '.join(near)}." if near else ""))
        return labs.describe(t, value, labs.genome_sex(self.genome_db))

    def data_sources(self) -> str:
        with self._conn() as c:
            rows = c.execute("SELECT name, release, fetched_at, row_count FROM ref.sources").fetchall()
            n = c.execute("SELECT COUNT(*) FROM genotypes").fetchone()[0]
        return f"User genotypes: {n} SNPs\n" + _table(["source", "release", "fetched", "rows"],
                                                       [list(r) for r in rows])

    # --- dispatch --------------------------------------------------------
    def run(self, name: str, args: dict[str, Any]) -> tuple[str, bool]:
        """Execute a tool. Returns (text, is_error)."""
        fn: Callable[..., str] | None = getattr(self, name, None) \
            if name in {s["name"] for s in self.specs()} else None
        if fn is None:
            return f"Unknown tool {name!r}.", True
        try:
            return fn(**args), False
        except Exception as e:  # report to the model rather than crash the chat
            return f"Tool error: {type(e).__name__}: {e}", True
