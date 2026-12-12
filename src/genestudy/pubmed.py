"""PubMed search for the investigation (NCBI E-utilities).

Two stages, like a person skimming: `search` returns one line per paper (PMID, year,
study type, title); `read` returns abstracts for chosen papers; `fulltext` pulls
matching paragraphs from a paper's free PubMed Central version.

Privacy: queries go to NCBI. `check_query` rejects anything that looks like personal
genetic data (rsIDs, genotypes, 23andMe IDs); only biology terms may be sent. We send
a generic tool name, and an email only if the user configured one.

Everything fetched is cached locally (SQLite), so repeat runs send fewer queries.
"""
from __future__ import annotations

import json
import os
import re
import sqlite3
import threading
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from dataclasses import asdict, dataclass, field
from pathlib import Path

from .download import USER_AGENT, _open

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
SEARCH_RESULTS = 15
MAX_READ = 5
SEARCH_TTL_DAYS = 30

# Exclude animal-only studies while keeping new papers not yet MeSH-indexed.
HUMAN_FILTER = " NOT (animals[mh] NOT humans[mh])"

_PERSONAL = [
    (re.compile(r"\brs\d{3,}\b", re.I), "an rsID"),
    (re.compile(r"\bi\d{6,}\b"), "a 23andMe variant ID"),
    (re.compile(r"\b(genotype|allele)s?\s*[:=]?\s*[ACGTDI]{1,2}\b", re.I), "a genotype"),
    (re.compile(r"\b[ACGT]{1,2}\s*(genotype|homozygo|heterozygo)", re.I), "a genotype"),
    (re.compile(r"\bchr(om(osome)?)?\s*\w{1,2}\s*[:]\s*\d{3,}", re.I), "a genome position"),
]


class QueryRejected(ValueError):
    pass


def check_query(query: str) -> str:
    """Return the query if it contains only biology terms; raise QueryRejected otherwise."""
    q = query.strip()
    if not q:
        raise QueryRejected("empty query")
    for pattern, what in _PERSONAL:
        if pattern.search(q):
            raise QueryRejected(
                f"query contains {what}; PubMed queries may contain only biology terms "
                "(genes, molecules, conditions, interventions), never personal genetic data")
    return q


STUDY_TYPES = [  # most informative first
    ("Meta-Analysis", "meta-analysis"), ("Systematic Review", "systematic review"),
    ("Randomized Controlled Trial", "randomized trial"), ("Clinical Trial", "clinical trial"),
    ("Observational Study", "observational"), ("Comparative Study", "comparative"),
    ("Review", "review"), ("Case Reports", "case report"),
]


@dataclass
class Article:
    pmid: str
    title: str = ""
    year: str = ""
    journal: str = ""
    abstract: str = ""
    pub_types: list[str] = field(default_factory=list)
    mesh: list[str] = field(default_factory=list)
    pmc: str | None = None

    @property
    def retracted(self) -> bool:
        return "Retracted Publication" in self.pub_types

    @property
    def is_retraction_notice(self) -> bool:
        return "Retraction of Publication" in self.pub_types

    @property
    def species(self) -> str:
        m = set(self.mesh)
        if "Humans" in m:
            return "human"
        if "Animals" in m:
            return "animal"
        if {"Cells, Cultured", "Cell Line", "In Vitro Techniques"} & m:
            return "cell"
        return "not indexed"

    @property
    def study_type(self) -> str:
        for pt, label in STUDY_TYPES:
            if pt in self.pub_types:
                return label
        if self.species in ("animal", "cell"):
            return f"{self.species} study"
        return "other"

    def line(self) -> str:
        flags = " [RETRACTED: do not use]" if self.retracted else ""
        free = ", free full text" if self.pmc else ""
        return (f"PMID {self.pmid} | {self.year} | {self.study_type} | {self.species}{free} | "
                f"{self.title}{flags}")


def _text(el: ET.Element | None) -> str:
    return " ".join("".join(el.itertext()).split()) if el is not None else ""


def parse_pubmed_xml(xml: bytes | str) -> list[Article]:
    root = ET.fromstring(xml)
    out = []
    for a in root.findall("PubmedArticle"):
        cit = a.find("MedlineCitation")
        art = cit.find("Article")
        parts = []
        for t in art.findall("Abstract/AbstractText"):
            label = t.get("Label")
            parts.append(f"{label}: {_text(t)}" if label else _text(t))
        year = (art.findtext("Journal/JournalIssue/PubDate/Year")
                or (art.findtext("Journal/JournalIssue/PubDate/MedlineDate") or "")[:4])
        own_pmc = [i.text for i in a.findall("PubmedData/ArticleIdList/ArticleId")
                   if i.get("IdType") == "pmc"]  # not the reference list's IDs
        out.append(Article(
            pmid=cit.findtext("PMID"), title=_text(art.find("ArticleTitle")), year=year,
            journal=art.findtext("Journal/ISOAbbreviation") or art.findtext("Journal/Title") or "",
            abstract="\n".join(parts),
            pub_types=[_text(p) for p in art.findall("PublicationTypeList/PublicationType")],
            mesh=[m.findtext("DescriptorName") for m in
                  cit.findall("MeshHeadingList/MeshHeading")],
            pmc=own_pmc[0] if own_pmc else None))
    return out


def parse_pmc_paragraphs(xml: bytes | str) -> list[tuple[str, str]]:
    """(section title, paragraph) pairs from a PMC article body."""
    root = ET.fromstring(xml)
    body = root.find(".//body")
    out: list[tuple[str, str]] = []
    if body is None:
        return out

    def walk(el, section):
        for child in el:
            if child.tag == "sec":
                walk(child, _text(child.find("title")) or section)
            elif child.tag == "p":
                out.append((section, _text(child)))
            elif child.tag in ("table-wrap", "fig"):
                cap = _text(child.find(".//caption"))
                if cap:
                    out.append((section, f"[{child.tag}] {cap}"))
    walk(body, "Body")
    return out


class PubMed:
    def __init__(self, cache_db: str | Path, api_key: str | None = None,
                 email: str | None = None):
        self.cache = sqlite3.connect(cache_db, check_same_thread=False)
        self.cache.executescript("""
            CREATE TABLE IF NOT EXISTS searches (key TEXT PRIMARY KEY, pmids TEXT, ts REAL);
            CREATE TABLE IF NOT EXISTS articles (pmid TEXT PRIMARY KEY, data TEXT);
            CREATE TABLE IF NOT EXISTS fulltext (pmc TEXT PRIMARY KEY, data TEXT);
        """)
        self.api_key = api_key or os.environ.get("NCBI_API_KEY")
        self.email = email or os.environ.get("GENESTUDY_NCBI_EMAIL")
        self._interval = 0.11 if self.api_key else 0.34  # NCBI: 10/s with a key, else 3/s
        self._last = 0.0
        self._lock = threading.Lock()
        self.requests = 0  # sent to NCBI (cache hits don't count)

    # --- HTTP ----------------------------------------------------------------
    def _get(self, endpoint: str, **params) -> bytes:
        params["tool"] = "genestudy"
        if self.email:
            params["email"] = self.email
        if self.api_key:
            params["api_key"] = self.api_key
        url = EUTILS + endpoint + "?" + urllib.parse.urlencode(params)
        with self._lock:
            wait = self._last + self._interval - time.monotonic()
            if wait > 0:
                time.sleep(wait)
            req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
            with _open(req, 60) as resp:
                data = resp.read()
            self._last = time.monotonic()
            self.requests += 1
        return data

    # --- cache ---------------------------------------------------------------
    def _cached_articles(self, pmids: list[str]) -> dict[str, Article]:
        if not pmids:
            return {}
        rows = self.cache.execute(
            f"SELECT data FROM articles WHERE pmid IN ({','.join('?' * len(pmids))})", pmids)
        return {(a := Article(**json.loads(r[0]))).pmid: a for r in rows}

    def articles(self, pmids: list[str]) -> list[Article]:
        """Articles in the given order, fetching only those not cached."""
        have = self._cached_articles(pmids)
        missing = [p for p in pmids if p not in have]
        if missing:
            for a in parse_pubmed_xml(self._get("efetch.fcgi", db="pubmed",
                                                id=",".join(missing), retmode="xml")):
                have[a.pmid] = a
                self.cache.execute("INSERT OR REPLACE INTO articles VALUES (?, ?)",
                                   (a.pmid, json.dumps(asdict(a))))
            self.cache.commit()
        return [have[p] for p in pmids if p in have]

    # --- the three operations -------------------------------------------------
    def search(self, query: str, humans_only: bool = True,
               n: int = SEARCH_RESULTS) -> list[Article]:
        """Top `n` papers by relevance. Retraction notices are dropped."""
        term = check_query(query) + (HUMAN_FILTER if humans_only else "")
        key = f"{n}|{term}"
        row = self.cache.execute("SELECT pmids, ts FROM searches WHERE key=?", (key,)).fetchone()
        if row and time.time() - row[1] < SEARCH_TTL_DAYS * 86400:
            pmids = json.loads(row[0])
        else:
            res = json.loads(self._get("esearch.fcgi", db="pubmed", term=term, retmax=n,
                                       sort="relevance", retmode="json"))
            pmids = res["esearchresult"]["idlist"]
            self.cache.execute("INSERT OR REPLACE INTO searches VALUES (?, ?, ?)",
                               (key, json.dumps(pmids), time.time()))
            self.cache.commit()
        return [a for a in self.articles(pmids) if not a.is_retraction_notice]

    def read(self, pmids: list[str]) -> list[Article]:
        return self.articles([str(p).strip() for p in pmids][:MAX_READ])

    def fulltext(self, pmid: str, find: str | None = None,
                 max_chars: int = 6000) -> tuple[Article | None, list[tuple[str, str]]]:
        """Paragraphs from the free full text: those mentioning any word in `find`
        (e.g. "mg dose daily"), else the Methods and Results sections."""
        arts = self.articles([pmid])
        if not arts or not arts[0].pmc:
            return (arts[0] if arts else None), []
        art = arts[0]
        row = self.cache.execute("SELECT data FROM fulltext WHERE pmc=?", (art.pmc,)).fetchone()
        if row:
            paras = [tuple(p) for p in json.loads(row[0])]
        else:
            paras = parse_pmc_paragraphs(self._get("efetch.fcgi", db="pmc", id=art.pmc,
                                                   retmode="xml"))
            self.cache.execute("INSERT OR REPLACE INTO fulltext VALUES (?, ?)",
                               (art.pmc, json.dumps(paras)))
            self.cache.commit()
        if find:
            words = [w.lower() for w in find.split() if w.strip()]
            chosen = [p for p in paras if any(w in p[1].lower() for w in words)]
        else:
            chosen = [p for p in paras if re.search(r"method|result|material|intervention",
                                                    p[0], re.I)] or paras
        out, size = [], 0
        for sec, text in chosen:
            if size + len(text) > max_chars:
                break
            out.append((sec, text))
            size += len(text)
        return art, out


# --- tool interface for the agent ------------------------------------------------

SPECS = [
    {
        "name": "pubmed_search",
        "description": "Search PubMed. Returns up to 15 papers, one line each: PMID, year, study "
                       "type, species, whether free full text exists, and title. Human studies "
                       "only by default; set include_animal for animal and cell studies when "
                       "human results are thin. Use biology terms only (genes, molecules, "
                       "conditions, interventions): never genotypes or rsIDs.",
        "parameters": {"type": "object", "properties": {
            "query": {"type": "string", "description": "PubMed query, e.g. 'lactase persistence "
                                                       "probiotics randomized'"},
            "include_animal": {"type": "boolean", "description": "Default false"},
        }, "required": ["query"], "additionalProperties": False},
    },
    {
        "name": "pubmed_read",
        "description": "Abstracts of up to 5 papers chosen from a search, with study type and "
                       "species. Use only what an abstract states.",
        "parameters": {"type": "object", "properties": {
            "pmids": {"type": "array", "items": {"type": "string"}},
        }, "required": ["pmids"], "additionalProperties": False},
    },
    {
        "name": "pubmed_fulltext",
        "description": "Paragraphs from a paper's free full text (PubMed Central) when the "
                       "abstract lacks a detail, typically the dose. `find` picks paragraphs "
                       "containing any of its words, e.g. 'mg dose daily weeks'.",
        "parameters": {"type": "object", "properties": {
            "pmid": {"type": "string"},
            "find": {"type": "string"},
        }, "required": ["pmid"], "additionalProperties": False},
    },
]


class PubMedTools:
    """Formats PubMed results for the model. `retrieved` records every PMID shown, so
    citations can be checked against what was actually retrieved."""

    def __init__(self, pubmed: PubMed):
        self.pubmed = pubmed
        self.retrieved: set[str] = set()

    def pubmed_search(self, query: str, include_animal: bool = False) -> str:
        try:
            arts = self.pubmed.search(query, humans_only=not include_animal)
        except QueryRejected as e:
            return f"Query rejected: {e}."
        self.retrieved |= {a.pmid for a in arts}
        if not arts:
            hint = "" if include_animal else " Try broader terms, or include_animal=true."
            return "No papers found." + hint
        return "\n".join(a.line() for a in arts)

    def pubmed_read(self, pmids: list[str]) -> str:
        arts = self.pubmed.read(pmids)
        self.retrieved |= {a.pmid for a in arts}
        if not arts:
            return "No papers found for those PMIDs."
        blocks = []
        for a in arts:
            head = f"PMID {a.pmid} | {a.year} | {a.journal} | {a.study_type} | {a.species}"
            if a.retracted:
                head += " | RETRACTED: do not use as evidence"
            blocks.append(f"{head}\n{a.title}\n{a.abstract or '(no abstract)'}")
        skipped = len(pmids) - MAX_READ
        tail = f"\n\n({skipped} PMIDs not read: max {MAX_READ} per call.)" if skipped > 0 else ""
        return "\n\n".join(blocks) + tail

    def pubmed_fulltext(self, pmid: str, find: str | None = None) -> str:
        art, paras = self.pubmed.fulltext(pmid, find)
        if art is None:
            return f"PMID {pmid} not found."
        self.retrieved.add(art.pmid)
        if not art.pmc:
            return f"PMID {pmid} has no free full text; only the abstract is available."
        if not paras:
            return f"PMID {pmid} ({art.pmc}): no paragraphs matched '{find}'."
        return f"PMID {pmid} ({art.pmc}) full text:\n" + "\n".join(
            f"[{sec}] {text}" for sec, text in paras)

    def run(self, name: str, args: dict) -> tuple[str, bool]:
        fn = getattr(self, name, None) if name in {s["name"] for s in SPECS} else None
        if fn is None:
            return f"Unknown tool {name!r}.", True
        try:
            return fn(**args), False
        except Exception as e:
            return f"Tool error: {type(e).__name__}: {e}", True
