"""How far a variant moves the person from the population average, for ranking.

A GWAS entry gives an effect allele, its direction ("unit increase/decrease", or an
odds ratio), an effect size and often the allele's frequency. For the person:

    shift = direction x effect size x (copies they carry - copies an average person carries)

where the average person carries 2 x frequency copies. Being GG where 98% of people are
GG gives a shift near zero ("typical"), however strong the variant is. Positive = the
person's genotype raises the trait; negative = lowers it."""
from __future__ import annotations

import math
import re
import sqlite3
import statistics
from collections import defaultdict

_OR = re.compile(r"^\[[\d.,\s-]+\]$")
MIN_SHIFT = 0.02   # smaller shifts are "typical" and don't seed the tree (SD or ln OR units)


def direction(ci: str | None, or_beta: float | None) -> int | None:
    """+1 if the effect allele raises the trait, -1 if it lowers it, None if unknown."""
    t = (ci or "").lower()
    if "increase" in t:
        return 1
    if "decrease" in t:
        return -1
    if or_beta and _OR.match(t.strip()):  # a bare interval: an odds ratio
        return 1 if or_beta > 1 else -1 if or_beta < 1 else None
    return None


def size(ci: str | None, or_beta: float | None) -> float | None:
    """Effect size in comparable units: SD ("unit") betas, or ln(OR). Others None."""
    if or_beta is None:
        return None
    t = (ci or "").lower()
    if "increase" in t or "decrease" in t:
        return abs(or_beta) if "unit" in t and not re.search(r"mg|mmol|µmol|umol|g/l", t) \
            else None
    return abs(math.log(or_beta)) if or_beta > 0 and _OR.match(t.strip()) else None


def fill_frequencies(conn: sqlite3.Connection, hits: list[dict]) -> None:
    """Allele frequency from any catalog entry for the same SNP: the allele's own, or one
    minus the other allele's when only one other allele is reported."""
    missing = {h["rsid"] for h in hits if h.get("freq") is None}
    if not missing:
        return
    known: dict[str, dict[str, float]] = defaultdict(dict)
    rsids = sorted(missing)
    for i in range(0, len(rsids), 500):
        part = rsids[i:i + 500]
        for rsid, allele, f in conn.execute(f"""
                SELECT rsid, risk_allele, AVG(risk_allele_freq) FROM ref.gwas_associations
                WHERE rsid IN ({','.join('?' * len(part))}) AND risk_allele IS NOT NULL
                  AND risk_allele_freq > 0 AND risk_allele_freq < 1
                GROUP BY rsid, risk_allele""", part):
            known[rsid][allele] = f
    for h in hits:
        if h.get("freq") is None and h["risk_allele"]:
            k = known.get(h["rsid"], {})
            others = [a for a in k if a != h["risk_allele"]]
            h["freq"] = k.get(h["risk_allele"]) or (1 - k[others[0]] if len(others) == 1 else None)


def of_hit(h: dict) -> tuple[int | None, float | None]:
    """(direction of the person's deviation: +1/-1/None, shift or None)."""
    s, f, c = direction(h.get("ci"), h.get("or_beta")), h.get("freq"), h.get("copies")
    if s is None or f is None or c is None or h.get("note"):
        return None, None
    dev = c - 2 * f
    if abs(dev) < 1e-9:
        return None, 0.0
    sign = 1 if s * dev > 0 else -1
    eff = size(h.get("ci"), h.get("or_beta"))
    return sign, (s * eff * dev if eff is not None else None)


def per_snp(hits: list[dict]) -> dict[str, dict]:
    """One verdict per SNP over all its entries: direction by majority, shift by median."""
    by: dict[str, list[dict]] = defaultdict(list)
    for h in hits:
        by[h["rsid"]].append(h)
    out = {}
    for rsid, hs in by.items():
        dirs, shifts = [], []
        for h in hs:
            d, sh = of_hit(h)
            if d is not None:
                dirs.append(d)
            if sh is not None:
                shifts.append(sh)
        if not dirs:
            out[rsid] = {"direction": None, "shift": None, "hits": hs}
            continue
        d = 1 if sum(dirs) > 0 else -1 if sum(dirs) < 0 else None
        sh = statistics.median(shifts) if shifts else None
        out[rsid] = {"direction": d, "shift": sh, "hits": hs}
    return out
