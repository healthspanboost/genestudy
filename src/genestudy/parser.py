"""Parse 23andMe raw data files.

Format: '#' comment lines, then tab-separated rows:
    rsid  chromosome  position  genotype
Genotype is two alleles (e.g. "AG"), one allele on haploid
chromosomes (e.g. "A" on X/Y/MT in males), or "--" for a no-call.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Iterator

VALID_CHROMOSOMES = {str(i) for i in range(1, 23)} | {"X", "Y", "MT"}
VALID_ALLELES = set("ACGTDI")  # D/I = deletion/insertion calls


@dataclass(frozen=True)
class Variant:
    rsid: str
    chromosome: str
    position: int
    genotype: str | None  # None for no-call ("--")


class ParseError(ValueError):
    pass


def parse_line(line: str, lineno: int = 0) -> Variant:
    parts = line.rstrip("\r\n").split("\t")
    if len(parts) != 4:
        raise ParseError(f"line {lineno}: expected 4 columns, got {len(parts)}")
    rsid, chrom, pos, gt = parts
    if chrom not in VALID_CHROMOSOMES:
        raise ParseError(f"line {lineno}: unknown chromosome {chrom!r}")
    try:
        position = int(pos)
    except ValueError:
        raise ParseError(f"line {lineno}: bad position {pos!r}") from None
    if gt == "--":
        genotype = None
    elif 1 <= len(gt) <= 2 and set(gt) <= VALID_ALLELES:
        genotype = gt
    else:
        raise ParseError(f"line {lineno}: bad genotype {gt!r}")
    return Variant(rsid, chrom, position, genotype)


def parse_file(path: str | Path) -> Iterator[Variant]:
    with open(path, encoding="utf-8") as f:
        for lineno, line in enumerate(f, 1):
            if line.startswith("#") or not line.strip():
                continue
            yield parse_line(line, lineno)
