"""Command-line interface."""
from __future__ import annotations

import argparse

from pathlib import Path

from . import gwas, match, parser, store, synthetic


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(prog="genestudy")
    sub = ap.add_subparsers(dest="cmd", required=True)

    imp = sub.add_parser("import", help="Load a 23andMe raw file into SQLite")
    imp.add_argument("raw_file")
    imp.add_argument("--db", default="genome.db")

    syn = sub.add_parser("synthetic", help="Write a synthetic 23andMe file")
    syn.add_argument("out")
    syn.add_argument("-n", type=int, default=1000)
    syn.add_argument("--seed", type=int, default=0)
    syn.add_argument("--male", action="store_true")

    look = sub.add_parser("lookup", help="Show your genotype for an rsid")
    look.add_argument("rsid")
    look.add_argument("--db", default="genome.db")

    fg = sub.add_parser("fetch-gwas", help="Download/refresh the GWAS Catalog reference data")
    fg.add_argument("--ref", default="reference.db")
    fg.add_argument("--file", help="Import an already-downloaded Catalog .zip/.tsv instead")
    fg.add_argument("--force", action="store_true", help="Re-import even if unchanged")

    m = sub.add_parser("matches", help="Show GWAS associations for your genotypes")
    m.add_argument("--db", default="genome.db")
    m.add_argument("--ref", default="reference.db")
    m.add_argument("--rsid")
    m.add_argument("--trait", help="Filter by trait text, e.g. caffeine")
    m.add_argument("--max-p", type=float, default=5e-8)
    m.add_argument("--limit", type=int, default=50)

    args = ap.parse_args(argv)
    if args.cmd == "import":
        conn = store.connect(args.db)
        n = store.load(conn, parser.parse_file(args.raw_file))
        print(f"Imported {n} variants into {args.db}")
    elif args.cmd == "synthetic":
        synthetic.generate(args.out, n=args.n, seed=args.seed, male=args.male)
        print(f"Wrote synthetic file {args.out}")
    elif args.cmd == "lookup":
        v = store.get(store.connect(args.db), args.rsid)
        print(f"{v.rsid}\tchr{v.chromosome}:{v.position}\t{v.genotype or 'no-call'}"
              if v else f"{args.rsid} not found")

    elif args.cmd == "fetch-gwas":
        conn = gwas.connect(args.ref)
        if args.file:
            n = gwas.load(conn, Path(args.file))
            print(f"Imported {n} GWAS associations into {args.ref}")
        else:
            updated, n = gwas.fetch(conn, Path(args.ref).parent / ".cache", force=args.force)
            print(f"{'Updated' if updated else 'Already up to date'}: "
                  f"{n} GWAS associations in {args.ref} (release {gwas.current_release(conn)})")
    elif args.cmd == "matches":
        rows = match.find_matches(args.db, args.ref, args.max_p, args.rsid, args.trait)
        for r in rows[:args.limit]:
            copies = "?" if r.copies is None else r.copies
            print(f"{r.rsid}\t{r.genotype}\trisk={r.risk_allele or '?'} x{copies}\t"
                  f"{r.trait}\t{r.gene or ''}\tOR/beta={r.or_beta}\tp={r.p_value:.0e}\t"
                  f"PMID:{r.pubmed_id}" + (f"\t[{r.strand_note}]" if r.strand_note else ""))
        print(f"-- {len(rows)} associations (showing {min(len(rows), args.limit)})")


if __name__ == "__main__":
    main()
