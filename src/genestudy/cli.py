"""Command-line interface."""
from __future__ import annotations

import argparse

from . import parser, store, synthetic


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


if __name__ == "__main__":
    main()
