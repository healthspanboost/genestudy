"""Command-line interface."""
from __future__ import annotations

import argparse
import os
import sqlite3
import sys

from pathlib import Path

from .download import DownloadError

from . import clinvar, cofactors, enzymes, files, gwas, match, parser, pathways, reactions, reactome, regulation, store, synthetic


def _main(argv: list[str] | None = None) -> None:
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

    fc = sub.add_parser("fetch-clinvar", help="Download/refresh ClinVar reference data")
    fc.add_argument("--ref", default="reference.db")
    fc.add_argument("--file", help="Import an already-downloaded variant_summary.txt.gz")
    fc.add_argument("--force", action="store_true")

    cv = sub.add_parser("clinvar", help="Show ClinVar variants you carry")
    cv.add_argument("--db", default="genome.db")
    cv.add_argument("--ref", default="reference.db")
    cv.add_argument("--rsid")
    cv.add_argument("--min-stars", type=int, default=1)
    cv.add_argument("--all", action="store_true",
                    help="Any significance (default: pathogenic, risk factor, drug response)")

    fr = sub.add_parser("fetch-reactome",
                        help="Download/refresh Reactome pathways and reactions, gene, molecule, "
                             "enzyme cofactor and gene regulation (CollecTRI) info")
    fr.add_argument("--ref", default="reference.db")
    fr.add_argument("--dir", help="Folder with files you downloaded yourself; they are used "
                                  "instead of downloading, and anything missing is downloaded")
    fr.add_argument("--force", action="store_true")

    pw = sub.add_parser("pathways", help="Pathways touched by your GWAS/ClinVar findings")
    pw.add_argument("--db", default="genome.db")
    pw.add_argument("--ref", default="reference.db")
    pw.add_argument("--category", help="Filter by top-level category, e.g. Metabolism")
    pw.add_argument("--max-p", type=float, default=5e-8)
    pw.add_argument("--limit", type=int, default=25)

    tr = sub.add_parser("trace", help="Follow a molecule through its metabolic reactions")
    tr.add_argument("molecule", help="Name or abbreviation, e.g. 'alpha-linolenic acid' or ALA")
    tr.add_argument("--ref", default="reference.db")
    tr.add_argument("--db", default="genome.db",
                    help="Your genome; your genotype at each enzyme is shown if it exists")

    cu = sub.add_parser("cofactor", help="Pathways whose enzymes need a mineral or vitamin")
    cu.add_argument("nutrient", help="e.g. zinc, iron, 'vitamin B6'")
    cu.add_argument("--pathway", help="Only pathways whose name contains this")
    cu.add_argument("--ref", default="reference.db")

    for name, help_ in (("ask", "Ask one question about your genome"),
                        ("chat", "Interactive conversation about your genome"),
                        ("investigate", "Investigate a question about your genome (root "
                                        "causes, traits and exposures, lab results), with "
                                        "research-backed remedies")):
        a = sub.add_parser(name, help=help_)
        if name == "ask":
            a.add_argument("question")
        if name == "investigate":
            a.add_argument("question", help="In your own words, e.g. 'why am I lactose "
                                            "intolerant?' or 'my homocysteine is 14, why?'")
            a.add_argument("--yes", "-y", action="store_true",
                           help="Start without the confirmation screen (also when not "
                                "run from a terminal)")
        if name in ("chat", "investigate"):
            a.add_argument("--mode", choices=("quick", "standard", "deep"), default="standard",
                           help="Investigation size: quick, standard (default) or deep")
            a.add_argument("--max-cost", type=float, default=-1.0,
                           help="Stop an investigation at this cost in USD (0 = no limit; "
                                "default: by mode, $2 for standard)")
            a.add_argument("--no-pubmed", action="store_true",
                           help="Don't search PubMed: nothing goes to NCBI, remedies aren't "
                                "researched (implied when every model runs locally)")
            a.add_argument("--reports", help="Folder for reports (default: 'reports' next to "
                                             "the genome database)")
        a.add_argument("--db", default="genome.db")
        a.add_argument("--ref", default="reference.db")
        a.add_argument("--preset", help="Model preset: best, balanced (default), budget, local")
        a.add_argument("--config", help="Config file with per-role models "
                                        "(default: genestudy.toml if present)")
        a.add_argument("--provider", help="Chat model provider: anthropic, openai or ollama "
                                          "(overrides the preset's chat model)")
        a.add_argument("--model", help="Chat model name (overrides the preset's chat model)")
        a.add_argument("--base-url", help="OpenAI-compatible endpoint URL")
        a.add_argument("--log", default=os.environ.get("GENESTUDY_LOG"),
                       help="Append every API request/response to this JSONL file "
                            "(contains genome-derived data; keep it private)")
        a.add_argument("--show-data", action="store_true",
                       help="Print exactly what each tool sends to the LLM")

    m = sub.add_parser("matches", help="Show GWAS associations for your genotypes")
    m.add_argument("--db", default="genome.db")
    m.add_argument("--ref", default="reference.db")
    m.add_argument("--rsid")
    m.add_argument("--trait", help="Filter by trait text, e.g. caffeine")
    m.add_argument("--max-p", type=float, default=5e-8)
    m.add_argument("--limit", type=int, default=50)

    args = ap.parse_args(argv)
    try:
        _run(args)
    except sqlite3.OperationalError as e:
        if "unable to open database file" not in str(e):
            raise
        writes = args.cmd.startswith("fetch-") or args.cmd == "import"
        found = [m for m in (files.diagnose(getattr(args, a), label, writes)
                             for a, label in (("db", "Genome database"), ("ref", "Reference database"))
                             if getattr(args, a, None)) if m]
        print("Can't open a database file.\n- " + "\n- ".join(
            found or [f"{e} (current folder: {Path.cwd()})"]), file=sys.stderr)
        raise SystemExit(2)


def _run(args: argparse.Namespace) -> None:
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
    elif args.cmd == "fetch-clinvar":
        conn = clinvar.connect(args.ref)
        if args.file:
            n = clinvar.load(conn, Path(args.file))
            print(f"Imported {n} ClinVar variants into {args.ref}")
        else:
            updated, n = clinvar.fetch(conn, Path(args.ref).parent / ".cache", force=args.force)
            print(f"{'Updated' if updated else 'Already up to date'}: "
                  f"{n} ClinVar variants in {args.ref} (release {clinvar.current_release(conn)})")
    elif args.cmd == "clinvar":
        rows = match.find_clinvar(args.db, args.ref, args.min_stars,
                                  notable_only=not args.all, rsid=args.rsid)
        for r in rows:
            conds = (r.conditions or "").split("|")[:3]
            print(f"{r.rsid}\t{r.genotype}\t{r.gene or ''}\t{r.alt_allele} x{r.copies}\t"
                  f"{r.significance}\t{'*' * r.stars}\t{'; '.join(conds)}")
        print(f"-- {len(rows)} variants. Consumer-chip calls for rare variants are often "
              "wrong; confirm any finding with a clinical test.")
    elif args.cmd == "fetch-reactome":
        conn = reactome.connect(args.ref)
        rconn = reactions.connect(args.ref)
        cache = Path(args.ref).parent / ".cache"
        failed = []
        for label, mod, c in (("pathways", reactome, conn), ("reactions", reactions, rconn),
                              ("cofactors", cofactors, cofactors.connect(args.ref)),
                              ("regulation", regulation, regulation.connect(args.ref))):
            try:
                updated, counts = mod.fetch(c, cache, force=args.force,
                                            local_dir=Path(args.dir) if args.dir else None)
            except DownloadError as e:
                failed.append(label)
                print(f"{label}: FAILED\n  {e}", file=sys.stderr)
                continue
            print(f"{label}: " + (f"updated {counts}" if updated else
                  f"already up to date (release {mod.current_release(c)})"))
        if failed:
            print(f"Skipped: {', '.join(failed)}. Everything else is usable; "
                  "the agent works without these.", file=sys.stderr)
            sys.exit(1)
    elif args.cmd == "cofactor":
        print(cofactors.format_uses(*cofactors.uses(cofactors.connect(args.ref), args.nutrient,
                                                    args.pathway)))
    elif args.cmd == "trace":
        conn = reactions.connect(args.ref)
        t = reactions.trace(conn, args.molecule)
        print(reactions.format_trace(t))
        if t.genes and Path(args.db).exists():
            found = enzymes.gene_genotypes(args.db, args.ref, t.genes,
                                           enzymes.relevance(conn, t.mol_keys))
            print("\n" + enzymes.format_genotypes(found))
    elif args.cmd == "pathways":
        hits = pathways.pathway_hits(args.db, args.ref, args.max_p, args.category)
        for h in hits[:args.limit]:
            genes = ", ".join(sorted(h.genes))
            print(f"{len(h.genes):>3}  {h.top_level} > {h.name}  [{genes}]")
        print(f"-- {len(hits)} pathways (showing {min(len(hits), args.limit)}). "
              "Large pathways naturally collect more genes; counts are not enrichment.")
    elif args.cmd in ("ask", "chat", "investigate"):
        from .agent.agent import Agent
        from .agent import models
        from .agent.providers import build, chat_override
        from .agent.tools import Toolbox

        def show(call, out):
            print(f"  [tool] {call.name}({call.args})", flush=True)
            if args.show_data:
                print("    " + out.replace("\n", "\n    "), flush=True)

        toolbox = Toolbox(Path(args.db), Path(args.ref))
        if problems := toolbox.check():
            print("Can't start: the agent's tools would fail.\n- " + "\n- ".join(problems),
                  file=sys.stderr)
            raise SystemExit(2)
        for m in toolbox.missing_sources():
            print(f"Note: {m}. Answers will be limited until it is.", file=sys.stderr)
        preset, roles = models.resolve(args.preset, args.config,
                                       chat_override(args.provider, args.model, args.base_url))
        log = None
        if args.log:
            from .agent.log import ApiLog
            log = ApiLog(args.log)
            print(f"Logging API traffic to {args.log}", file=sys.stderr)
        if args.cmd in ("chat", "investigate"):
            from .investigate import run as inv

            cost = None if args.max_cost == 0 else args.max_cost
            s = inv.setup(roles, preset, args.mode, cost, args.no_pubmed, log, args.show_data)
            reports = Path(args.reports) if args.reports else Path(args.db).parent / "reports"
            cache = Path(args.ref).parent / ".cache"

            from .intent.confirm import confirm, render
            from .intent.plan import answer_directly

            def err(text):
                print(text, file=sys.stderr, flush=True)

            def run(plan, usage, summary=True):
                if plan.direct:
                    return None, answer_directly(plan, toolbox)
                if summary:
                    err(s.summary(plan.check))
                return inv.run_plan(toolbox, s, plan, reports, cache, usage)

            if args.cmd == "investigate":
                from .intent.classify import Intake
                interactive = sys.stdin.isatty() and not args.yes
                im = inv.IntakeModel(s)
                plan = im.plan(toolbox, args.question)
                while interactive:
                    if not plan.direct:
                        err(s.summary(plan.check))
                    action, text = confirm(plan, out=err)
                    if action == "quit":
                        return
                    if action == "start":
                        break
                    plan = im.plan(toolbox, f"{args.question}\n(Correction: {text})")
                else:
                    err(render(plan))
                intake = plan.intake
                others = [k for k in range(len(intake.intents)) if k != intake.main]
                while plan is not None:
                    tree, result = run(plan, im.usage, summary=not interactive)
                    print(inv.result_text(tree, result) if tree else result)
                    im.usage, plan = models.Usage(), None
                    while others and plan is None:  # mixed questions: main intent first
                        o = intake.intents[others.pop(0)]
                        line = f"You also asked: {o.label} ({o.summary or o.subject()})"
                        if not interactive:
                            err(f"{line}. Ask it on its own to run it.")
                            continue
                        if input(f"\n{line}. Run it now? [y/N] ").strip().lower() in ("y", "yes"):
                            k = intake.intents.index(o)
                            p = im.plan(toolbox, intake.question,
                                        Intake(intake.question, intake.intents, k))
                            if not p.direct:
                                err(s.summary(p.check))
                            if confirm(p, out=err)[0] == "start":
                                plan = p
                return

            toolbox.investigator = inv.ChatInvestigator(toolbox, s, reports, cache)
        print(models.describe(preset, roles, used=("chat",)), file=sys.stderr)
        if args.cmd == "chat":
            print("Questions about causes, traits, exposures or lab results may start an "
                  f"investigation ({args.mode} mode); it is confirmed with you first.",
                  file=sys.stderr)
        agent = Agent(build(roles["chat"], log), toolbox, on_tool=show)

        def ask(q):
            print(agent.ask(q))
            print(f"[{agent.last_usage.summary()} | session {agent.provider.usage.summary()}]",
                  file=sys.stderr)

        if args.cmd == "ask":
            ask(args.question)
        else:
            print("Ask about your genome. Ctrl-D or 'exit' to quit.")
            while True:
                try:
                    q = input("\n> ").strip()
                except (EOFError, KeyboardInterrupt):
                    break
                if q.lower() in ("exit", "quit"):
                    break
                if q:
                    print()
                    ask(q)
    elif args.cmd == "matches":
        rows = match.find_matches(args.db, args.ref, args.max_p, args.rsid, args.trait)
        for r in rows[:args.limit]:
            copies = "?" if r.copies is None else r.copies
            print(f"{r.rsid}\t{r.genotype}\trisk={r.risk_allele or '?'} x{copies}\t"
                  f"{r.trait}\t{r.gene or ''}\tOR/beta={r.or_beta}\tp={r.p_value:.0e}\t"
                  f"PMID:{r.pubmed_id}" + (f"\t[{r.strand_note}]" if r.strand_note else ""))
        print(f"-- {len(rows)} associations (showing {min(len(rows), args.limit)})")


def main(argv: list[str] | None = None) -> None:
    try:
        _main(argv)
    except DownloadError as e:
        print(e, file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
