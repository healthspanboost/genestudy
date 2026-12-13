"""Set up and run one investigation: models, PubMed, the upfront summary, progress
lines and output files. Used by `genestudy investigate` and by chat."""
from __future__ import annotations

import re
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Callable

from ..agent import models
from ..agent.models import ModelSpec, Usage
from ..agent.providers import build
from ..agent.tools import Toolbox
from ..pubmed import PubMed, PubMedTools
from . import output
from .engine import Investigation, _usage_dict
from .synthesis import bottom_line
from .tree import Lever, Limits, Node, Seed, Tree

STEPS = ("node", "intervention", "synthesis")


class LoggedPubMedTools(PubMedTools):
    """PubMed tools that show each query (--show-data) and record it in the API log."""

    def __init__(self, pubmed: PubMed, log=None, show: Callable[[str], None] | None = None):
        super().__init__(pubmed)
        self.log, self.show = log, show

    def run(self, name: str, args: dict) -> tuple[str, bool]:
        out, err = super().run(name, args)
        if self.log:
            self.log.write("pubmed", tool=name, args=args, error=err, result=out)
        if self.show:
            self.show(f"  [pubmed] {name}({args})")
        return out, err


@dataclass
class Setup:
    roles: dict[str, ModelSpec]
    preset: str
    limits: Limits
    pubmed: bool
    log: object = None
    show_data: bool = False

    def summary(self, check: bool = False) -> str:
        """`check`: a remedy check (one remedy researched, no tree, no synthesis)."""
        steps = ("intake", "intervention") if check else ("intake", *STEPS)
        lines = [f"Models (preset: {self.preset}):"]
        for r in steps:
            s = self.roles[r]
            lines.append(f"  {r:<12} {s.model:<20} -> {s.destination()}")
        clouds = sorted({self.roles[r].destination() for r in steps if not self.roles[r].local})
        l = self.limits
        ceiling = f", cost ceiling ${l.max_cost:.2f}" if l.max_cost is not None else ""
        lines += [
            ("Limits: one remedy researched, " + f"{l.searches} PubMed searches" + ceiling
             if check else
             f"Limits: depth {l.depth}, {l.nodes} nodes, {l.breadth} per node, {l.levers} levers"
             + ceiling),
            "Estimated cost: " + models.estimate_investigation(
                self.roles, 0 if check else l.nodes, 1 if check else l.levers, l.max_cost,
                synthesis=not check),
            "Sent: the condition, the biology being examined and your genotypes at the genes "
            "examined. Never your genome file."
            + (f" Recipients: {', '.join(clouds)}." if clouds else " Nothing leaves your machine."),
            "PubMed searches go to NCBI (biology terms only, never genotypes)."
            if self.pubmed else "PubMed is off: remedies will not be researched.",
        ]
        return "\n".join(lines)


def setup(roles: dict[str, ModelSpec], preset: str, mode: str = "standard",
          max_cost: float | None = -1.0, no_pubmed: bool = False, log=None,
          show_data: bool = False) -> Setup:
    """`max_cost` -1 keeps the mode's ceiling; None removes it. PubMed is off with
    --no-pubmed, and when every investigation step runs locally (nothing else leaves
    the machine, so PubMed queries shouldn't either)."""
    over = {} if max_cost == -1.0 else {"max_cost": max_cost}
    limits = Limits.mode(mode, **over)
    pubmed = not no_pubmed and not all(roles[r].local for r in STEPS)
    return Setup(roles, preset, limits, pubmed, log, show_data)


def progress(kind: str, item, tree: Tree) -> None:
    if kind == "decided" and isinstance(item, Node):
        detail = item.error or item.prune_reason or ""
        print(f"  [{item.id}] {'  ' * item.depth}{item.name} ({item.type}): "
              f"{item.status.replace('_', ' ')}" + (f" - {detail}" if detail else ""),
              file=sys.stderr, flush=True)
    elif kind == "tree_done":
        print("Researching remedies...", file=sys.stderr, flush=True)
    elif kind == "writing":
        print("Writing the report...", file=sys.stderr, flush=True)
    elif kind == "lever" and isinstance(item, Lever):
        n = len(item.remedies)
        print(f"  [{item.id}] {item.lever}: {item.status.replace('_', ' ')}"
              + (f", {n} remed{'y' if n == 1 else 'ies'}" if item.status == "researched" else "")
              + (f" - {item.error}" if item.error else ""), file=sys.stderr, flush=True)


def data_notes(toolbox: Toolbox) -> list[str]:
    """Reference data a run would miss, said before it starts."""
    tables = toolbox._tables()
    notes = []
    if "tf_targets" not in tables:
        notes.append("Gene regulation data (CollecTRI) isn't loaded, so regulators and "
                     "nutrient levers can't be checked: run genestudy fetch-reactome.")
    if "entities" not in tables:
        notes.append("Metabolism data (Reactome reactions) isn't loaded, so molecules can't "
                     "be traced: run genestudy fetch-reactome.")
    return notes


class IntakeModel:
    """The intent layer's model calls (classify, suggest), with their cost."""

    def __init__(self, s: Setup):
        self.s, self.usage = s, Usage()

    def _provider(self):
        return build(self.s.roles["intake"], self.s.log)

    def _counted(self, fn):
        p = self._provider()
        try:
            return fn(p)
        finally:
            if (u := getattr(p, "usage", None)) is not None:
                self.usage += u

    def plan(self, toolbox: Toolbox, question: str, intake=None):
        from ..intent.classify import classify
        from ..intent.plan import build_plan
        from ..intent.resolve import suggest
        intake = intake or self._counted(lambda p: classify(p, question))
        plan = build_plan(intake, toolbox,
                          lambda kind, words: self._counted(lambda p: suggest(p, kind, words)))
        if not plan.direct:
            plan.notes += [n for n in data_notes(toolbox) if n not in plan.notes]
        return plan


def _investigation(toolbox: Toolbox, s: Setup, cache_dir: Path) -> Investigation:
    pubmed = None
    if s.pubmed:
        cache_dir.mkdir(parents=True, exist_ok=True)
        show = (lambda line: print(line, file=sys.stderr, flush=True)) if s.show_data else None
        pubmed = LoggedPubMedTools(PubMed(cache_dir / "pubmed.db"), s.log, show)
    maker = lambda role: (lambda: build(s.roles[role], s.log))  # noqa: E731
    inv = Investigation(toolbox, maker("node"), s.limits, pubmed=pubmed, on_event=progress,
                        model_name=s.roles["node"].model,
                        make_intervention=maker("intervention"),
                        make_synthesis=maker("synthesis"),
                        model_names={r: s.roles[r].model for r in STEPS})
    return inv


def investigate(toolbox: Toolbox, s: Setup, condition: str, question: str | None,
                reports_dir: Path, cache_dir: Path, seed: Seed | None = None,
                intake_usage: Usage | None = None) -> tuple[Tree, dict[str, Path]]:
    inv = _investigation(toolbox, s, cache_dir)
    print(f"Investigating {condition}...", file=sys.stderr, flush=True)
    tree = inv.run(condition, question, seed)
    return _finish(tree, s, intake_usage, reports_dir)


def _finish(tree: Tree, s: Setup, intake_usage: Usage | None,
            reports_dir: Path) -> tuple[Tree, dict[str, Path]]:
    if intake_usage is not None and intake_usage.calls:
        tree.models["intake"] = s.roles["intake"].model
        tree.usage["intake"] = _usage_dict(intake_usage)
        total = tree.usage.setdefault("total", {})
        for k in ("input", "output", "cache_read", "cache_write", "cost", "calls"):
            total[k] = total.get(k, 0) + getattr(intake_usage, k)
        total["unpriced"] = sorted(set(total.get("unpriced", [])) | intake_usage.unpriced)
    return tree, output.save(tree, reports_dir)


def run_plan(toolbox: Toolbox, s: Setup, plan, reports_dir: Path, cache_dir: Path,
             usage: Usage | None = None) -> tuple[Tree, dict[str, Path]]:
    """Run a confirmed plan that ends in a tree or a remedy check."""
    from ..intent.plan import seed
    if plan.check:
        from ..intent import check
        inv = _investigation(toolbox, s, cache_dir)
        print(f"Checking {plan.subject}...", file=sys.stderr, flush=True)
        tree = check.run(inv, plan, toolbox)
        tree.seed = Seed(intent=plan.run_as, root_type="molecule",
                         traits=[t.name for t in plan.traits if t.picked],
                         exposure=[t.name for t in plan.exposure if t.picked])
        return _finish(tree, s, usage, reports_dir)
    return investigate(toolbox, s, plan.root, plan.intake.question, reports_dir, cache_dir,
                       seed(plan, toolbox), usage)


def result_text(tree: Tree, paths: dict[str, Path]) -> str:
    """Short answer for the terminal."""
    total = tree.usage.get("total", {})
    cost = f"${total.get('cost', 0):.2f}" + (" + unknown" if total.get("unpriced") else "")
    c = tree.coverage
    short = re.sub(r"\s*\[(?:n|L)\d+\]", "", bottom_line(tree.report)) if tree.report \
        else "(No report: see tree.html.)"
    lines = [short, "",
             f"Examined {c.get('nodes_examined', 0)} steps and {c.get('genes_examined', 0)} genes "
             f"({c.get('genes_with_variants_on_chip', 0)} with variants on your chip); "
             f"{c.get('levers_researched', 0)} of {c.get('levers', 0)} levers researched. "
             f"Cost {cost}." + (f" Stopped early: {tree.stopped}." if tree.stopped else ""),
             f"Report: {paths['report']}", f"Tree:   {paths['html']} (open in a browser)"]
    if tree.report_issues:
        lines.append("Report checks: " + "; ".join(tree.report_issues))
    return "\n".join(lines)


class ChatInvestigator:
    """The chat agent's `investigate` tool. The first call (confirmed=false) returns the
    framing for the agent to confirm with the person; the second runs it."""

    def __init__(self, toolbox: Toolbox, s: Setup, reports_dir: Path, cache_dir: Path):
        self.toolbox, self.s, self.reports, self.cache = toolbox, s, reports_dir, cache_dir
        self.plans: dict[str, tuple] = {}

    def __call__(self, question: str, confirmed: bool = False,
                 terms: list[str] | None = None) -> str:
        from ..intent.confirm import for_chat
        from ..intent.plan import answer_directly
        if not confirmed or question not in self.plans:
            im = IntakeModel(self.s)
            self.plans[question] = (im.plan(self.toolbox, question), im)
        plan, im = self.plans[question]
        if plan.direct:  # cheap and deterministic: answer now, with the terms used
            if confirmed and (missing := plan.pick(terms or [])):
                return f"Not among the terms found: {', '.join(missing)}.\n\n" + for_chat(plan)
            text = answer_directly(plan, self.toolbox)
            if plan.terms:
                from ..intent.confirm import render
                text += ("\n\nTerms used (starred); to use others, call again with "
                         "confirmed=true and their names:\n" + render(plan))
            return text
        if not confirmed:
            return for_chat(plan)
        if missing := plan.pick(terms or []):
            return f"Not among the terms found: {', '.join(missing)}.\n\n" + for_chat(plan)
        del self.plans[question]
        print(self.s.summary(plan.check), file=sys.stderr, flush=True)
        tree, paths = run_plan(self.toolbox, self.s, plan, self.reports, self.cache, im.usage)
        print(result_text(tree, paths), file=sys.stderr, flush=True)
        return (tree.report or "No report was written.") + \
            f"\n\nFiles: {paths['report']} and {paths['html']}"
