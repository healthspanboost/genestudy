"""Set up and run one investigation: models, PubMed, the upfront summary, progress
lines and output files. Used by `genestudy investigate` and by chat."""
from __future__ import annotations

import re
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Callable

from ..agent import models
from ..agent.models import ModelSpec
from ..agent.providers import build
from ..agent.tools import Toolbox
from ..pubmed import PubMed, PubMedTools
from . import output
from .engine import Investigation
from .synthesis import bottom_line
from .tree import Lever, Limits, Node, Tree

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

    def summary(self) -> str:
        lines = [f"Models (preset: {self.preset}):"]
        for r in STEPS:
            s = self.roles[r]
            lines.append(f"  {r:<12} {s.model:<20} -> {s.destination()}")
        clouds = sorted({self.roles[r].destination() for r in STEPS if not self.roles[r].local})
        l = self.limits
        lines += [
            f"Limits: depth {l.depth}, {l.nodes} nodes, {l.breadth} per node, {l.levers} levers"
            + (f", cost ceiling ${l.max_cost:.2f}" if l.max_cost is not None else ""),
            "Estimated cost: " + models.estimate_investigation(
                self.roles, l.nodes, l.levers, l.max_cost),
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


def investigate(toolbox: Toolbox, s: Setup, condition: str, question: str | None,
                reports_dir: Path, cache_dir: Path) -> tuple[Tree, dict[str, Path]]:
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
    print(f"Investigating root causes of {condition}...", file=sys.stderr, flush=True)
    tree = inv.run(condition, question)
    return tree, output.save(tree, reports_dir)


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
