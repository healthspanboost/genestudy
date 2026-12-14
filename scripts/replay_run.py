"""Replay a saved investigation through the current search code, one round at a time.

The recorded model answers stand in for the model, so nothing is sent anywhere and
nothing costs money. Nodes the original run never examined get an empty answer
("NOT IN RECORDING"). Use it to see how the current search would order and decide a
real run.

    python scripts/replay_run.py reports/<run>/tree.html            # all rounds, short
    python scripts/replay_run.py reports/<run>/tree.html --round 2  # one round in detail

tree.html and tree.json contain the person's genotypes: keep them out of the repo."""
from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from genestudy.agent.models import Usage  # noqa: E402
from genestudy.agent.providers import Step  # noqa: E402
from genestudy.investigate import remedies, synthesis  # noqa: E402
from genestudy.investigate.engine import Investigation  # noqa: E402
from genestudy.investigate.tree import Limits, Seed, key  # noqa: E402


def load(path: str) -> dict:
    text = Path(path).read_text(encoding="utf-8")
    if path.endswith(".html"):
        text = re.search(r'id="data">(.*?)</script>', text, re.S).group(1).replace("<\\/", "</")
    return json.loads(text)


def replay(T: dict):
    rec = {key(n["name"]): n for n in T["nodes"].values() if n["usage"]}

    class Box:
        def _caveat(self, s): return s
        def _tables(self): return {"gwas_associations"}
        def search_trait(self, q):
            return T["nodes"][T["root"]]["genome_text"]

    class Model:
        def __init__(self): self.usage = Usage()
        def start(self, *a, **k): pass
        def add_user(self, text): self.node = text.split("Node: ")[1].split(" (")[0]
        def step(self):
            r = rec.get(key(self.node))
            if r is None:
                out = {"facts": [], "genome_evidence": [], "levers": [], "children": [],
                       "assessment": {"affected": "no data", "fixed_in_dna": False,
                                      "reasoning": "NOT IN RECORDING"}}
            else:
                out = {"facts": r["facts"], "genome_evidence": r["genome_evidence"],
                       "levers": r["levers"], "children": r["proposed"],
                       "assessment": {"affected": r["affected"], "fixed_in_dna": r["fixed_in_dna"],
                                      "reasoning": r["reasoning"]}}
            return Step(json.dumps(out))

    rounds: list[dict] = []

    class Inv(Investigation):
        def genome_evidence(self, tree, node):
            r = rec.get(key(node.name))
            if node.depth == 0:
                return tree.seed.genome_text if tree.seed else (r or {}).get("genome_text", "")
            node.genes_with_data = r["genes_with_data"] if r else []
            return r["genome_text"] if r else "(not in recording)"

        def priority(self, tree, node):
            p = super().priority(tree, node)
            if not rounds or rounds[-1]["closed"]:
                rounds.append({"queue": [], "decided": [], "closed": False})
            if node.id not in [n for _, n in rounds[-1]["queue"]]:
                rounds[-1]["queue"].append((p, node.id))
            return p

        def _decide(self, tree, node):
            ok = super()._decide(tree, node)
            rounds[-1]["decided"].append(node.id)
            rounds[-1]["closed"] = True
            return ok

    remedies.research = lambda inv, tree: None
    synthesis.write = lambda inv, tree: None
    seed = Seed(**{k: v for k, v in T["seed"].items() if k in Seed.__dataclass_fields__}) \
        if T.get("seed") else None
    lim = Limits(**{k: v for k, v in T["limits"].items() if k in Limits.__dataclass_fields__})
    tree = Inv(Box(), Model, lim).run(T["condition"], T["question"], seed)
    return tree, rounds


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("file")
    ap.add_argument("--round", type=int, help="show this round in detail")
    a = ap.parse_args()
    tree, rounds = replay(load(a.file))
    N = tree.nodes
    for i, r in enumerate(rounds):
        if a.round is not None and i != a.round:
            continue
        print(f"Round {i}: queue (score, lower first):")
        for p, nid in sorted(r["queue"]):
            print(f"  {p:5.1f}  {nid:5} {N[nid].name[:60]}")
        print("  examined:")
        for nid in r["decided"]:
            n = N[nid]
            print(f"    {nid} {n.name[:50]} -> {n.status}"
                  + (" (NOT IN RECORDING)" if n.reasoning == "NOT IN RECORDING" else ""))
            if a.round is not None:
                print(f"       affected: {n.affected}; {n.reasoning[:300]}")
                for c in n.children:
                    k = N[c]
                    print(f"       child {c} {k.name[:45]}: {k.status} {k.prune_reason}"
                          + (f" = {k.same_as}" if k.same_as else ""))
    print(f"\n{len(rounds)} rounds, {len(N)} nodes.")


if __name__ == "__main__":
    main()
