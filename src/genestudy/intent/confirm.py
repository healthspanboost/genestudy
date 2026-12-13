"""Step 4: show how the question was understood and which database terms were found,
before anything long or costly runs. Enter starts; numbers choose terms; any other
text corrects the question."""
from __future__ import annotations

import re
from typing import Callable

from .plan import Plan

HELP = ("Enter to start; numbers to choose terms (e.g. 1,3); type a correction to "
        "re-read the question; q to quit.")


def render(plan: Plan) -> str:
    i = plan.intent
    lines = [f"Question: {plan.intake.question}",
             f"Understood as: {i.label}" + (f"  ({i.summary})" if i.summary else "")]
    if plan.check:
        lines.append(f"Checking: {plan.subject} (your variants at the genes that process it, "
                     "then research on it)")
    elif not plan.direct:
        lines.append(f"Investigating: {plan.root}")
    n = 0
    for title, terms in (("Level traits (GWAS Catalog)" if plan.check else
                          "Traits (GWAS Catalog)", plan.traits),
                         ("Conditions (ClinVar)", plan.conditions),
                         ("Exposure (metabolism and nutrient sensors)", plan.exposure)):
        if not terms:
            continue
        lines.append(f"{title}:")
        for t in terms:
            n += 1
            note = f"  [{t.query}]" if t.query.startswith("suggested") else ""
            lines.append(f"  [{n}]{'*' if t.picked else ' '} {t.line()}{note}")
    if n:
        lines.append("  (* = used)")
    if plan.lab:
        lines.append(f"Measured: {plan.lab.line()}")
    lines += [f"Note: {x}" for x in plan.notes]
    if others := plan.intake.others:
        lines.append("Also asked (offered after this run): "
                     + "; ".join(f"{o.label} ({o.summary or o.subject()})" for o in others))
    return "\n".join(lines)


def _numbers(text: str, n: int) -> list[int] | None:
    if not re.fullmatch(r"[\d,\s]+", text):
        return None
    nums = [int(x) for x in re.findall(r"\d+", text)]
    return nums if nums and all(1 <= x <= n for x in nums) else None


def confirm(plan: Plan, ask: Callable[[str], str] = input,
            out: Callable[[str], None] = print) -> tuple[str, str]:
    """("start", ""), ("correct", text) or ("quit", "")."""
    out(render(plan))
    while True:
        out(HELP)
        try:
            reply = ask("> ").strip()
        except (EOFError, KeyboardInterrupt):
            return "quit", ""
        if not reply:
            if plan.terms and not any(t.picked for t in plan.terms):
                out("No terms chosen: pick at least one, or type a correction.")
                continue
            return "start", ""
        if reply.lower() in ("q", "quit", "exit"):
            return "quit", ""
        if (nums := _numbers(reply, len(plan.terms))) is not None:
            plan.pick_numbers(nums)
            out(render(plan))
            continue
        if re.fullmatch(r"[\d,\s]+", reply):
            out(f"Choose numbers between 1 and {len(plan.terms)}.")
            continue
        return "correct", reply


def for_chat(plan: Plan) -> str:
    """The framing for the chat agent to confirm with the person."""
    return (render(plan) + "\n\nShow the person this framing (in your own words, terms "
            "by name) and ask them to confirm or choose terms. Then call investigate again "
            "with confirmed=true and `terms` set to the exact names they chose ([] keeps the "
            "starred ones).")
