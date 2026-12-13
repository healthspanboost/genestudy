"""Step 1: one small model call turns the question into intents and slots.
The model only labels the question; it never answers it, and nothing here goes to
PubMed. Code resolves every slot against the databases afterwards."""
from __future__ import annotations

from dataclasses import dataclass, field

from ..agent.providers import Provider
from ..investigate.engine import parse_json

INTENTS = ("root_cause", "trait_exposure", "risk_check", "goal", "nutrient_fit",
           "single_remedy", "lab_result", "lookup", "carrier", "out_of_scope")

# What each intent means, for the prompt and for the confirmation screen.
LABELS = {
    "root_cause": "Why do I have this trait or condition?",
    "trait_exposure": "How does something I eat or do interact with a trait?",
    "risk_check": "Am I at risk of this condition?",
    "goal": "How can I improve something?",
    "nutrient_fit": "Does this nutrient or diet suit me?",
    "single_remedy": "Is this one remedy safe or useful for me?",
    "lab_result": "Why is my lab result high or low?",
    "lookup": "What does this SNP or gene mean?",
    "carrier": "Am I a carrier for this condition?",
    "out_of_scope": "Outside what this tool can answer",
}

INTAKE_SYSTEM = """\
You sort a person's question about their own genome into intents. You never answer
the question. Return every intent the question contains, the main one first in
importance (set `main` to its index).

Intents:
- root_cause: why they have a trait, symptom or condition ("why am I lactose intolerant?")
- trait_exposure: how a food, nutrient, drug-free habit or exposure affects a trait
  ("how do I eat ghee without raising ApoB?")
- risk_check: whether their genome raises the risk of a condition
- goal: improving something without a named problem ("improve my sleep")
- nutrient_fit: whether a nutrient or diet suits them ("do I need more folate?", "is keto for me?")
- single_remedy: whether one supplement or remedy is safe or useful for them
- lab_result: a measured lab value they report ("my homocysteine is 14", "my ferritin is low")
- lookup: what one SNP (rsID) or gene means
- carrier: carrier status for an inherited condition
- out_of_scope: prescription drug dosing, a diagnosis, someone else's genome, urgent or
  severe symptoms, or anything not about their own genome and biology

Slots (empty string when absent; never invent a value the question doesn't contain):
- trait: the trait, condition or measurement, in plain words
- exposure: the food, nutrient, habit or substance
- goal, nutrient, remedy, condition, gene_or_rsid: as named
- lab_test, lab_value (number as text), lab_unit, lab_direction ("high", "low" or "")
- search_terms: 1-4 standard biomedical names for the trait or measurement as a
  genetics database would name it, e.g. "apolipoprotein B measurement",
  "low density lipoprotein cholesterol measurement", "lactose intolerance",
  "sleep duration", "chronotype", "homocysteine measurement". For a goal, the
  measurable traits behind it. Empty for lookup and out_of_scope.
- summary: one short line restating what this intent asks, in the person's terms

Also return `clarify`: a short question to ask only if the main intent can't be
worked out at all, else "". And `out_of_scope_reason` when an intent is out_of_scope
(e.g. "prescription drug dosing"), else ""."""

_S = {"type": "string"}


def _obj(props: dict) -> dict:
    return {"type": "object", "properties": props, "required": list(props),
            "additionalProperties": False}


SLOTS = ("trait", "exposure", "goal", "nutrient", "remedy", "condition", "gene_or_rsid",
         "lab_test", "lab_value", "lab_unit", "lab_direction")

INTAKE_SCHEMA = _obj({
    "intents": {"type": "array", "items": _obj({
        "intent": {"type": "string", "enum": list(INTENTS)},
        "summary": _S,
        **{s: _S for s in SLOTS},
        "search_terms": {"type": "array", "items": _S},
    })},
    "main": {"type": "integer"},
    "clarify": _S,
    "out_of_scope_reason": _S,
})


@dataclass
class Intent:
    intent: str
    summary: str = ""
    trait: str = ""
    exposure: str = ""
    goal: str = ""
    nutrient: str = ""
    remedy: str = ""
    condition: str = ""
    gene_or_rsid: str = ""
    lab_test: str = ""
    lab_value: str = ""
    lab_unit: str = ""
    lab_direction: str = ""
    search_terms: list[str] = field(default_factory=list)

    @property
    def label(self) -> str:
        return LABELS.get(self.intent, self.intent)

    def subject(self) -> str:
        """The thing the intent is about, for the root of a tree."""
        return (self.trait or self.condition or self.lab_test or self.goal or self.nutrient
                or self.remedy or self.exposure or self.gene_or_rsid
                or (self.search_terms[0] if self.search_terms else "") or self.summary)


@dataclass
class Intake:
    question: str
    intents: list[Intent]
    main: int = 0
    clarify: str = ""
    out_of_scope_reason: str = ""

    @property
    def primary(self) -> Intent:
        return self.intents[self.main]

    @property
    def others(self) -> list[Intent]:
        return [i for n, i in enumerate(self.intents) if n != self.main]


def parse(question: str, out: dict) -> Intake:
    """Validate the model's answer; anything malformed falls back to a root-cause intent."""
    items = []
    for it in out.get("intents") or []:
        name = it.get("intent")
        if name not in INTENTS:
            continue
        kw = {s: str(it.get(s) or "").strip() for s in SLOTS}
        terms = [t.strip() for t in it.get("search_terms") or [] if t and t.strip()][:4]
        items.append(Intent(name, str(it.get("summary") or "").strip(), **kw,
                            search_terms=terms))
    if not items:
        items = [Intent("root_cause", question, trait=question)]
    main = out.get("main") if isinstance(out.get("main"), int) else 0
    main = main if 0 <= main < len(items) else 0
    return Intake(question, items, main, str(out.get("clarify") or "").strip(),
                  str(out.get("out_of_scope_reason") or "").strip())


def classify(provider: Provider, question: str) -> Intake:
    provider.start(INTAKE_SYSTEM, [], INTAKE_SCHEMA)
    provider.add_user(question)
    step = provider.step()
    if step.stopped:
        raise RuntimeError(step.stopped)
    return parse(question, parse_json(step.text))
