"""Which model handles which job, what it costs, and where the data goes.

Roles: chat (interactive questions), intake (sorting a question into intents), node /
intervention / synthesis (the root-cause investigation; see docs/investigate-design.md). A preset picks a model per role; a
config file can override any role.
"""
from __future__ import annotations

import os
import tomllib
from dataclasses import dataclass, field
from pathlib import Path
from urllib.parse import urlparse

ROLES = ("chat", "intake", "node", "intervention", "synthesis")


@dataclass(frozen=True)
class ModelSpec:
    provider: str                 # anthropic | openai | ollama
    model: str
    base_url: str | None = None

    def destination(self) -> str:
        """Where requests (questions and tool results) are sent, in plain words."""
        if self.provider == "anthropic":
            return "Anthropic (cloud)"
        if self.provider == "ollama":
            host = urlparse(self.base_url or "http://localhost:11434").hostname
            return "your machine (Ollama)" if host in ("localhost", "127.0.0.1",
                                                       "host.docker.internal") else f"{host} (Ollama)"
        host = urlparse(self.base_url).hostname if self.base_url else "api.openai.com"
        return f"{host} (cloud)" if host not in ("localhost", "127.0.0.1") else "your machine"

    @property
    def local(self) -> bool:
        return self.destination().startswith("your machine")


CLAUDE = lambda m: ModelSpec("anthropic", m)  # noqa: E731
LOCAL_MODEL = os.environ.get("GENESTUDY_LOCAL_MODEL", "llama3.1")

PRESETS: dict[str, dict[str, ModelSpec]] = {
    "best": {r: CLAUDE("claude-opus-5-5") for r in ROLES},
    "balanced": {"chat": CLAUDE("claude-sonnet-5-5"), "intake": CLAUDE("claude-sonnet-5-5"),
                 "node": CLAUDE("claude-haiku-5-5"),
                 "intervention": CLAUDE("claude-sonnet-5-5"),
                 "synthesis": CLAUDE("claude-sonnet-5-5")},
    "budget": {r: CLAUDE("claude-haiku-5-5") for r in ROLES},
    "local": {r: ModelSpec("ollama", LOCAL_MODEL, "http://localhost:11434/v1") for r in ROLES},
}
DEFAULT_PRESET = "balanced"

# USD per million tokens: input, output, cache read, cache write (5-minute cache).
# Anthropic first-party list prices as of 2026-11. Check https://claude.com/pricing.
PRICES_AS_OF = "2026-11"
PRICES: dict[str, tuple[float, float, float, float]] = {
    "claude-opus-5-5": (4.00, 20.00, 0.20, 5.00),
    "claude-sonnet-5-5": (2.00, 10.00, 0.10, 2.50),
    "claude-haiku-5-5": (0.10, 0.50, 0.01, 0.125),
}
# Haiku 5.5 charges more for prompts over 100K tokens.
LONG_PROMPT = {"claude-haiku-5-5": (100_000, (0.50, 2.50, 0.05, 0.625))}


def price_of(model: str, prompt_tokens: int = 0) -> tuple[float, float, float, float] | None:
    if model in LONG_PROMPT and prompt_tokens > LONG_PROMPT[model][0]:
        return LONG_PROMPT[model][1]
    return PRICES.get(model)


@dataclass
class Usage:
    """Token and cost totals. `unpriced` counts calls to models with no known price."""
    input: int = 0
    output: int = 0
    cache_read: int = 0
    cache_write: int = 0
    cost: float = 0.0
    calls: int = 0
    unpriced: set[str] = field(default_factory=set)

    def add(self, model: str, input: int, output: int, cache_read: int = 0,
            cache_write: int = 0, local: bool = False) -> None:
        self.input += input
        self.output += output
        self.cache_read += cache_read
        self.cache_write += cache_write
        self.calls += 1
        if local:
            return  # runs on the user's machine: no charge
        p = price_of(model, input + cache_read + cache_write)
        if p is None:
            self.unpriced.add(model)
            return
        self.cost += (input * p[0] + output * p[1] + cache_read * p[2] + cache_write * p[3]) / 1e6

    def __iadd__(self, other: "Usage") -> "Usage":
        for f in ("input", "output", "cache_read", "cache_write", "cost", "calls"):
            setattr(self, f, getattr(self, f) + getattr(other, f))
        self.unpriced |= other.unpriced
        return self

    def summary(self) -> str:
        tokens = f"{self.input + self.cache_read + self.cache_write:,} in / {self.output:,} out"
        cost = f"${self.cost:.3f}" if self.cost or not self.unpriced else "cost unknown"
        if self.unpriced and self.cost:
            cost += " + unknown"
        return f"{cost} ({tokens})"


# Rough token use per chat question with tool calls, for the upfront estimate.
CHAT_TOKENS = ((8_000, 500), (30_000, 3_000))


def estimate(spec: ModelSpec, tokens=CHAT_TOKENS) -> str:
    if spec.local:
        return "free"
    p = PRICES.get(spec.model)
    if not p:
        return "unknown"
    lo, hi = ((i * p[0] + o * p[1]) / 1e6 for i, o in tokens)
    money = lambda x: f"{x:.3f}" if x < 0.01 else f"{x:.2f}"  # noqa: E731
    return f"~${money(lo)}-{money(hi)} per question"


# Rough tokens (input, output) per call of each investigation step: low and high.
STEP_TOKENS = {"node": ((12_000, 1_500), (40_000, 4_000)),
               "intervention": ((40_000, 3_000), (120_000, 8_000)),
               "synthesis": ((15_000, 2_500), (40_000, 6_000))}


def estimate_investigation(roles: dict[str, ModelSpec], nodes: int, levers: int,
                           ceiling: float | None = None, synthesis: bool = True) -> str:
    """Cost range for one investigation. Low: a third of the node limit and half the
    levers at low token use; high: every limit reached at high token use."""
    roles = {r: roles[r] for r in STEP_TOKENS}
    if all(s.local for s in roles.values()):
        return "free (runs on your machine)"
    if any(not s.local and s.model not in PRICES for s in roles.values()):
        return "unknown (a model has no known price)"
    counts = {"node": (max(1, nodes // 3) if nodes else 0, nodes),
              "intervention": (max(1 if levers == 1 else 0, levers // 2), levers),
              "synthesis": (1, 1) if synthesis else (0, 0)}
    lo = hi = 0.0
    for role, s in roles.items():
        if s.local:
            continue
        p = PRICES[s.model]
        (li, lo_out), (hi_in, hi_out) = STEP_TOKENS[role]
        lo += counts[role][0] * (li * p[0] + lo_out * p[1]) / 1e6
        hi += counts[role][1] * (hi_in * p[0] + hi_out * p[1]) / 1e6
    out = f"~${lo:.2f}-{min(hi, ceiling) if ceiling else hi:.2f}"
    return out + (f" (stops at ${ceiling:.2f})" if ceiling else "")


def config_path(explicit: str | None = None) -> Path | None:
    for p in (explicit, os.environ.get("GENESTUDY_CONFIG"), "genestudy.toml"):
        if p and Path(p).exists():
            return Path(p)
    if explicit:
        raise FileNotFoundError(f"Config file not found: {explicit}")
    return None


def resolve(preset: str | None = None, config: str | None = None,
            chat_override: ModelSpec | None = None) -> tuple[str, dict[str, ModelSpec]]:
    """Model per role. Order: preset (CLI > config > env > default), then per-role
    overrides from the config file, then the legacy --provider/--model flags for chat."""
    cfg: dict = {}
    if path := config_path(config):
        with open(path, "rb") as f:
            cfg = tomllib.load(f)
    name = preset or cfg.get("preset") or os.environ.get("GENESTUDY_PRESET") or DEFAULT_PRESET
    if name not in PRESETS:
        raise ValueError(f"Unknown preset {name!r}: choose one of {', '.join(PRESETS)}.")
    roles = dict(PRESETS[name])
    for role, over in (cfg.get("models") or {}).items():
        if role not in ROLES:
            raise ValueError(f"Unknown role {role!r} in config: use {', '.join(ROLES)}.")
        base = roles[role]
        prov = over.get("provider", base.provider)
        url = over.get("base_url", base.base_url if prov == base.provider else None)
        if prov == "ollama" and not url:
            url = "http://localhost:11434/v1"
        roles[role] = ModelSpec(prov, over.get("model", base.model), url)
    if chat_override:
        roles["chat"] = chat_override
    return name, roles


def describe(preset: str, roles: dict[str, ModelSpec], used: tuple[str, ...] = ROLES) -> str:
    """The upfront summary: model, destination and estimate per role."""
    lines = [f"Models (preset: {preset}):"]
    for r in used:
        s = roles[r]
        est = f", {estimate(s)}" if r == "chat" else ""
        lines.append(f"  {r:<12} {s.model:<20} -> {s.destination()}{est}")
    clouds = sorted({roles[r].destination() for r in used if not roles[r].local})
    lines.append("Sent: your questions and the rows tools return. Never your genome file."
                 + (f" Recipients: {', '.join(clouds)}." if clouds else " Nothing leaves your machine."))
    return "\n".join(lines)
