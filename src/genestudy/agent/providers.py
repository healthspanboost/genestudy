"""LLM provider adapters behind one small interface.

- AnthropicProvider: native Claude API (full tool use, prompt caching, refusal fallbacks).
- OpenAICompatProvider: any OpenAI Chat Completions-compatible endpoint
  (Ollama, LM Studio, OpenRouter, OpenAI, Gemini, Mistral, ...).

Each adapter keeps its own native message history, so nothing is lost in translation.
"""
from __future__ import annotations

import json
import os
from dataclasses import dataclass, field
from typing import Any, Protocol


@dataclass
class ToolCall:
    id: str
    name: str
    args: dict[str, Any]


@dataclass
class Step:
    text: str = ""
    tool_calls: list[ToolCall] = field(default_factory=list)
    stopped: str | None = None  # set when the model can't continue (refusal, length, ...)


class Provider(Protocol):
    name: str

    def start(self, system: str, tools: list[dict]) -> None: ...
    def add_user(self, text: str) -> None: ...
    def step(self) -> Step: ...
    def add_tool_results(self, results: list[tuple[ToolCall, str, bool]]) -> None: ...


class _Logged:
    """Logging shared by the adapters: each API call records only the messages added since
    the previous call (no repeated history), then the full response."""
    log = None  # ApiLog | None, set by the caller
    _logged = 0

    def _log(self, event: str, **data) -> None:
        if self.log:
            self.log.write(event, provider=self.name, model=self.model, **data)

    def _call(self, create, **kwargs):
        self._log("request", messages=self.messages[self._logged:],
                  params={k: v for k, v in kwargs.items()
                          if k not in ("messages", "system", "tools")})
        try:
            resp = create(**kwargs)
        except Exception as e:
            self._log("error", error=f"{type(e).__name__}: {e}")
            raise
        self._log("response", response=resp)
        return resp


# Claude models that accept server-side refusal fallbacks (`fallbacks="default"`).
_FALLBACK_MODELS = ("claude-opus-5-5", "claude-opus-5", "claude-sonnet-5-5",
                    "claude-fable-5-2", "claude-fable-5-1")


class AnthropicProvider(_Logged):
    name = "anthropic"

    def __init__(self, model: str = "claude-opus-5-5", effort: str = "medium",
                 api_key: str | None = None, max_tokens: int = 16000):
        import anthropic  # optional dependency: pip install genestudy[claude]
        self._anthropic = anthropic
        # No key given: the SDK resolves ANTHROPIC_API_KEY or an `ant auth login` profile.
        self.client = anthropic.Anthropic(api_key=api_key) if api_key else anthropic.Anthropic()
        self.model, self.effort, self.max_tokens = model, effort, max_tokens
        self.messages: list[dict] = []

    def start(self, system: str, tools: list[dict]) -> None:
        self.system = system
        self.tools = [{"name": t["name"], "description": t["description"],
                       "input_schema": t["parameters"], "strict": True} for t in tools]
        self._log("start", system=system, tools=self.tools)

    def add_user(self, text: str) -> None:
        self.messages.append({"role": "user", "content": text})

    def step(self) -> Step:
        kwargs: dict[str, Any] = dict(
            model=self.model, max_tokens=self.max_tokens, system=self.system,
            tools=self.tools, messages=self.messages,
            output_config={"effort": self.effort},
            cache_control={"type": "ephemeral"},  # caches the growing conversation prefix
        )
        if self.model in _FALLBACK_MODELS:
            kwargs.update(betas=["server-side-fallback-2026-07-01"], fallbacks="default")
        resp = self._call(self.client.beta.messages.create, **kwargs)
        # Append the full content (thinking/tool_use blocks must be passed back unchanged).
        self.messages.append({"role": "assistant", "content": resp.content})
        self._logged = len(self.messages)  # the response is already logged in full
        text = "".join(b.text for b in resp.content if b.type == "text")
        if resp.stop_reason == "refusal":
            return Step(text, stopped="The model declined to answer this request.")
        if resp.stop_reason == "max_tokens":
            return Step(text, stopped="The answer was cut off (max_tokens reached).")
        calls = [ToolCall(b.id, b.name, dict(b.input)) for b in resp.content if b.type == "tool_use"]
        return Step(text, calls)

    def add_tool_results(self, results: list[tuple[ToolCall, str, bool]]) -> None:
        self.messages.append({"role": "user", "content": [
            {"type": "tool_result", "tool_use_id": c.id, "content": out, "is_error": err}
            for c, out, err in results]})


class OpenAICompatProvider(_Logged):
    name = "openai-compatible"

    def __init__(self, model: str, base_url: str | None = None, api_key: str | None = None,
                 max_tokens: int = 4096):
        from openai import OpenAI  # optional dependency: pip install genestudy[openai]
        # Local servers like Ollama ignore the key but the client requires one.
        key = api_key or os.environ.get("OPENAI_API_KEY") or "not-needed"
        self.client = OpenAI(base_url=base_url, api_key=key)
        self.model, self.max_tokens = model, max_tokens
        self.messages: list[dict] = []

    def start(self, system: str, tools: list[dict]) -> None:
        self.messages = [{"role": "system", "content": system}]
        self.tools = [{"type": "function", "function": {
            "name": t["name"], "description": t["description"], "parameters": t["parameters"]}}
            for t in tools]
        self._log("start", system=system, tools=self.tools)
        self._logged = 1  # system message logged above

    def add_user(self, text: str) -> None:
        self.messages.append({"role": "user", "content": text})

    def step(self) -> Step:
        resp = self._call(self.client.chat.completions.create,
                          model=self.model, messages=self.messages, tools=self.tools,
                          max_tokens=self.max_tokens)
        choice = resp.choices[0]
        msg = choice.message
        entry: dict[str, Any] = {"role": "assistant", "content": msg.content or ""}
        calls = []
        if msg.tool_calls:
            entry["tool_calls"] = [{"id": tc.id, "type": "function", "function": {
                "name": tc.function.name, "arguments": tc.function.arguments}}
                for tc in msg.tool_calls]
            for tc in msg.tool_calls:
                try:
                    args = json.loads(tc.function.arguments or "{}")
                except json.JSONDecodeError:
                    args = {"__invalid_json__": tc.function.arguments}
                calls.append(ToolCall(tc.id, tc.function.name, args))
        self.messages.append(entry)
        self._logged = len(self.messages)
        if choice.finish_reason == "length":
            return Step(msg.content or "", stopped="The answer was cut off (length limit).")
        return Step(msg.content or "", calls)

    def add_tool_results(self, results: list[tuple[ToolCall, str, bool]]) -> None:
        for c, out, err in results:
            self.messages.append({"role": "tool", "tool_call_id": c.id,
                                  "content": ("ERROR: " if err else "") + out})


def from_config(provider: str | None = None, model: str | None = None,
                base_url: str | None = None) -> Provider:
    """Build a provider from arguments, falling back to GENESTUDY_* environment variables."""
    provider = provider or os.environ.get("GENESTUDY_PROVIDER", "anthropic")
    model = model or os.environ.get("GENESTUDY_MODEL")
    base_url = base_url or os.environ.get("GENESTUDY_BASE_URL")
    if provider == "anthropic":
        return AnthropicProvider(model=model or "claude-opus-5-5")
    if provider in ("openai", "openai-compatible", "ollama"):
        if provider == "ollama":
            base_url = base_url or "http://localhost:11434/v1"
        if not model:
            raise ValueError("Set a model (--model or GENESTUDY_MODEL), e.g. llama3.1 for Ollama.")
        return OpenAICompatProvider(model=model, base_url=base_url)
    raise ValueError(f"Unknown provider {provider!r}: use anthropic, openai or ollama.")
