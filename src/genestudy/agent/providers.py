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

    usage: "Usage"

    def start(self, system: str, tools: list[dict], output_schema: dict | None = None) -> None: ...
    def add_user(self, text: str) -> None: ...
    def step(self) -> Step: ...
    def add_tool_results(self, results: list[tuple[ToolCall, str, bool]]) -> None: ...


class _Logged:
    """Logging shared by the adapters: each API call records only the messages added since
    the previous call (no repeated history), then the full response."""
    log = None  # ApiLog | None, set by the caller
    _logged = 0
    local = False  # True when the model runs on the user's machine (no charge)

    def _record(self, model: str, input: int, output: int, cache_read: int = 0,
                cache_write: int = 0) -> None:
        if not hasattr(self, "usage"):
            from .models import Usage
            self.usage = Usage()
        self.usage.add(model, input, output, cache_read, cache_write, local=self.local)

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

    def start(self, system: str, tools: list[dict], output_schema: dict | None = None) -> None:
        """`output_schema`: JSON schema the final answer must follow (structured output)."""
        self.system = system
        self.output_schema = output_schema
        self.tools = [{"name": t["name"], "description": t["description"],
                       "input_schema": t["parameters"], "strict": True} for t in tools]
        self._log("start", system=system, tools=self.tools)

    def add_user(self, text: str) -> None:
        self.messages.append({"role": "user", "content": text})

    def step(self) -> Step:
        kwargs: dict[str, Any] = dict(
            model=self.model, max_tokens=self.max_tokens, system=self.system,
            tools=self.tools, messages=self.messages,
            output_config={"effort": self.effort, **(
                {"format": {"type": "json_schema", "schema": self.output_schema}}
                if self.output_schema else {})},
            cache_control={"type": "ephemeral"},  # caches the growing conversation prefix
        )
        if self.model in _FALLBACK_MODELS:
            kwargs.update(betas=["server-side-fallback-2026-07-01"], fallbacks="default")
        if not self.tools:
            kwargs.pop("tools")
        resp = self._call(self.client.beta.messages.create, **kwargs)
        u = getattr(resp, "usage", None)
        if u is not None:
            # Price by the model that actually answered (a refusal fallback may switch it).
            self._record(getattr(resp, "model", None) or self.model,
                         u.input_tokens or 0, u.output_tokens or 0,
                         getattr(u, "cache_read_input_tokens", 0) or 0,
                         getattr(u, "cache_creation_input_tokens", 0) or 0)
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

    def start(self, system: str, tools: list[dict], output_schema: dict | None = None) -> None:
        self.output_schema = output_schema
        self.messages = [{"role": "system", "content": system}]
        self.tools = [{"type": "function", "function": {
            "name": t["name"], "description": t["description"], "parameters": t["parameters"]}}
            for t in tools]
        self._log("start", system=system, tools=self.tools)
        self._logged = 1  # system message logged above

    def add_user(self, text: str) -> None:
        self.messages.append({"role": "user", "content": text})

    def step(self) -> Step:
        kwargs = dict(model=self.model, messages=self.messages, max_tokens=self.max_tokens)
        if self.tools:
            kwargs["tools"] = self.tools
        if self.output_schema:
            kwargs["response_format"] = {"type": "json_schema", "json_schema": {
                "name": "result", "schema": self.output_schema, "strict": True}}
        resp = self._call(self.client.chat.completions.create, **kwargs)
        if u := getattr(resp, "usage", None):
            details = getattr(u, "prompt_tokens_details", None)
            cached = (getattr(details, "cached_tokens", 0) or 0) if details else 0
            self._record(self.model, (u.prompt_tokens or 0) - cached,
                         u.completion_tokens or 0, cached)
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


def build(spec, log=None) -> Provider:
    """Provider for a models.ModelSpec."""
    if spec.provider == "anthropic":
        p: Provider = AnthropicProvider(model=spec.model)
    elif spec.provider in ("openai", "ollama"):
        p = OpenAICompatProvider(model=spec.model, base_url=spec.base_url)
        p.local = spec.local
    else:
        raise ValueError(f"Unknown provider {spec.provider!r}: use anthropic, openai or ollama.")
    p.log = log
    return p


def chat_override(provider: str | None = None, model: str | None = None,
                  base_url: str | None = None):
    """The legacy --provider/--model/--base-url flags, as a ModelSpec for the chat role
    (None when none are given)."""
    from .models import ModelSpec
    provider = provider or os.environ.get("GENESTUDY_PROVIDER")
    model = model or os.environ.get("GENESTUDY_MODEL")
    base_url = base_url or os.environ.get("GENESTUDY_BASE_URL")
    if not (provider or model or base_url):
        return None
    provider = {"openai-compatible": "openai"}.get(provider or "anthropic", provider or "anthropic")
    if provider == "anthropic":
        return ModelSpec("anthropic", model or "claude-opus-5-5")
    if provider in ("openai", "ollama"):
        if provider == "ollama":
            base_url = base_url or "http://localhost:11434/v1"
        if not model:
            raise ValueError("Set a model (--model or GENESTUDY_MODEL), e.g. llama3.1 for Ollama.")
        return ModelSpec(provider, model, base_url)
    raise ValueError(f"Unknown provider {provider!r}: use anthropic, openai or ollama.")


def from_config(provider: str | None = None, model: str | None = None,
                base_url: str | None = None) -> Provider:
    """Kept for compatibility: a chat provider from flags, defaulting to the preset's chat model."""
    from .models import resolve
    return build(resolve(chat_override=chat_override(provider, model, base_url))[1]["chat"])
