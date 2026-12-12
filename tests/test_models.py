from types import SimpleNamespace as NS

import pytest

from genestudy.agent import models
from genestudy.agent.models import ModelSpec, Usage


def test_presets_cover_every_role():
    for name, roles in models.PRESETS.items():
        assert set(roles) == set(models.ROLES), name
    _, r = models.resolve("balanced")
    assert r["node"].model == "claude-haiku-5-5"
    assert r["intervention"].model == r["synthesis"].model == "claude-sonnet-5-5"


def test_config_overrides_and_precedence(tmp_path, monkeypatch):
    monkeypatch.delenv("GENESTUDY_PRESET", raising=False)
    cfg = tmp_path / "g.toml"
    cfg.write_text('preset = "budget"\n[models.synthesis]\nmodel = "claude-opus-5-5"\n'
                   '[models.node]\nprovider = "ollama"\nmodel = "qwen3"\n')
    name, r = models.resolve(config=str(cfg))
    assert name == "budget"
    assert r["synthesis"] == ModelSpec("anthropic", "claude-opus-5-5")
    assert r["node"] == ModelSpec("ollama", "qwen3", "http://localhost:11434/v1")
    assert r["chat"].model == "claude-haiku-5-5"
    name, _ = models.resolve("best", str(cfg))          # CLI preset beats config
    assert name == "best"
    over = ModelSpec("anthropic", "claude-opus-5-5")
    assert models.resolve(chat_override=over)[1]["chat"] == over


def test_bad_config(tmp_path):
    with pytest.raises(ValueError):
        models.resolve("nope")
    cfg = tmp_path / "g.toml"
    cfg.write_text("[models.writer]\nmodel = 'x'\n")
    with pytest.raises(ValueError):
        models.resolve(config=str(cfg))
    with pytest.raises(FileNotFoundError):
        models.resolve(config=str(tmp_path / "missing.toml"))


def test_usage_cost():
    u = Usage()
    u.add("claude-sonnet-5-5", 1_000_000, 100_000, cache_read=1_000_000)
    assert u.cost == pytest.approx(2.00 + 1.00 + 0.10)
    u.add("claude-haiku-5-5", 200_000, 0)            # long-prompt rate
    assert u.cost == pytest.approx(3.10 + 0.10)
    u.add("llama3.1", 5000, 500, local=True)          # free
    assert u.calls == 3 and not u.unpriced
    u.add("mystery-model", 10, 10)
    assert u.unpriced == {"mystery-model"} and "unknown" in u.summary()


def test_destinations():
    assert ModelSpec("anthropic", "x").destination() == "Anthropic (cloud)"
    assert ModelSpec("ollama", "x", "http://host.docker.internal:11434/v1").local
    assert not ModelSpec("openai", "x", "https://openrouter.ai/api/v1").local
    text = models.describe(*models.resolve("local"))
    assert "Nothing leaves your machine" in text and "free" in text


def test_provider_records_usage_and_structured_output():
    pytest.importorskip("anthropic")
    from genestudy.agent.providers import AnthropicProvider
    calls = []
    resp = NS(stop_reason="end_turn", model="claude-sonnet-5-5",
              content=[NS(type="text", text='{"a": 1}')],
              usage=NS(input_tokens=1000, output_tokens=100, cache_read_input_tokens=0,
                       cache_creation_input_tokens=0))
    p = AnthropicProvider(model="claude-opus-5-5", api_key="t")
    p.client = NS(beta=NS(messages=NS(create=lambda **kw: calls.append(kw) or resp)))
    schema = {"type": "object", "properties": {"a": {"type": "integer"}},
              "required": ["a"], "additionalProperties": False}
    p.start("sys", [], output_schema=schema)
    p.add_user("q")
    assert p.step().text == '{"a": 1}'
    assert calls[0]["output_config"]["format"]["schema"] == schema
    assert "tools" not in calls[0]
    # priced by the model that answered (fallback), not the one requested
    assert p.usage.cost == pytest.approx((1000 * 2 + 100 * 10) / 1e6)
