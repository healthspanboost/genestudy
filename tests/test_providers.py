"""Adapter translation tests with stand-in SDK clients (no network)."""
from types import SimpleNamespace as NS

import pytest

from genestudy.agent.providers import AnthropicProvider, OpenAICompatProvider, ToolCall
from genestudy.agent.tools import SPECS


class Recorder:
    def __init__(self, response):
        self.response, self.calls = response, []

    def create(self, **kw):
        self.calls.append(kw)
        return self.response


def test_anthropic_adapter():
    pytest.importorskip("anthropic")
    resp = NS(stop_reason="tool_use", content=[
        NS(type="thinking", thinking=""),
        NS(type="text", text="Checking."),
        NS(type="tool_use", id="tu1", name="lookup_snp", input={"rsid": "rs1"}),
    ])
    p = AnthropicProvider(api_key="test")
    rec = Recorder(resp)
    p.client = NS(beta=NS(messages=rec))
    p.start("sys", SPECS)
    p.add_user("hi")
    step = p.step()
    assert step.text == "Checking." and step.tool_calls == [ToolCall("tu1", "lookup_snp", {"rsid": "rs1"})]
    kw = rec.calls[0]
    assert kw["model"] == "claude-opus-5-5" and kw["fallbacks"] == "default"
    assert kw["tools"][0]["strict"] is True and "input_schema" in kw["tools"][0]
    assert "thinking" not in kw and "temperature" not in kw
    assert p.messages[-1]["content"] is resp.content  # full content passed back
    p.add_tool_results([(step.tool_calls[0], "rows", False)])
    assert p.messages[-1]["content"][0]["tool_use_id"] == "tu1"

    rec.response = NS(stop_reason="refusal", content=[])
    assert p.step().stopped


def test_openai_adapter():
    pytest.importorskip("openai")
    tc = NS(id="c1", function=NS(name="search_trait", arguments='{"query": "caffeine"}'))
    resp = NS(choices=[NS(finish_reason="tool_calls", message=NS(content=None, tool_calls=[tc]))])
    p = OpenAICompatProvider(model="llama3.1", base_url="http://localhost:11434/v1")
    rec = Recorder(resp)
    p.client = NS(chat=NS(completions=rec))
    p.start("sys", SPECS)
    p.add_user("hi")
    step = p.step()
    assert step.tool_calls == [ToolCall("c1", "search_trait", {"query": "caffeine"})]
    assert rec.calls[0]["tools"][0]["type"] == "function"
    assert p.messages[0] == {"role": "system", "content": "sys"}
    p.add_tool_results([(step.tool_calls[0], "rows", False)])
    assert p.messages[-1] == {"role": "tool", "tool_call_id": "c1", "content": "rows"}

    bad = NS(id="c2", function=NS(name="lookup_snp", arguments="{not json"))
    rec.response = NS(choices=[NS(finish_reason="tool_calls", message=NS(content="", tool_calls=[bad]))])
    assert "__invalid_json__" in p.step().tool_calls[0].args


def test_api_log(tmp_path):
    pytest.importorskip("anthropic")
    import json
    from genestudy.agent.log import ApiLog

    p = AnthropicProvider(api_key="test")
    p.log = ApiLog(tmp_path / "logs" / "api.jsonl")
    resp1 = NS(stop_reason="tool_use", content=[
        NS(type="tool_use", id="tu1", name="lookup_snp", input={"rsid": "rs1"})])
    rec = Recorder(resp1)
    p.client = NS(beta=NS(messages=rec))
    p.start("sys", SPECS)
    p.add_user("question 1")
    step = p.step()
    p.add_tool_results([(step.tool_calls[0], "tool rows", False)])
    rec.response = NS(stop_reason="end_turn", content=[NS(type="text", text="answer")])
    p.step()

    def boom(**kw):
        raise RuntimeError("network down")
    p.client = NS(beta=NS(messages=NS(create=boom)))
    p.add_user("question 2")
    with pytest.raises(RuntimeError):
        p.step()

    lines = [json.loads(l) for l in (tmp_path / "logs" / "api.jsonl").read_text().splitlines()]
    assert [l["event"] for l in lines] == ["start", "request", "response", "request", "response",
                                           "request", "error"]
    assert len({l["session"] for l in lines}) == 1
    assert lines[0]["system"] == "sys" and lines[0]["model"] == "claude-opus-5-5"
    # each request carries only new messages: no repeated history
    assert lines[1]["messages"] == [{"role": "user", "content": "question 1"}]
    assert lines[3]["messages"][0]["content"][0]["content"] == "tool rows"
    assert len(lines[3]["messages"]) == 1
    assert lines[5]["messages"] == [{"role": "user", "content": "question 2"}]
    assert "network down" in lines[6]["error"]
    assert lines[1]["params"]["output_config"] == {"effort": "medium"}
