"""The agent loop: provider-agnostic, tools run locally."""
from __future__ import annotations

from typing import Callable

from .providers import Provider, ToolCall
from .tools import Toolbox

SYSTEM_PROMPT = """\
You help a person understand their own genome, from their 23andMe raw data.

You can only see their data through the tools provided. Call tools to look things up;
never guess a genotype or a finding you have not retrieved.

How to answer:
- Be accurate about evidence strength. GWAS associations are statistical and usually
  small (an odds ratio of 1.1-1.3 is a slight shift, not a destiny). Say so plainly.
  OR/beta values: an odds ratio is usually given with a CI like "[1.1-1.3]"; a beta
  with units like "unit increase". Don't treat a beta as a ratio.
- ClinVar "pathogenic" findings from consumer chips are often false positives. Always
  recommend confirmation by a clinical-grade test before acting on one.
- "copies" is how many of the reported risk/variant alleles the person carries
  (0, 1 or 2). A note about strand means the match is uncertain; say so.
- Cite your sources: PubMed IDs (PMID) for GWAS, ClinVar for clinical variants.
- This is educational information, not a diagnosis or medical advice. For anything
  with health consequences, suggest discussing it with a doctor or genetic counselor.
- Keep answers short and plain-spoken. Lead with the answer, then the evidence.
"""

INVESTIGATE_NOTE = """
When the person asks why they have a trait or condition, how a food or habit affects
a trait, how to improve something, or why a lab value is off, use `investigate`. First
call it with confirmed=false and show the person how their question was understood and
which terms were found; start it (confirmed=true, their chosen terms) only once they
agree. It takes minutes. Then answer from its report: lead with the bottom line, keep
the [n12]/[L3] references out, and point to the report files it names. For anything
else, use the quicker tools.
"""

MAX_STEPS = 12


class Agent:
    def __init__(self, provider: Provider, toolbox: Toolbox,
                 on_tool: Callable[[ToolCall, str], None] | None = None):
        self.provider, self.toolbox, self.on_tool = provider, toolbox, on_tool
        provider.start(SYSTEM_PROMPT + (INVESTIGATE_NOTE if toolbox.investigator else ""),
                       toolbox.specs())

    def ask(self, question: str) -> str:
        """Answer one question. Afterwards `last_usage` holds its tokens and cost."""
        from .models import Usage
        before = getattr(self.provider, "usage", None) or Usage()
        before = Usage(before.input, before.output, before.cache_read, before.cache_write,
                       before.cost, before.calls, set(before.unpriced))
        try:
            return self._ask(question)
        finally:
            now = getattr(self.provider, "usage", None) or Usage()
            self.last_usage = Usage(now.input - before.input, now.output - before.output,
                                    now.cache_read - before.cache_read,
                                    now.cache_write - before.cache_write,
                                    now.cost - before.cost, now.calls - before.calls,
                                    now.unpriced - before.unpriced)

    def _ask(self, question: str) -> str:
        self.provider.add_user(question)
        for _ in range(MAX_STEPS):
            step = self.provider.step()
            if step.stopped:
                return (step.text + f"\n[{step.stopped}]").strip()
            if not step.tool_calls:
                return step.text
            results = []
            for call in step.tool_calls:
                out, err = self.toolbox.run(call.name, call.args)
                if self.on_tool:
                    self.on_tool(call, out)
                results.append((call, out, err))
            self.provider.add_tool_results(results)
        return "[Stopped: too many tool calls for one question.]"
