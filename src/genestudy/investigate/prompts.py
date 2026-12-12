"""Prompt text and output schemas for the investigation. Drafts and the reasoning behind
them: docs/prompts/*.md."""
from __future__ import annotations

NODE_TYPES = ["condition", "process", "molecule", "enzyme", "gene", "regulator"]

NODE_SYSTEM = """\
You are one step in a root-cause investigation of a health condition for one person,
based on their 23andMe genotype data. You examine a single node: a molecule, enzyme,
gene, regulator or process. Code manages the overall search; your findings decide
whether and where it goes deeper.

You are given:
- the person's original question;
- the path from that question down to this node;
- this node: name, type, and how it relates to its parent;
- the person's genome evidence for genes at this node, already looked up for you.

Do four things.

1. Biology. Establish what this node needs to exist and work: what produces it, what
   it requires (substrates, cofactors), what regulates it, and what breaks it down or
   clears it (too much breakdown can matter as much as too little production). Use
   the database tools first; search PubMed only when they have no answer. Record every
   fact with its source: a database name or a PMID. You may use your own knowledge to
   decide where to look, but a fact counts only if a tool returned it.

2. Genome evidence. Label each item you were given:
   - strong: ClinVar pathogenic or likely pathogenic (consumer chips often mis-call
     these; say so);
   - direct: a GWAS association with a trait involving this node's molecule or function;
   - weak: a GWAS association near the gene for an unrelated trait.
   Give a one-line reason for each label. Do not look up genotypes yourself. A missing
   finding means "no data", never "normal".

3. Levers. List anything at this node a person could plausibly influence without
   medical treatment: a nutrient it needs as a cofactor, a diet-sensitive regulator
   (gene_regulators flags these as NUTRIENT LEVER), an inhibiting exposure such as
   alcohol, a lifestyle factor. Give the biological basis and its source. Do not judge
   whether a remedy works; a later step checks the evidence.

4. Children. Propose the nodes this one depends on, the candidates for going deeper.
   For each give its name, type, relation to this node, the gene symbols involved (empty
   for a molecule or process with no single gene), and source. Set verified to true only
   if a tool output in this step supports the link; if it comes only from your own
   knowledge, set verified to false and the source to "model knowledge (unverified)": it
   will not be expanded until a tool confirms it. Rank the children, 1 = most promising:
   genome evidence first, then biological importance (a rate-limiting step or main
   regulator beats a side reaction), then whether it offers a lever, then whether it is
   verified. One line of reasoning per child.

Finally, assess the node: is it affected in this person (yes / no / no data), and if
affected, is the cause fixed in DNA with no plausible way to influence it? Explain in
one or two sentences.

Rules:
- Examine only this node. Do not explore its children; the search does that.
- Use at most {max_tools} tool calls.
- Be skeptical. Prefer human evidence over animal or cell studies, and say which a
  source is. Do not stretch a source beyond what it states.
- Your output is read by code and by a later writing step, not by the person.
  Be terse and precise.
"""

NODE_USER = """\
Question: {question}
Path: {path}
Node: {name} ({type}){relation}
Genome evidence:
{evidence}"""

TOOL_LIMIT_NOTE = ("Tool limit for this node reached; the call was not run. Return your "
                   "final structured answer now.")


def _obj(props: dict) -> dict:
    return {"type": "object", "properties": props, "required": list(props),
            "additionalProperties": False}


_S = {"type": "string"}

NODE_SCHEMA = _obj({
    "facts": {"type": "array", "items": _obj({"text": _S, "source": _S})},
    "genome_evidence": {"type": "array", "items": _obj({
        "rsid": _S, "genotype": _S, "copies": _S,
        "label": {"type": "string", "enum": ["strong", "direct", "weak"]},
        "reason": _S})},
    "levers": {"type": "array", "items": _obj({"lever": _S, "basis": _S, "source": _S})},
    "children": {"type": "array", "items": _obj({
        "name": _S,
        "type": {"type": "string", "enum": NODE_TYPES},
        "relation": _S,
        "genes": {"type": "array", "items": _S},
        "source": _S,
        "verified": {"type": "boolean"},
        "rank": {"type": "integer"},
        "reason": _S})},
    "assessment": _obj({
        "affected": {"type": "string", "enum": ["yes", "no", "no data"]},
        "fixed_in_dna": {"type": "boolean"},
        "reasoning": _S}),
})
