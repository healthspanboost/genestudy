"""Write an investigation's outputs: report.md, tree.json and an offline tree.html."""
from __future__ import annotations

import json
import re
from datetime import datetime
from pathlib import Path

from .tree import Tree

_REF = re.compile(r"\[((?:n|L)\d+)\]")


def slug(text: str, n: int = 40) -> str:
    return re.sub(r"[^a-z0-9]+", "-", text.lower()).strip("-")[:n].rstrip("-") or "question"


def folder(base: str | Path, tree: Tree) -> Path:
    """reports/<date-time>-<condition>/; a new folder per run, never overwritten."""
    stamp = datetime.now().strftime("%Y-%m-%d-%H%M%S")
    name = f"{stamp}-{slug(tree.condition)}"
    for i in range(1, 100):
        out = Path(base) / (name if i == 1 else f"{name}-{i}")
        try:
            out.mkdir(parents=True, exist_ok=False)
            return out
        except FileExistsError:
            continue
    raise FileExistsError(f"too many runs named {name}")


def _money(u: dict) -> str:
    if not u:
        return "n/a"
    cost = f"${u.get('cost', 0):.2f}"
    return cost + (" + unknown" if u.get("unpriced") else "")


def report_md(tree: Tree) -> str:
    """The model's report with a header, links into tree.html, and run details."""
    models = ", ".join(f"{r}: {m or 'n/a'}" for r, m in tree.models.items())
    kind = {"nutrient_fit": "nutrient check", "single_remedy": "remedy check",
            "trait_exposure": "investigation", "goal": "investigation",
            "lab_result": "lab result investigation"}.get(
        tree.seed.intent if tree.seed else "", "root-cause investigation")
    head = [f"# {tree.condition}: {kind}", "",
            f"*Question:* {tree.question}  ",
            f"*Run:* {tree.started[:16].replace('T', ' ')} UTC · {models} · "
            f"cost {_money(tree.usage.get('total', {}))}  ",
            "*Details:* open [tree.html](tree.html) to see every step and source.", ""]
    body = tree.report or "_The report could not be written; see tree.html for the findings._"
    body = _REF.sub(lambda m: f"[{m.group(1)}](tree.html#{m.group(1)})", body)
    tail = []
    if tree.report_issues:
        tail = ["", "---", "", "*Automatic checks found problems with this report:*", ""] + \
               [f"- {i}" for i in tree.report_issues]
    return "\n".join(head) + "\n" + body.rstrip() + "\n" + "\n".join(tail) + "\n"


def tree_json(tree: Tree) -> str:
    return json.dumps(tree.to_dict(), indent=1, ensure_ascii=False)


def tree_html(tree: Tree) -> str:
    data = json.dumps(tree.to_dict(), ensure_ascii=False).replace("</", "<\\/")
    title = f"{tree.condition}: investigation tree".replace("<", "&lt;").replace(">", "&gt;")
    return HTML.replace("__TITLE__", title).replace("__DATA__", data)


def save(tree: Tree, base: str | Path) -> dict[str, Path]:
    out = folder(base, tree)
    paths = {"report": out / "report.md", "json": out / "tree.json", "html": out / "tree.html"}
    paths["report"].write_text(report_md(tree), encoding="utf-8")
    paths["json"].write_text(tree_json(tree), encoding="utf-8")
    paths["html"].write_text(tree_html(tree), encoding="utf-8")
    return paths


# Self-contained page: no external scripts, styles or fonts, so it works offline.
# All text from the tree is inserted with textContent (never innerHTML).
HTML = r"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>__TITLE__</title>
<style>
:root {
  --bg: #fbfaf8; --panel: #ffffff; --text: #1d1d1f; --muted: #6b6b70; --line: #e4e2dd;
  --accent: #2f6db5;
  --expanded: #2f6db5; --actionable: #1f8a4c; --fixed: #8a5a1f; --none: #8d8d93;
  --pruned: #b8b6b0; --error: #c0392b; --visited: #7b61b5;
}
@media (prefers-color-scheme: dark) {
  :root {
    --bg: #17171a; --panel: #1f1f23; --text: #ececf0; --muted: #a0a0a8; --line: #34343a;
    --accent: #7fb0ec;
    --expanded: #7fb0ec; --actionable: #5ccf8a; --fixed: #d9a35f; --none: #9a9aa2;
    --pruned: #5d5d63; --error: #ef7a6c; --visited: #b39ce8;
  }
}
* { box-sizing: border-box; }
body { margin: 0; background: var(--bg); color: var(--text);
  font: 15px/1.5 system-ui, -apple-system, "Segoe UI", Roboto, sans-serif; }
header { padding: 16px 20px 8px; border-bottom: 1px solid var(--line); }
header h1 { font-size: 20px; margin: 0 0 4px; }
header .meta { color: var(--muted); font-size: 13px; }
nav { display: flex; gap: 4px; padding: 8px 20px 0; }
nav button { border: 1px solid var(--line); border-bottom: none; background: var(--bg);
  color: var(--text); padding: 6px 14px; border-radius: 6px 6px 0 0; cursor: pointer; font: inherit; }
nav button[aria-selected="true"] { background: var(--panel); font-weight: 600; }
main { display: grid; grid-template-columns: minmax(0, 1fr) minmax(0, 1fr); gap: 0;
  border-top: 1px solid var(--line); min-height: calc(100vh - 120px); }
#left { padding: 12px 20px; overflow: auto; background: var(--panel); }
#detail { padding: 16px 20px; overflow: auto; border-left: 1px solid var(--line); }
@media (max-width: 800px) { main { grid-template-columns: 1fr; }
  #detail { border-left: none; border-top: 1px solid var(--line); } }
ul.tree { list-style: none; margin: 0; padding-left: 18px; }
ul.tree.root { padding-left: 0; }
.row { display: flex; align-items: center; gap: 6px; padding: 2px 4px; border-radius: 4px;
  cursor: pointer; }
.row:hover, .row.sel { background: color-mix(in srgb, var(--accent) 12%, transparent); }
.tog { width: 16px; text-align: center; color: var(--muted); flex: none; user-select: none; }
.dot { width: 10px; height: 10px; border-radius: 50%; flex: none; }
.name { overflow: hidden; text-overflow: ellipsis; white-space: nowrap; }
.tag { font-size: 12px; color: var(--muted); white-space: nowrap; }
.legend { display: flex; flex-wrap: wrap; gap: 10px; font-size: 12px; color: var(--muted);
  margin: 4px 0 10px; }
.legend span { display: inline-flex; align-items: center; gap: 4px; }
h2 { font-size: 17px; margin: 0 0 4px; } h3 { font-size: 14px; margin: 16px 0 4px;
  color: var(--muted); text-transform: uppercase; letter-spacing: .04em; }
.box { border: 1px solid var(--line); border-radius: 6px; padding: 8px 10px; margin: 6px 0;
  background: var(--panel); }
.src { color: var(--muted); font-size: 13px; }
pre { white-space: pre-wrap; font-size: 12px; background: var(--bg); padding: 8px;
  border-radius: 6px; border: 1px solid var(--line); max-height: 320px; overflow: auto; }
a { color: var(--accent); }
.warn { color: var(--error); }
.report h2 { margin-top: 18px; font-size: 17px; } .report p, .report li { max-width: 70ch; }
</style>
</head>
<body>
<header><h1 id="title"></h1><div class="meta" id="meta"></div></header>
<nav><button id="tab-tree" aria-selected="true">Tree</button>
<button id="tab-report" aria-selected="false">Report</button>
<button id="tab-levers" aria-selected="false">Remedies</button></nav>
<main><div id="left"></div><div id="detail"></div></main>
<script type="application/json" id="data">__DATA__</script>
<script>
"use strict";
const T = JSON.parse(document.getElementById("data").textContent);
const N = T.nodes;
const COLORS = { expanded: "--expanded", actionable: "--actionable", fixed_in_dna: "--fixed",
  not_affected: "--none", no_data: "--none", pruned: "--pruned", already_visited: "--visited",
  error: "--error", pending: "--pruned" };
const LABELS = { expanded: "expanded", actionable: "actionable", fixed_in_dna: "fixed in DNA",
  not_affected: "not affected", no_data: "no data", pruned: "pruned",
  already_visited: "already visited", error: "error", pending: "not run" };
const TIERS = [["supported", "Root cause, supported"], ["may_help", "Root cause, may help"],
  ["less_effective", "Less effective"], ["dangerous", "Dangerous"]];

function el(tag, attrs, ...kids) {
  const e = document.createElement(tag);
  for (const [k, v] of Object.entries(attrs || {})) {
    if (k === "style") e.style.cssText = v; else if (k.startsWith("on")) e[k] = v;
    else e.setAttribute(k, v);
  }
  for (const k of kids.flat(Infinity)) if (k != null && k !== "") e.append(k instanceof Node ? k : String(k));
  return e;
}
const fill = (target, ...kids) => target.replaceChildren(...kids.flat(Infinity).filter(k => k != null && k !== ""));
// Text with PMIDs and [n12]/[L3] references turned into links; everything else is text.
function rich(text) {
  const frag = document.createDocumentFragment();
  const re = /PMID[:\s#]*(\d{4,9})|\[((?:n|L)\d+)\]/gi;
  let last = 0, m;
  text = String(text ?? "");
  while ((m = re.exec(text))) {
    frag.append(text.slice(last, m.index));
    if (m[1]) frag.append(el("a", { href: "https://pubmed.ncbi.nlm.nih.gov/" + m[1] + "/",
      target: "_blank", rel: "noopener noreferrer" }, m[0]));
    else frag.append(el("a", { href: "#" + m[2] }, m[0]));
    last = re.lastIndex;
  }
  frag.append(text.slice(last));
  return frag;
}
function pubmed(pmid) {
  return el("a", { href: "https://pubmed.ncbi.nlm.nih.gov/" + pmid + "/", target: "_blank",
    rel: "noopener noreferrer" }, "PMID " + pmid);
}
const color = s => `var(${COLORS[s] || "--none"})`;

// --- header ---
document.getElementById("title").textContent = T.condition + ": root-cause investigation";
const total = (T.usage && T.usage.total) || {};
document.getElementById("meta").textContent =
  `Question: ${T.question} · ${(T.started || "").slice(0, 16).replace("T", " ")} UTC · ` +
  Object.entries(T.models).map(([r, m]) => `${r}: ${m || "n/a"}`).join(", ") +
  ` · cost $${(total.cost || 0).toFixed(2)}` + (T.stopped ? ` · stopped early: ${T.stopped}` : "");

// --- tree ---
let selected = null;
function renderTree() {
  const left = document.getElementById("left");
  fill(left, el("div", { class: "legend" },
    Object.entries(LABELS).filter(([s]) => s !== "pending").map(([s, l]) =>
      el("span", {}, el("span", { class: "dot", style: `background:${color(s)}` }), l))));
  const build = id => {
    const n = N[id];
    const kids = el("ul", { class: "tree" });
    const open = !["pruned", "already_visited"].includes(n.status);
    const tog = el("span", { class: "tog" }, n.children.length ? (open ? "▾" : "▸") : "");
    const row = el("div", { class: "row", id: "row-" + id, tabindex: "0" }, tog,
      el("span", { class: "dot", style: `background:${color(n.status)}` }),
      el("span", { class: "name" }, n.name),
      el("span", { class: "tag" }, n.relation ? `${n.relation} · ${LABELS[n.status]}` : LABELS[n.status]));
    tog.onclick = ev => { ev.stopPropagation();
      kids.hidden = !kids.hidden; tog.textContent = kids.hidden ? "▸" : "▾"; };
    row.onclick = () => { location.hash = id; };
    row.onkeydown = ev => { if (ev.key === "Enter") location.hash = id; };
    for (const c of n.children) kids.append(build(c));
    kids.hidden = !open;
    return el("li", {}, row, n.children.length ? kids : null);
  };
  left.append(el("ul", { class: "tree root" }, build(T.root)));
}

function list(title, items, fn) {
  if (!items || !items.length) return null;
  return [el("h3", {}, title), ...items.map(i => el("div", { class: "box" }, fn(i)))];
}
function showNode(id) {
  const n = N[id]; if (!n) return;
  document.querySelectorAll(".row.sel").forEach(r => r.classList.remove("sel"));
  const row = document.getElementById("row-" + id);
  if (row) { row.classList.add("sel");
    for (let p = row.parentElement; p && p.id !== "left"; p = p.parentElement)
      if (p.tagName === "UL") p.hidden = false;
    row.scrollIntoView({ block: "nearest" }); }
  const path = [];
  for (let p = n; p; p = p.parent ? N[p.parent] : null) path.unshift(p);
  const d = document.getElementById("detail");
  fill(d, 
    el("div", { class: "src" }, ...path.flatMap((p, i) => [i ? " → " : "",
      el("a", { href: "#" + p.id }, p.name)])),
    el("h2", {}, `${n.name} `, el("span", { class: "tag" }, `${n.type} · ${n.id}`)),
    el("div", {}, el("span", { class: "dot", style: `display:inline-block;background:${color(n.status)}` }),
      " ", LABELS[n.status], n.prune_reason ? ` (${n.prune_reason})` : "",
      n.same_as ? el("span", {}, " — see ", el("a", { href: "#" + n.same_as }, N[n.same_as].name)) : ""),
    n.relation ? el("p", { class: "src" }, `Link to parent: ${n.relation} · source: `, rich(n.source),
      n.verified ? "" : " (unverified)") : null,
    n.genes.length ? el("p", {}, "Genes: " + n.genes.join(", ")) : null,
    n.reasoning ? [el("h3", {}, "Assessment"), el("p", {},
      `Affected: ${n.affected || "n/a"}${n.fixed_in_dna ? " · fixed in DNA" : ""}. `, rich(n.reasoning))] : null,
    n.error ? el("p", { class: "warn" }, "Error: " + n.error) : null,
    list("Biology", n.facts, f => [rich(f.text), el("div", { class: "src" }, rich(f.source))]),
    list("Your genome evidence", n.genome_evidence, e => [
      `${e.rsid} ${e.genotype} (copies ${e.copies}) — `, el("b", {}, e.label), ": ", rich(e.reason)]),
    list("Levers", n.levers, l => [l.lever_id ? el("a", { href: "#" + l.lever_id }, l.lever) : l.lever,
      ": ", rich(l.basis), el("div", { class: "src" }, rich(l.source))]),
    list("Children proposed", n.proposed, c => [`${c.rank}. ${c.name} (${c.type}, ${c.relation}) `,
      el("div", { class: "src" }, rich(c.source), c.verified ? "" : " · unverified", " · ", c.reason)]),
    n.unretrieved_citations.length ? el("p", { class: "warn" },
      "Cited but never retrieved in this step: " + n.unretrieved_citations.join(", ")) : null,
    n.genome_text ? [el("h3", {}, "Genotype lookup shown to the model"), el("pre", {}, n.genome_text)] : null,
    n.tool_calls.length ? [el("h3", {}, "Tool calls"), el("pre", {},
      n.tool_calls.map(c => `${c.name}(${JSON.stringify(c.args)})${c.error ? " [error]" : ""}`).join("\n"))] : null,
    el("p", { class: "src" }, `Model: ${n.model || "n/a"} · cost $${((n.usage || {}).cost || 0).toFixed(3)}`)
  );
}

function remedyBox(r) {
  return el("div", { class: "box" },
    el("b", {}, r.remedy), ` (${r.form}, ${r.category}) · verdict: ${r.verdict}`,
    r.see_doctor ? el("div", { class: "warn" }, r.see_doctor) : null,
    el("div", {}, rich(r.reasoning)),
    r.study_amounts ? el("div", {}, "Studies used: ", rich(r.study_amounts)) : null,
    r.upper_limit && r.upper_limit.value ? el("div", {}, `Upper limit: ${r.upper_limit.value} (${r.upper_limit.source})`) : null,
    r.food_sources.length ? el("div", {}, "Food sources: " + r.food_sources.join(", ")) : null,
    r.monitoring ? el("div", {}, "How to tell if it works: " + r.monitoring) : null,
    r.personalization.map(p => el("div", {}, `Your genotype: ${p.gene} ${p.rsid} ${p.genotype}: `, rich(p.effect))),
    r.safety_flags.length ? el("div", { class: "warn" }, "Safety: " + r.safety_flags.join("; ")) : null,
    r.medication_interactions ? el("div", {}, "Medicines: " + r.medication_interactions) : null,
    el("div", { class: "src" }, ...r.studies.flatMap(s => [pubmed(s.pmid), ` ${s.type}, ${s.direction}: `, rich(s.finding), el("br")])),
    r.rule_notes && r.rule_notes.length ? el("div", { class: "src" }, "Checks: " + r.rule_notes.join("; ")) : null);
}
function showLever(id) {
  const lv = T.levers.find(l => l.id === id); if (!lv) return;
  const d = document.getElementById("detail");
  fill(d, el("h2", {}, `${lv.lever} `, el("span", { class: "tag" }, lv.id)),
    el("p", {}, rich(lv.basis), el("span", { class: "src" }, " · ", rich(lv.source))),
    el("p", { class: "src" }, "From: ", ...lv.nodes.flatMap((nid, i) => [i ? ", " : "", el("a", { href: "#" + nid }, N[nid].name)]),
      ` · status: ${lv.status.replace("_", " ")}`, lv.prune_reason ? ` (${lv.prune_reason})` : ""),
    lv.error ? el("p", { class: "warn" }, "Error: " + lv.error) : null,
    TIERS.map(([t, label]) => { const rs = lv.remedies.filter(r => r.tier === t);
      return rs.length ? [el("h3", {}, label), rs.map(remedyBox)] : null; }),
    list("Rejected", lv.rejected, r => `${r.remedy}: ${r.reason}`),
    lv.notes ? el("p", {}, rich(lv.notes)) : null);
}
function renderLevers() {
  const left = document.getElementById("left");
  if (!T.levers.length) { fill(left, el("p", {}, "No levers were found.")); return; }
  fill(left, ...TIERS.map(([t, label]) => {
    const rows = T.levers.flatMap(lv => lv.remedies.filter(r => r.tier === t).map(r =>
      el("div", { class: "row", onclick: () => { location.hash = lv.id; } },
        el("span", { class: "name" }, r.remedy), el("span", { class: "tag" }, `${lv.lever} · ${r.verdict}`))));
    return rows.length ? [el("h3", {}, label), ...rows] : null;
  }).flat().filter(Boolean),
  el("h3", {}, "All levers"), ...T.levers.map(lv => el("div", { class: "row",
    onclick: () => { location.hash = lv.id; } }, el("span", { class: "name" }, lv.lever),
    el("span", { class: "tag" }, lv.status.replace("_", " ")))));
}
// Minimal, safe Markdown: headings, bullet lists, bold, paragraphs.
function renderReport() {
  const left = document.getElementById("left");
  const box = el("div", { class: "report" });
  if (!T.report) box.append(el("p", {}, "The report could not be written."));
  let ul = null;
  const inline = s => { const f = document.createDocumentFragment();
    s.split(/(\*\*[^*]+\*\*)/).forEach(part => f.append(part.startsWith("**") && part.endsWith("**")
      ? el("b", {}, rich(part.slice(2, -2))) : rich(part))); return f; };
  for (const line of (T.report || "").split("\n")) {
    const h = line.match(/^(#{1,4})\s+(.*)/), li = line.match(/^\s*[-*]\s+(.*)/);
    if (!li) ul = null;
    if (h) box.append(el("h2", {}, inline(h[2])));
    else if (li) { if (!ul) box.append(ul = el("ul")); ul.append(el("li", {}, inline(li[1]))); }
    else if (line.trim()) box.append(el("p", {}, inline(line)));
  }
  if (T.report_issues.length) box.append(el("p", { class: "warn" },
    "Automatic checks: " + T.report_issues.join("; ")));
  fill(left, box);
}

const tabs = { tree: renderTree, report: renderReport, levers: renderLevers };
for (const name of Object.keys(tabs)) document.getElementById("tab-" + name).onclick = () => {
  for (const k of Object.keys(tabs)) document.getElementById("tab-" + k).setAttribute("aria-selected", k === name);
  tabs[name](); route(); };
function route() {
  const id = decodeURIComponent(location.hash.slice(1)) || T.root;
  if (id.startsWith("L")) showLever(id); else showNode(id);
}
window.addEventListener("hashchange", route);
renderTree(); route();
</script>
</body>
</html>
"""
