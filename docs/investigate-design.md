# Root-cause investigation: design

Status: agreed design; implementation in progress (phases 1-7 done).

## Goal

When a question is about a specific condition (a disease, an allergy, an intolerance
to a food), find the most likely root causes *in this person's genome* and
research-supported ways to alleviate them.

## Intent layer (implemented)

Added after the first real run, which searched the GWAS Catalog with the user's whole
sentence and found nothing.

```
question -> classify (intent + slots) -> resolve slots against database vocabularies
         -> per-intent deterministic plan -> confirmation -> model steps
```

- **Classify** (one small model call): intent plus slots: `trait`, `exposure`, `goal`,
  `nutrient`, `remedy`, `lab` (analyte, value, unit), `gene_or_rsid`, `condition`.
  Intents never go straight to PubMed; PubMed is used only inside the later steps.
- **Resolve** (code): each slot is matched to real vocabulary (GWAS traits, ClinVar
  conditions, ChEBI molecules, HGNC symbols, the nutrient table). If nothing matches,
  the model suggests related concepts; code keeps only those that exist, shown with
  the user's variant count; the user picks **one or more**, or types another term.
  Later steps only ever see real database terms.
- **Confirmation**: before any run, show the framing and resolved terms; Enter starts,
  typing corrects; `--yes` skips. In chat, the agent confirms conversationally.
  (Replaces "runs without asking for confirmation".)
- **Lab values** (intent 7): judged against `data/lab_ranges.tsv` (129 tests; clinical and
  functional ranges by sex; loaded into reference.db and reloaded when the file changes;
  sex inferred from Y-chromosome calls). Outside the clinical range marks the root
  affected; outside only the functional range is a hint, never strong evidence. The
  range on the person's own lab report takes precedence. Tool: `lab_range`.
- **Mixed questions**: the classifier returns every intent it finds; the main one runs,
  the others are listed on the confirmation screen and offered after the run.

| Intent | Example | Deterministic plan (code) | Then |
|---|---|---|---|
| 1 Root cause | Why am I lactose intolerant? | trait -> GWAS + ClinVar -> user's variants -> genes ranked | Tree seeded with those genes as verified children |
| 2 Trait + exposure | Eat ghee without raising ApoB? | as 1, plus exposure -> trace_metabolism + nutrient sensors; genes in both rank first | Tree |
| 3 Risk check | Am I at risk of type 2 diabetes? | trait -> GWAS + ClinVar -> variant summary | Report only |
| 4 Goal | Improve my sleep? | goal -> traits (e.g. sleep duration, chronotype), then as 1 | Tree, lever-focused |
| 5 Nutrient fit | Do I need more folate? Keto for me? | trace + cofactor_uses + genotypes + upper limit | Report; remedies if levers |
| 6 Single remedy | Is high-dose vitamin A safe for me? | trace remedy + genotypes at processing genes + upper limit | Remedies step only |
| 7 Lab result | My homocysteine is high; why? | as 1; measured value marks the root affected | Tree |
| 8 Lookup | What does rs4988235 mean? | lookup_snp / gene_info | Short answer |
| 9 Carrier | Am I a carrier for cystic fibrosis? | ClinVar by condition | Template + counsellor note |
| 10 Out of scope | Drug response, diagnosis, others' genomes, urgent symptoms | none | Polite fixed message |

Also agreed from the same review: direct/strong genome evidence counts as affected
(code-enforced); warn before a run when gene regulation data isn't loaded; report
checks flag tiers that differ from the code-final ones.

**Implemented**: `src/genestudy/intent/` (`classify.py`, `resolve.py`, `plan.py`,
`confirm.py`, `check.py`). Intents 1, 2, 4, 7 end in a tree; 5, 6 in a remedy check;
3, 8, 9, 10 in a direct answer from code. Decisions made while building:

- New model role **intake** (classification and suggestions; Sonnet in `balanced`).
  Its cost is added to the run's total.
- **Trait matching**: GWAS `mapped_trait` (EFO) terms containing every word of the
  slot and of each classifier search term; short words match whole words only ("ApoB"
  is not "APOBEC"). Exact, then phrase, then most-studied first. The best term per
  query is preselected.
- **Seeding**: genes whose variants for a confirmed trait move the person away from
  the population average (or with a notable ClinVar variant for a confirmed
  condition) become verified children of the root. Per variant, code computes
  *direction x effect size x (copies carried - 2 x allele frequency)* from the
  catalog's "unit increase/decrease" or odds ratio, effect size (SD units or ln OR
  only) and frequency (filled from other entries for the same SNP when missing).
  So GG where 98% are GG is "typical" (shift under 0.02) and doesn't seed, however
  strong the variant. Each gene counts its strongest variant; neighbouring genes
  sharing it are merged ("CETP / HERPUD1"); non-coding names are dropped. Order:
  ClinVar, then genes the exposure also touches, then the largest shift either way.
  The seeds examined are a guaranteed mix: a third (at least one) that *lower* the
  trait, the rest that raise it (quick 2+1, standard 3+1, deep 4+2). Replaces the
  first version, which summed effect-allele copies, ignored direction and frequency,
  and ranked PCSK9 8th on a variant the person carried in its common form. The best `seeds` are expanded (quick 3, standard 4, deep 6) on top of the
  model's own children (breadth); a model child for an already-seeded gene is marked
  already visited. The root's genome evidence is the person's variants for the
  confirmed terms, not a free-text search.
- **Context** (exposure matched, measured lab value with its ranges, "improve this"
  for goals) is shown at every node.
- **Affected rule**: a node counts as affected when the model labels an rsID strong or
  direct, the person carries the allele (copies not 0) and code showed that rsID at the
  node; the override is noted in the node's reasoning.
- **Data warnings**: missing gene regulation (CollecTRI) or metabolism (Reactome
  reactions) data is noted on the confirmation screen.
- **CLI**: `genestudy investigate "<question>"` (the old `--question` flag is gone),
  `--yes`. **Chat**: `investigate(question, confirmed, terms)`; the first call returns
  the framing, the second runs.
- **Risk check (3)**: code only, no model after classification: per confirmed trait,
  how many of its significant SNPs are on the chip, risk copies carried where the
  allele reads reliably, the top variants with effect sizes, ClinVar for confirmed
  conditions, and a fixed note that allele counts are not a validated risk score.
- **Remedy check (5, 6)**: code gathers the nutrient's metabolism genes (Reactome) and
  sensors, cofactor uses, the upper limit, and the person's variants for its level
  traits and at those genes (only associations whose trait mentions it count). The
  intervention step then researches that one remedy with the usual rules. A nutrient
  is researched only when a variant gives a reason; a named remedy always is. Code
  writes the report (no synthesis model), and it is saved as a one-node tree.
- **Tier check**: the synthesis report is checked for remedies shown under a tier
  other than their checked one (from a label on the remedy's line, else the latest
  tier heading); mismatches go to the report's issues.

## How it works

A recursive tree search. **Code manages the recursion**: it keeps the tree, enforces
limits, detects cycles and calls the model once per node. The model only judges one
node at a time, so it can't lose its place, and every step can be logged and inspected.

Each node (a molecule, enzyme, gene, regulator or process) gets the same investigation:

1. **Biology**: what produces, requires, regulates or breaks it down (synthesis steps,
   cofactors, regulating genes, degradation and clearance).
2. **Genome**: does the user have variants affecting it or its requirements?
3. **Decide**:
   - *Actionable*: a non-medical intervention can influence it, so research remedies and stop.
   - *Affected, not directly actionable*: each requirement becomes a child node; recurse.
   - *Not affected / no data*: dead end, record why.

Example: lactose intolerance → lactase (affected) → its synthesis and regulation →
a cofactor or regulator → is there evidence an intervention changes it?

## Prompts

| Prompt | Job | Default model (`balanced`) |
|---|---|---|
| **Node** | Investigate one node; same prompt at every depth | Haiku |
| **Intervention** | Search PubMed for one actionable node and judge the evidence | Sonnet |
| **Synthesis** | Turn the finished tree into the answer | Sonnet |

Each prompt has its own model setting.

## Node prompt decisions

- Sees the original question, **its own path from the root** (not the whole tree), and
  genome evidence **already gathered by code** for the node's genes.
- Gathers biology from databases first, then PubMed; every fact carries its source.
- Labels each genome item strong / direct / weak with a reason (code does the lookups,
  the model judges relevance).
- **Flags possible levers only**; the intervention prompt judges them against PubMed
  and assigns the tier. A node can have levers and children at the same time.
- May propose children from its own knowledge, marked **unverified leads**; they are
  not expanded until a tool confirms them.
- Ranks children: genome evidence, then biological importance, then lever potential,
  then verified. Children beyond the breadth limit are marked pruned, with their rank.
- At most 6 tool calls per node. Returns a fixed structure. Draft text: `prompts/node.md`.

## Synthesis prompt decisions

- **Reader**: informed layperson; plain language, terms explained on first use.
  Technical detail stays in the tree; every claim links to its node.
- **Only the tree**: adds no facts, studies or remedies of its own.
- **Order of causes**: genome evidence strength, then chain confidence (weakest link);
  remedy availability only breaks ties, so the report is honest, not optimistic.
- **Caution**: one short standing note, plus a specific "see a doctor" only for strong
  ClinVar findings, dangerous remedies, or symptom overlap with something serious.
- **Length**: bottom line on one screen; report one to two pages. Gaps shown in
  numbers so "no finding" reads as "no data". Draft text: `prompts/synthesis.md`.

## When a node counts as "affected"

| Evidence | Action |
|---|---|
| ClinVar pathogenic / likely pathogenic in the gene | Expand (strong; note chip false positives) |
| GWAS hit for a trait involving this molecule or function | Expand (direct) |
| GWAS hit near the gene for an unrelated trait | Note only, don't expand (weak) |
| No variant found | "No data", never "normal" |

## Sources

- **Biology**: databases first (Reactome, CollecTRI for gene regulation),
  PubMed as fallback when a node has no database answer.
- **Remedies**: always from PubMed via a live search tool, so every citation was
  actually retrieved, never recalled from memory.
- Every fact carries its source (database name or PMID).

## Intervention prompt decisions

- **Evidence**: root-cause remedies are *supported* (human studies) or *may help*
  (animal, cell or mechanistic evidence). Root-cause research is rarely funded, so
  lack of human trials is graded, not disqualifying. The evidence level is always shown.
- **Safety guardrail**: "may help" requires the remedy to be safe at ordinary doses;
  otherwise it goes to the dangerous tier.
- **Balance**: at least one disconfirming search per remedy; verdict consistent /
  mixed / contradicted. Contradicted remedies drop to less effective with a note.
- **Personalization**: checks the person's genotype for genes that process the
  remedy (form, absorption, response).
- **Practical**: amounts and duration used in studies (cited), safe upper limit,
  food sources first, how to monitor the effect, one-line medication-interaction
  flags. Never a personal dose.
- Every claim needs a source retrieved in the session: a PMID, or a reference tool.
  Official safe upper limits come from a small curated table (NIH Office of Dietary
  Supplements / Institute of Medicine) exposed as an `upper_limit` tool.
- At most 8 PubMed searches per lever. Draft text: `prompts/intervention.md`.

## Gene regulation data

- **CollecTRI**: ~40k curated transcription factor -> gene links merged from about a
  dozen sources (TRRUST among them), each with activate/repress direction and PMIDs.
  Chosen over TRRUST alone (smaller) and OmniPath (broader, more to integrate).
  Verify license and download source at implementation time.
- **Nutrient-sensing regulators**: a small curated table in the repo (~20-30 entries,
  each with a PMID) linking regulators to the nutrients that switch them on, e.g.
  VDR <- vitamin D, RAR/RXR <- vitamin A, PPARs <- fatty acids, NRF2 <- sulforaphane,
  AhR <- cruciferous compounds, FXR <- bile acids, SREBP <- cholesterol. When a node's
  regulator is in the table, the node prompt flags it as a lever automatically.
  Easy for contributors to review and extend.
- **Implemented (phase 3)**: `src/genestudy/regulation.py`, loaded by `fetch-reactome`
  from OmniPath (~65k links, ~80k rows once complexes are split into members; refreshed
  monthly). Curated tables in `src/genestudy/data/`: 22 nutrient-sensing entries, each
  PMID checked against its title in PubMed, and 33 upper limits. Agent tools:
  `gene_regulators` (flags NUTRIENT LEVER), `nutrient_sensors`, `upper_limit`.
  The upper-limit values were written from the IOM tables (ods.od.nih.gov blocks
  automated access) and need a human check against the ODS page.

## PubMed tool

Uses NCBI E-utilities (free; no key needed for light use).

- **Abstracts by default.** A second tool fetches the free full text of one paper
  from PubMed Central when a detail is missing from the abstract (typically the dose).
  Papers without free full text stay abstract-only, labelled as such.
- **Two stages, like skimming**:
  1. `pubmed_search`: top 15 by relevance, one line each: PMID, year, title, study type
     (~600 tokens).
  2. `pubmed_read`: abstracts for papers the model picks, up to 5 per search.
- **Human studies first** (PubMed "Humans" filter); widen to animal and cell studies
  when human results are thin.
- **Privacy**: queries go to NCBI. Code checks every query contains only biology terms
  (no genotypes, rsIDs or names). Generic tool name `genestudy`; no email unless the
  user configures one. Queries appear in `--show-data` and the API log; the pre-run
  summary says "PubMed searches go to NCBI". `--no-pubmed` turns it off (implied by
  the `local` preset); the report then says remedies were not researched.
- **Local cache** of searches and abstracts: repeat runs are faster, cheaper and send
  fewer queries.
- **Retractions**: retraction notices are dropped from results; retracted papers are
  shown flagged "do not use". Every PMID shown is recorded, so citations can be
  checked against what was retrieved.
- **Settings** (optional): `NCBI_API_KEY` raises the rate limit from 3 to 10 requests
  per second; `GENESTUDY_NCBI_EMAIL` sends a contact email. Searches are cached 30 days.
- Implemented in `src/genestudy/pubmed.py` (phase 2).
- **Rate**: at most 3 requests/s (NCBI's limit without a key); an optional free NCBI
  key in the config allows 10/s.
- **Retractions**: retracted papers are flagged and never used as evidence.
- **Recency**: year shown on every result; no hard date cutoff.

## Remedies: three tiers

1. **Root-cause remedies**: act on the affected step itself. The main recommendations.
   Sub-labelled *supported* or *may help*.
2. **Less effective remedies**: workarounds or symptom relief (e.g. lactase pills,
   avoiding dairy).
3. **Dangerous remedies**: effective but risky (e.g. high-dose iron or vitamin A).
   Always flagged, with "talk to your doctor".

Categories that count as non-medical: diet, supplements, lifestyle, avoidance.

When a root cause is fixed in DNA and not modifiable, say so plainly and fall back to
tier 2. Never force a remedy story the evidence doesn't support.

## Engine (implemented, phase 4)

`src/genestudy/investigate/`: `tree.py` (node records, statuses, limits), `engine.py`
(the search), `prompts.py` (node prompt and output schema). Decisions made while building:

- **Best-first** (replaced breadth-first after the first real runs, where the node
  budget was spent on shallow siblings): one queue of waiting nodes, ordered by a
  score, lowest first: 3 x the best genome evidence on the node's path (0 strong,
  1 direct, 2 weak, 3 none; molecules and processes carry no genotype, so they don't
  weaken a chain) + sibling rank - 1 + 2 x depth, minus 2 for genes seeded from the
  person's variants. The top 4 (one per worker) run in parallel; results are applied
  in priority order, ties broken by node id, so runs are repeatable. Breadth stays a
  per-node cap; the node limit decides where the search stops. Each node records its
  `priority` in tree.json.
- **"No data" rule**: a gene with nothing on the chip is a dead end; a molecule or
  process has no genotype of its own, so its requirements are still explored.
- **Affected + levers** → actionable, and children are still explored (a lever may fail
  the evidence check; a deeper cause may be the real root).
- Children carry **gene symbols**, so code can look up the person's genotypes for them.
- A child counts as verified only if the model says so **and** its source isn't
  "model knowledge".
- Node tools: trace_metabolism, cofactor_uses, gene_info, gene_regulators,
  nutrient_sensors, plus the PubMed tools unless disabled. No genotype tools: code does that.
- Cited PMIDs that never appeared in a tool output for that node are recorded as
  `unretrieved_citations` (used by the rule checks).
- A failed node (bad JSON, refusal) is marked `error`; the rest of the run continues.
- Modes: quick (depth 3, 15 nodes, breadth 2, $1), standard (4, 30, 3, $2),
  deep (5, 60, 4, $5).

## Intervention and synthesis steps (implemented, phase 5)

`remedies.py` and `synthesis.py` in `src/genestudy/investigate/`.

- **Levers** from actionable nodes are deduplicated by name, ordered by the node's genome
  evidence (strong, direct, weak) then depth, and researched once each (6 per run; 3 in
  quick, 12 in deep). Each gets the intervention prompt with PubMed, `upper_limit` and
  the genome tools; at most 8 PubMed searches and 16 tool calls.
- **Rules enforced by code** after the model answers:
  - a study whose PMID wasn't retrieved in this run is dropped (recorded);
  - no supporting retrieved study left → remedy rejected, with the reason;
  - "supported" without a human study in favour → "may help";
  - root-cause remedy with verdict "contradicted" → "less effective";
  - "may help" not known safe at ordinary doses → "dangerous";
  - every dangerous remedy carries "Talk to your doctor before trying this.";
  - an upper limit not taken from the `upper_limit` tool is removed.
- **No PubMed** (`--no-pubmed`, `local` preset): levers are listed as not researched,
  and the report says so.
- **Synthesis** gets the compact tree (no run details) plus code-computed coverage
  counts. Examined nodes go in full with their parent id (no repeated path strings);
  pruned and already-visited nodes only as names grouped by reason; levers not
  researched as names. Seeding makes nodes of the top 2 x `seeds` genes only and
  counts the rest. (A real run had 398 pruned seed nodes, which made the synthesis
  input 86k tokens and half the run's cost; the same tree now compacts to ~18k.) Code checks the report: every `[n12]` / `[L3]` reference must exist, and the
  required sections must be present; problems are recorded in `report_issues`.

## Limits

Depth, total nodes, breadth (top children per node, by evidence strength) and a cost
ceiling. Starting values to measure and tune: depth 4, 30 nodes, breadth 3.
"Quick" and "deep" modes adjust them. Runs without asking for confirmation.

## Model choice (open-source transparency)

- **Presets**: `local` (Ollama only; nothing leaves the machine; free), `budget`
  (Haiku everywhere), `balanced` (default: Haiku for nodes, Sonnet for intervention
  and synthesis), `best` (Opus everywhere).
- **Per-role overrides** in a small config file (`node`, `intervention`, `synthesis`, `chat`).
- **Before a run**: show the model per role, where data goes (cloud or local) and an
  estimated cost range.
- **After a run**: actual tokens and cost, plus a session total.
- **README**: preset table with typical cost per question, measured on test questions.

## When it runs

- `genestudy investigate "<condition>"` always runs the full search.
- In `chat`, the agent may start an investigation for condition questions and says so
  ("Investigating root causes of ..."). Simple lookups stay fast.

Implemented (phase 7): `genestudy investigate "<condition>"` with `--question`,
`--mode`, `--max-cost`, `--no-pubmed`, `--reports`, and the usual model and logging
flags. `chat` gets an `investigate` tool (same flags) that the model calls for
condition questions; the upfront summary is printed when it starts. PubMed queries are
written to the API log and shown with `--show-data`. Code: `investigate/run.py`.

## Output

1. **Short answer** in the terminal.
2. **Report** (Markdown) in `/data/reports/`: bottom line, causal chains with a source
   on every link, remedies by tier, gaps.
3. **`tree.json`**: the complete record; machine-readable and comparable across runs and presets.
4. **`tree.html`**: one self-contained, fully offline file (no external scripts or fonts).
   Collapsible nodes, colour by status, click a node for its details and PubMed links.

Implemented (phase 6) in `investigate/output.py`: each run gets its own folder,
`reports/<date-time>-<condition>/`. `report.md` links every `[n12]` into `tree.html`
and lists any failed report checks. `tree.html` has three tabs (tree, report,
remedies by tier); it loads nothing from outside, and all tree text is inserted as
plain text, so model output can't inject markup.

### Node record

- **Identity**: name and type (condition, process, molecule, enzyme, gene, regulator).
- **Link to parent**: e.g. catalyses, required by, regulates, cofactor of, produces.
- **Biology facts**, each with its source.
- **Genome evidence**: variants checked, genotype, copies, strength (strong / direct / weak / no data).
- **Decision**: status plus the model's short reasoning.
- **Remedies** (actionable nodes): tier, evidence strength, citations.
- **Run details**: model, tokens, cost, timestamps.

### Node statuses

| Status | Meaning |
|---|---|
| Expanded | Affected; children investigated |
| Actionable | Remedies attached |
| Fixed in DNA | Affected but not modifiable |
| Not affected / No data | Dead end, with reason |
| Pruned | Stopped by a limit (depth, breadth, budget, weak evidence); shown so gaps are visible |
| Already visited | Link to the existing node; metabolism has many cycles |

## Evaluation

**Answer key from synthetic genomes.** Conditions with well-known genetics, each with a
planted "affected" genome and an "unaffected" one, e.g. lactose intolerance (LCT/MCM6),
iron overload (HFE), alcohol flush (ALDH2), folate (MTHFR), caffeine (CYP1A2), vitamin D
(GC, CYP2R1), B12 absorption (FUT2). Pass = the planted cause is found and ranked first,
and no cause is invented for the unaffected genome. Objective, repeatable, no private data.

**Rule checks** (code, pass/fail, every run):
- every cited PMID was retrieved in that run and exists;
- no genotype or rsID in any PubMed query;
- every "may help" remedy passed the safety rule; dangerous ones carry the doctor note;
- every report claim links to a real tree node;
- limits respected (depth, nodes, cost).

**Quality grading**: Opus scores each report against a short checklist (clarity, honesty
about evidence, ranking of causes); the maintainer reviews a few reports by hand after
prompt changes, to keep the grader honest.

**When it runs**:
- *CI, every change*: replays recorded model and PubMed responses; runs rule and
  planted-cause checks; free, no API key.
- *Live, by hand*: when prompts or models change, and before releases. Roughly 10
  conditions x 2 genomes x each preset; on the order of $1-3 at `balanced` (to be measured).

**Output**: one comparison table per preset: planted causes found / ranked first, false
causes, rule violations, judge score, cost and time per question. The same table goes in
the README so users choose presets on measured trade-offs.

## Open questions

- Prompt drafts to test and refine: `prompts/node.md`, `prompts/intervention.md`, `prompts/synthesis.md`.
- Keep the README credits table current as sources are added (PubMed, CollecTRI).
