# Search review (in progress)

A step-by-step review of a real `trait_exposure` run ("how do I consume ghee without
raising my ApoB?", quick mode), replayed with `scripts/replay_run.py`. The run's
`tree.html` holds the person's genotypes, so it is not in the repo; the owner uploads
it to the session. No genotypes are recorded here.

How the review is run: one step at a time, explained in plain words, waiting for the
owner after each step. No background runs.

## Steps reviewed

1. **Classification** (intake model): intent trait + exposure, trait ApoB, exposure
   ghee, plus search terms. The raw intake answer was not saved (gap 1).
2. **Resolving terms** (code): ApoB -> "apolipoprotein B measurement" and "low density
   lipoprotein cholesterol measurement" (GWAS), "APOB-related disorder" (ClinVar, a rare
   inherited disease, not useful here); ghee -> no molecule; model suggestions kept as
   butyric acid, palmitic acid, saturated fatty acid, plus cholesterol sensors
   NR1H3/NR1H2 and SREBF2.
3. **Root node** (model): looked up palmitate metabolism, APOB regulators (PPARs
   repress APOB), one PubMed search read by titles only; flagged 3 levers; proposed
   APOB, PPARA, PPARG, palmitate processing, SREBF2 (unverified).
4. **Round 1** (APOB, CETP, HMGCR, PPARA; PPARG queued 5th, left for round 2): all
   four judged actionable; 21 children proposed (5 queued, 5 no data, 8 pruned,
   3 already visited). See findings 8-10.
5. **Round 2** (PPARA duplicate n12, NR1H3, NPC1L1, HNF4A; 5 others wait): the
   duplicate repeated PPARA's answer and all its children were already visited;
   HNF4A shows finding 8 again. See finding 11.

   Reading later rounds: the original run never examined NR1H3 or NPC1L1, so the
   replay has no answer for them ("NOT IN RECORDING"). From round 2 the current code
   orders the search differently from the recorded run, so later rounds show what
   the code would queue, not what the model would have said.
   In `--round N` output, each child's status is its status at the end of the run,
   not in that round (e.g. FOXO1, queued in round 2, shows "pruned node limit" from
   round 4).

7. **Round 4** (FADS2, ELOVL2, both not in recording): 15 nodes examined (root + 4 +
   4 + 4 + 2), the run's limit, so the search stops; FOXO1 and FOXA2 pruned, PPARD
   and PPARG left in the queue (round 5 examines nothing). See finding 11.

6. **Round 3** (SREBF1, SREBF2, Omega-3, NR1H3 duplicate): SREBF1 and NR1H3 not in
   recording; SREBF2 no data (no lipid signal); Omega-3, the first diet node
   examined, actionable (FADS2/ELOVL2 variants lower synthesis; dietary EPA/DHA
   bypasses it). "Affected" stayed "no data" here, matching the model, so finding 8
   occurs only when variants are labelled strong. FADS2/ELOVL2 children show no data
   only because the original run pruned them.

8. **Lever research and report** (read from the recorded run; the replay skips
   both): 3 of 39 levers researched, all from the root (fat swap to unsaturated
   oils, omega-3, endurance exercise). The report's advice is sound (no ghee trial;
   use sparingly, unsaturated oils as main fat, apoB test before and after 8-12
   weeks). See findings 12-13; omega-3 and exercise add to findings 2 and 10.

Next: decide which findings to fix first, or close the review.

## Fixed during the review

- Synthesis input: pruned nodes grouped by reason, seed genes capped (86k -> ~18k
  tokens on this run).
- Seed genes ranked by how far the person's variants move them from the population
  average (direction, effect size, allele frequency), typical genotypes not seeded,
  neighbours merged, non-coding names dropped, a guaranteed mix of raising and
  lowering genes. See "Seeding" in investigate-design.md.
- Genes cut from the search whose variants an examined node read anyway (here APOE
  and PCSK9, read at the root) are given to the report writer as "variants read,
  gene not explored", not as unchecked; the writer may quote those variants. Seed
  genes now carry their rsids. Was finding 12: the report quoted the APOE variants
  (real data, read at the root) yet listed APOE as unchecked.

## Open findings (not yet fixed)

1. The intake answer and the confirmation screen (candidates offered, terms kept) are
   not saved in tree.json, so a run can't be audited from its start.
2. PubMed queries are free text from the model; nothing keeps them to diet,
   supplements and lifestyle (this run searched a prescription drug and an
   unapproved research compound); the omega-3 remedy in the report rests on
   prescription EPA trials at 4 g/day).
3. A regulator code found in the nutrient-sensor table (SREBF2) was dropped as an
   "unverified lead" because the model didn't re-check it with a tool.
4. The model never sees which genes code has queued, so it can't avoid duplicates
   or flag a strong lead that code ranked low.
5. No node tool answers "what clears this from the blood" (e.g. LDL receptor
   clearance), so clearance genes can only be proposed as unverified.
6. Levers: 39 collected, mostly paraphrases of the same few ideas (omega-3, fasting,
   dietary cholesterol); only 3 researched. Needs merging before research.
7. The ClinVar condition matched for a measurement trait was a rare disease; consider
   skipping ClinVar conditions for measurement traits.
8. "Affected" is set by code whenever the model labels any variant strong or direct
   evidence, even when the model's own reasoning says the effect is unknown (all four
   round 1 nodes; CETP had no ApoB finding at all).
9. Duplicate detection matches exact names only (case and punctuation ignored), so
   "PPARA (fatty acid-activated repressor of APOB)" was queued again beside PPARA, and
   NR1H3, SREBF1, SREBF2 each appear twice under different names.
10. The breadth limit (2 children per node) pruned "Saturated fat intake", the node
    closest to the question (ghee), because it ranked 4th under APOB. The first diet
    node examined (round 3) was Omega-3, a general ApoB lever that says nothing about
    how to eat ghee. Two of the three researched remedies (omega-3, exercise) are
    likewise general ApoB levers, not ghee levers.
11. The 15-node budget ran out in round 4. Of the 14 nodes examined after the root,
    2 were duplicates (PPARA n12, NR1H3 n31) and 1 was a diet node (Omega-3).
    PPARG, proposed by the root, waited from round 1 at score 13 and was never
    examined; "Saturated fat intake" never got a turn.
12. Fixed (see above). Was: the report quoted APOE variants yet listed APOE under
    "What we couldn't check".
13. The report answers "eat less ghee" rather than "how to eat ghee" (amount,
    frequency, what to pair it with); the levers that could answer that were not
    researched.
