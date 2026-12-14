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

Next: step 4, round 1 of the replay (APOB, CETP, HMGCR, PPARA in parallel).

## Fixed during the review

- Synthesis input: pruned nodes grouped by reason, seed genes capped (86k -> ~18k
  tokens on this run).
- Seed genes ranked by how far the person's variants move them from the population
  average (direction, effect size, allele frequency), typical genotypes not seeded,
  neighbours merged, non-coding names dropped, a guaranteed mix of raising and
  lowering genes. See "Seeding" in investigate-design.md.

## Open findings (not yet fixed)

1. The intake answer and the confirmation screen (candidates offered, terms kept) are
   not saved in tree.json, so a run can't be audited from its start.
2. PubMed queries are free text from the model; nothing keeps them to diet,
   supplements and lifestyle (this run searched a prescription drug and an
   unapproved research compound).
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
