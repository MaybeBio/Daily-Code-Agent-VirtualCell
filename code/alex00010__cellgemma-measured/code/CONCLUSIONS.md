# Conclusions

The short version of the 32 claims: what holds, what fell, what the measurements cannot reach, and
what cannot be verified from outside. Every number here points at the file it comes from; the front
page is [`README.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/README.md) and the record of the falls is
[`findings/what-fell-apart.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/what-fell-apart.md).

## What holds

**1. Stage 2 is a conversion table from rank to magnitude.** The `ExpressionDecoder` has 12 inputs
and 2,699 parameters and cannot see which gene it is dealing with (`probe_decoder.py`,
[`decoder-blind-to-the-gene.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/decoder-blind-to-the-gene.md)). Of what it can see, the
rank dominates: moving a gene from the first position of the emitted list to the last moves its
delta 0.403 in tahoe and 0.792 in k562, while moving its baseline from the 10th to the 90th
percentile moves it 0.023 and 0.035 — a factor of 17.6 and 22.7
(`results/variance_split.json`). On the counterfactual rank × baseline grid the split is
91.3 % / 1.5 % / 7.2 % in tahoe and 84.8 % / 0.8 % / 14.4 % in k562, so the preregistered
interaction limit of 10 % is met in tahoe and **not** in k562, where only the delta-units
comparison stands ([`how-much-is-your-cell.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/how-much-is-your-cell.md)). How long the
answer happened to be is worth 8.9 % of the number, nine times the cell, and flips the sign in 9 of
the 13 decoders when the list grows ([`decoder-inputs.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/decoder-inputs.md)).

**2. So the thing to read is the list, and its head.** The sign is reliable down to rank 167 in
tahoe (65 % of the list) and 62 in k562 (24 %); the cut belongs to each decoder, not to the model
(`reliable_cut.py`). Of the genes named, 31 % were in the prompt's window, falling from 73 % in the
first 25 to 14 % past rank 400 ([`only-the-head-is-your-cell.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/only-the-head-is-your-cell.md)).
Compare fractions of the list, never absolute ranks between answers of different length.

**3. Your gene is visible only if it is in the window.** The prompt carries the 1,000 most expressed
genes of the baseline cell; outside it the model answers from its prior. Of a 79-gene neurology
panel, 9 fall inside (`preflight.py`, [`neurology-table.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/neurology-table.md)), and
`preflight.py` exits with code 1 so it can be used as a gate.

**4. The prompt format changes the shape of the output and whether two replicates agree — and that
is all it changes.** 112 of our k562 runs were sent without the turn wrapper the model card requires
at its line 325. With it, the answer is an interleaved `+GENE -GENE` list at 50 % of each sign;
without it, 61 of 112 runs emit only "+" (and 18 of the 32 in the earlier batch), while none of our
117 wrapped k562 runs does. Replicate agreement moves with it and survives every control: on the
same four compounds and over the first 200 genes of each run, the median Jaccard between two runs of
one compound is 0.338 with the wrapper against 0.050 and 0.037 without it
([`format-or-compounds.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/format-or-compounds.md)). Four of our own retractions have this
single cause.

*Retraction (7 Dec, this is #17):* the sign-agreement half of this claim — "69.2 % without the
wrapper against 86.4 % with it" — does **not** hold. Those batches also differ in which compounds
were prompted and in how long the lists are. With the compounds held fixed and the lists cut to the
same length, agreement is 74.7 % with the wrapper against 72.6 % and 73.4 % without it. Each batch's
agreement with reality is close to what the shipped prior alone scores over the genes that batch
names (79.7–88.6 %), so a cross-batch accuracy comparison mostly measures which genes were named
([`format-or-compounds.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/format-or-compounds.md)). Quantisation and run count had
already been ruled out ([`format-vs-precision.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/format-vs-precision.md)).

**5. For the direction of one gene, the model matches its own file and does not beat it.** 86.4 %
for the emitted sign against 88.0 % for the `mean_delta_global` that ships with the `k562` decoder;
where the two disagree, 31 to 22, p = 0.27. The negative control over the same genes — the same test
against a brain vector — scores 56.5 %
([`prior-vs-emitted.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/prior-vs-emitted.md), `findings/sign-with-the-wrapper.txt`). And
that prior is not a black box: it is a per-gene mean, reconstructed from the data at rho = +0.935
([`validate-pipeline-norman.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/validate-pipeline-norman.md)).

*Sharpened (7 Dec):* with the **run** as the unit, which is this repository's own rule, the prior is
not tied but better: −2.19 pt for the emitted sign in the wrapped compound batch (95 % CI −3.34 to
−1.08) and −9.36 pt in the unwrapped one. The one place the model beats its own file is the globin
knockdown batch read over the whole list: +1.29 pt, winning in 54 of 64 runs
([`sign-unit-is-the-run.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/sign-unit-is-the-run.md)). And "agrees with real K562" means
agreement with an average over 236 CRISPRa perturbations: for KLF1, the one perturbation whose own
measured response we hold, agreement falls from 82.6 % against that average to **50.2 %** against
KLF1's own direction, ranking 28th of 31 reference perturbations
([`reference-is-a-mean.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/reference-is-a-mean.md)).

**6. What it does use is the drug you describe.** Over 100 bf16 runs, 10 compounds × 10 replicates
and no external label, the written signature identifies its own compound: Success 0.903, MRR 0.804,
p = 0.0001 over 10,000 label permutations ([`compound-identity.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/compound-identity.md)).
It survives six attacks, including removing the sign (0.908), and holds with the baseline cell
swapped (0.983 with tahoe's, 0.853 with k562's)
([`identity-robustness.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/identity-robustness.md),
[`identity-by-condition.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/identity-by-condition.md)). This is the repository's strongest
positive result, and it is a lower bound.

*Replicated (7 Dec):* it is not a property of those ten compounds or of how they were named. Success
0.993 over the 24 compounds of the sealed chemistry list, 0.999 over 12 compounds that come in six
pairs differing by a single substituent, and 1.000 over the four compounds prompted with their real
drug name and aromatic SMILES instead of a CID and Kekulé SMILES — 50 compounds in all, every one at
p = 0.0001 ([`identity-other-batches.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/identity-other-batches.md)). The pairs batch is
the sharpest reading of the result: two almost identical molecules are told apart almost perfectly,
while signature similarity does not track chemical similarity at all on those same runs. Being
compound-specific is not reading structure.

**7. Part of "it does not beat the mean change" belongs to the data, not to the model.** Splitting
the same cells in two halves, the median correlation between the two estimates of one perturbation's
response is +0.002 across 184 CRISPRi perturbations in Tian's iPSC neurons (14 of 184 above the
crossed null) and +0.819 across 236 CRISPRa perturbations in Norman's K562 (185 of 236). It is not
depth — 13,609 against 13,855 counts per cell, 1.02× — and it is not the number of cells, since
matched 100–250-cell bands give +0.003 and +0.813. Meanwhile the knockdown itself works: the target
gene falls in 170 of 181 perturbations in the neurons
([`reproducibility-ceiling.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/reproducibility-ceiling.md)). Nor is it that neurons simply
respond less: the typical Tian response is the same size as the disagreement between two halves of
its own cells (ratio 1.00, against 3.15 in Norman), and in the response-size band both datasets
share the medians are +0.002 against +0.780
([`ceiling-effect-size.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/ceiling-effect-size.md)).

**8. The public yardstick does not resolve what it is used for.** On the 20 pairs of
`ZhaojieC/cellgemma-bench`, answering always "up" scores 13/20 and CellGemma 11/20, which over the
same pairs is not a difference: exact McNemar, in the case most favourable to the constant, bounds
it at p = 0.50 (`mcnemar_bound_gold_standard.py`). 13 of the 20 pairs expect "up", and in the globin
block 6 of 8, so the constant collects them by construction
([`gold-standard-vs-a-constant.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/gold-standard-vs-a-constant.md)). Our own globin run
scores 7/8 counting all 64 runs and 5/8 under the benchmark's own rule — which reproduces their
published 5/8 exactly — and the whole margin above the constant is one perturbation, GATA1
([`globin-gold-standard.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/globin-gold-standard.md)).

**9. There is biology in the gene tokens.** All of them are new tokens occupying Gemma's `<unusedNN>`
slots, and they were not initialised from their own name; an embedding predicts how much a gene moves
across the screens at rho = 0.93, and under the prior the families survive residualisation, with an
orthographic control (cholesterol 0.1135 against ZNF 0.0113). In bulk, 81 % of Reactome's 2,069
pathways are legible, with "Neuronal System" third from last of 29 domains
([`the-embeddings-were-new.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/the-embeddings-were-new.md),
[`pathway-map.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/pathway-map.md)).

## What fell

Seventeen headlines of ours, each dated and with the control that knocked it over, in
[`what-fell-apart.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/what-fell-apart.md). The newest is the sign-agreement half of the
prompt-format claim (see point 4 above). The four that cost most:

- "Reading the file beats the model" (79.0 % against 70.6 %) — measured on the badly invoked runs.
- "Two runs of the same compound share 4 %, so no screen fits" — the same cause.
- "When choosing which genes to name it follows your cell" (+2.72 pt) — flips sign in another batch
  (−1.72 pt, p = 0.039), and 54 % power; quarantined.
- "CellGemma reads chemical structure" (rho = +0.382) — also 54 % power; the preregistered
  replication over 144 runs and 24 sealed compounds gives rho = +0.093, inside its null (p = 0.382),
  and +0.008 between non-analogues
  ([`chemistry-without-literature.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/chemistry-without-literature.md)).

And one that is not about the model but about us: saying a constant "wins" at 13/20 against 11/20
with no test at all. When judging other people's work the bar is your own, or higher.

## Limits

- One consumer setup and free T4 sessions: 100 bf16 runs, 112 4-bit ones, 64 globin runs, 144
  chemistry ones. 4-bit and bf16 numbers are not pooled anywhere, because quantisation moves exactly
  what several of these measurements read — the identity of the head genes.
- Two cell lines (tahoe/A549 and k562) and 10 compounds. Nothing here says what happens in a tissue.
- No non-circular gold standard exists for this: Tahoe-100M, SciPlex 3, EmeraldBay and L1000 are all
  inside the fine-tuning. What is measured here is internal consistency — whether it uses the drug,
  whether it uses the cell, where the number comes from — not biological accuracy
  ([`OPEN-QUESTIONS.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/OPEN-QUESTIONS.md) C).
- The `termino` and `tokens` flags saved by batch generation are wrong, and 18 scripts still read
  them (issue #4). The analyses on the front page re-derive the stop from the text; anything run over
  old runs with those scripts can give the wrong split.
- Priority is not ours on several rows. Who measured what first, repo by repo, is in
  [`compared-with-the-others.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/compared-with-the-others.md).

## What could not be verified

- **The dates of the preregistrations.** This repository's git history starts on 7 Dec 2026, so it
  does not prove that `preregistrations/` was written before the data. What is verifiable is each
  seal: the chemistry list carries the SHA-256 of its 24 CIDs and the script aborts if it does not
  match, and the preregistered analyses validate themselves on synthetic data (`--smoke`). The
  Zenodo archive (10.5281/zenodo.24933555) dates the files from 7 Dec 2026 only; the earlier dates
  are still our word.
- **The clash with Hauser on reproducibility**, 0.467 here against 0.124 in
  `cellgemma-microglia-eval`; with their metric our runs give 0.511, so it is not the metric; what was
  prompted and his longer lists (~550–1,000 genes against our ≤512) are not separated (issue #1).
- **Whether the coverage drop with depth is the model or the sampling.** It needs 4 or 5 runs at
  temperature 0, with the criterion already written down (issue #2).
- **Whether the format or the quantisation caused the 4-bit batch's behaviour.** Separating them
  needs one k562 batch generated with the wrapper at 4-bit.
- **Why one outside work sees the model win in domain** (`radutanasa/cellgemma-lusc-bench`, 0.5846
  against 0.2793). Our ceiling row is a candidate explanation and nothing more: no ceiling has been
  measured on their data, so by rule 1 it is not a claim.
