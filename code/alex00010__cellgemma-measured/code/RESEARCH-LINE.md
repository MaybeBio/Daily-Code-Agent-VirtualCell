# The repo's research line

Decided on 6 Dec 2026. It replaces every earlier plan about compound screening.

## What it is

**Characterise what CellGemma actually does, with measurements that can be checked without a GPU.**

Not competing with the model and not looking for drugs. Measuring the apparatus: what goes into the
prompt, what each piece can see, what it can and cannot contain — and leaving every claim in a
script anyone can run in minutes on a laptop.

## Why this one and not another

1. **It is what the ecosystem is missing.** Of 90 repos about CellGemma, all of them treat the
   decoder as a black box and none says which genes you can ask it about.
2. **It does not depend on the GPU**, which is the real bottleneck here (2×T4, 5.6 min per run).
   The two measurements from that first night took 10 minutes of CPU.
3. **It verifies itself.** A claim the reader checks on their own machine does not need them to
   trust us, and that is what makes a small repo adoptable.
4. **It fits what is already done**, instead of throwing it away: the preregistered negatives and
   the runs become the material the measurements are verified against.

## The three rules

- **Every claim, a script.** If it cannot be run, it does not go in.
- **Every measurement, a positive control.** The percentile of the neural markers meant nothing
  until there was the 92 of the erythroid ones in k562 beside it. Without a control, the
  measurement is not published.
- **Try to knock it down before reporting it.** The synthetic probe was worthless until it had been
  seen on 26 real runs. And if it falls, write down that it fell, dated.

**Fourth rule, added on 6 Dec after tripping three times:** the positive control has to
cover **the axis of the statistic**, not just the axis of the data. If the statistic is a
correlation between A and B, you have to check that **A varies** enough, not only that B is
measured well. Three preregistered criteria in two days could not answer what they were being
asked: the identity cross-test (8 % shared vocabulary), the chemistry Spearman (not one pair of
similar compounds among the 10) and both of 5 Dec. In a preregistration, before closing it, there
goes one line: *"the positive control that THIS statistic can come out different from zero is…"*.

**Fifth, from the same day:** before publishing a **negative** number about a model, check that it
is being invoked the way its own model card requires. Four fallen headlines in this repo have that
single cause (the turn wrapper).

**Sixth, added on 7 Dec, after the chemistry failed to replicate:** **measure power
BEFORE reporting the headline, not after.** If the study has less than 80 % power for the effect
that just came out, what you have is not a result: it is a hypothesis, and it is logged as **open**,
uncited, until it replicates. Two positives in this repo died that way, both at **54 %**: "when
choosing genes it follows your cell" (+2.72 pt, flipped in another batch) and "it reads chemical
structure" (ρ = +0.382 → +0.093, inside the null). The bootstrap at the level of the independent
unit — the run, the compound, the pair; never the gene — goes in the preregistration, next to the
null. And when sizing the replication, the reading criterion is written **beforehand**, with the
seal of the data: that way there is no arguing about whether the goalposts moved.

**Seventh, added on 7 Dec, after retraction #17:** **comparing two batches means matching the
perturbations and the length of the answers.** Our prompt-format headline compared 112 runs of four
compounds against 40 runs of ten other compounds, with lists differing by a factor of ten in length,
and attributed the whole 17-point gap to the format; with both matched the gap is 2 points. Any
cross-batch percentage is in part a statement about **which genes each batch named**, and the honest
check is to put the shipped prior's own score over those same genes beside it
([`format-or-compounds.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/format-or-compounds.md)).

## Done (6 Dec 2026)

| measurement | result | where |
|---|---|---|
| Which genes fall inside the 1,000-gene window, per cell | 9 of 79 in A549/K562; 12 in a neuron | `preflight.py`, `findings/neurology-table.md` |
| Whether any decoder knows about brain | no: percentile ≤ 62 against 74–92 for its own tissue | `decoder_coverage.py` |
| What the decoder sees | it cannot see the gene: 12 inputs, 2,699 parameters | `findings/decoder-blind-to-the-gene.md` |
| Whether it respects the sign from stage 1 | no: inverted for 31.9 % of genes in tahoe and 53.7 % in k562 | `probe_decoder.py`, `verify_real_sign.py` |
| Whether each gene's embedding carries biology | yes, and the nervous system is the weakest part | `probe_embeddings.py`, `findings/gene-embeddings.md` |
| Whether the gene tokens are new | **yes, all 18,238 (100 %)**: they appear in `added_tokens` and occupy Gemma's `<unusedNN>` slots, spread from id 1,425 to 281,864 (the earlier criterion, "above the base vocabulary", was an id threshold and does not hold: TPR sits at 203,355). **And they were not initialised from their own name**: cosine with the base pieces of their own name +0.0044 against +0.0052 with another gene's, 108 of 216 | `embeddings_were_new.py`, `findings/the-embeddings-were-new.md` |
| What can be read off a gene's embedding | how much it moves across the screens, ρ = 0.93 (0.85 without expression) | `probe_embedding_readout.py` |
| Whether there is biology underneath the prior | **yes**: cholesterol 0.1135 and glycolysis 0.0760 with no shared prefix, against ZNF 0.0113 | `probe_minus_the_prior.py` |
| How much biology there is, in bulk | 81 % of Reactome's 2,069 pathways; the brain, 3rd from last of 29 domains | `pathway_map.py`, `findings/pathway-map.md` |
| How far down the list you can believe it | tahoe: the first 167 (65 %); k562: 62 (24 %). There is no single rule | `reliable_cut.py` |
| How much of the final number is your cell | 1.5 % in tahoe and 0.8 % in k562; rank in the list, 85–91 % (counterfactual grid; the criterion fails in k562, interaction ~14 %) | `variance_split.py`, `control_rank_baseline_confound.py`, `findings/how-much-is-your-cell.md` |
| How much the length of the response weighs | 8.9 % of the number, 9 times more than your cell; in 9 of 13 decoders the same gene at the same rank **flips sign** | `decoder_inputs.py`, `findings/decoder-inputs.md` |
| How many of the named genes come from your cell | 31 % in tahoe; from 73 % in the first 25 to 14 % past rank 400 | `prompt_order.py`, `findings/only-the-head-is-your-cell.md` |
| Whether the gene choice looks at the control or at the prior | the control, directionally (of the discordant genes it names, 2 in 3 are ones your cell expresses: 62/83, p = 7.5e-06). The +2.7 pt **does not transfer**: it grows with the length of the response, and outside the prompt's window +0.94 is left | `control_discordant_v2.py`, `discordant_window.py` |
| Whether the list is the prompt reordered | no: ρ = +0.30, far from 1 and outside the null. There is a mild sweep, but the order is its own | `prompt_order.py` |
| Whether a knockdown prompt already contains the gene in the answer | yes in 2 of 8 pairs (BCL11A and KLF1 name HBG1, p = 5.5e-06), but the graph holds **a single relation** and never gives the direction | `graph_leak.py`, `findings/graph-leak.md` |

## Next, in order

1. ~~The reliable stretch, per decoder~~ **DONE on 6 Dec, criterion met.** With real runs
   and real baselines: in tahoe the first 40 % of the list has not a single inverted gene and the
   5 % cut falls at rank 167 (65 % of the list); in k562, at 62 (24 %), with the caveat that those
   runs are an against-the-grain use. **The cut is decoder-specific: there is no single rule.**
   `reliable_cut.py`, section 7 of `findings/decoder-blind-to-the-gene.md`.
2. ~~How much of the final prediction is your cell~~ **DONE on 6 Dec, and the criterion is
   half met.** Hoeffding decomposition over the rank x baseline grid, 42 real runs: rank in the
   list explains **91.3 %** in tahoe and **85.1 %** in k562; the baseline, **1.5 %** and **0.8 %**.
   The residual (the interaction) is 7.2 % in tahoe, so there it **is met**, and 14.1 % in k562,
   where it **is not**: there the decomposition cannot be reported as two clean percentages. In
   delta units, rank moves the number 17–23 times more than the cell (and on the OBSERVED pairs,
   where rank and baseline are confounded at rho −0.35 to −0.44, rank still dominates: partial rho
   0.66–0.96 against 0.04–0.39, `control_rank_baseline_confound.py`, 7 Dec). Two controls: with the
   marginal of the whole cell the baseline stays at 1–3 %, and of the 8 one-hot tasks, the ones
   that seemed to give the baseline 100 % are **saturated at the floor** (delta = −baseline).
   `variance_split.py`, `findings/how-much-is-your-cell.md`.
3. **Close compound identity and the discordant genes.**
   - *Discordant genes (4-bit)*: **CLOSED on 6 Dec, and it comes out POSITIVE.** With the
     run as the unit, the model names the genes your cell expresses 2.7 points more often than the
     ones its prior pushes it to say (62/92, sign test p = 0.0011, Wilcoxon p = 3.6e-07), and the
     two 4-bit batches give the same thing separately. **The preregistered window check, run, is met but trims the headline**: outside the prompt's window +0.94 pt is left (56/89,
     p = 0.019) of the +2.72, so well over two thirds of it was the model naming what it has
     written in front of it. And that remainder still does not distinguish "it reads your cell"
     from "it knows which genes tend to be high": that is settled by the bf16 `cell_swapped`
     condition. `findings/discordant-genes-result.md`, `discordant_window.py`.
   - *Where the data comes from*: **the data is already there.** The GPU session ended at 66 of
     120, but the two batches are independent and show no batch effect (`merge_batches.py`), so
     there are **112 runs, 102 usable**, in `results/k562_v2_112/`. Decided on 6 Dec,
     before seeing any result, that it stops there. What is left is running
     `control_discordant_v2.py` once.
   - *Identity (bf16)*: under way, 48 of 100. When it finishes, `analysis_identity.py`.
4. **The number against the literature**: the fetal-globin run at a high ceiling, to be scored with
   `score_gold_standard.py`. It is the only pending item that genuinely needs fresh GPU.
   **Notebook ready on 6 Dec**: `notebooks/cellgemma_globin_gold.ipynb`, with its
   instructions in `notebooks/README.md`. 4 questions (BCL11A, ZBTB7A, KLF1, GATA1 → HBG1/HBG2)
   × 16 replicates, k562, ceiling 8,192, **batch size 1** so as not to repeat the `termino` bug. It
   is uploaded to the GPU notebook and left to run. **Launched on 6 Dec**. **The scoring chain was dry-run** with 64 fake runs: that
   found and fixed two defects (`score_gold_standard.py` died with a UnicodeEncodeError in the
   Windows console; the exporter asked for the questions and the genes by hand). It is now two
   commands, in `notebooks/README.md`, and the genes are decided by the gold standard. **The number
   from this run is the globin block, over 8 pairs**, not over the gold standard's 20.
5. **Whether it reads your cell or only knows which genes are high.** What is left open from the
   discordant-genes positive. **Preregistered on 6 Dec**, before analysing or even looking
   at those runs (they already existed, being generated on the GPU; what did not exist was any
   measurement over them): `preregistrations/cell-swapped.md`. It uses the `normal` and
   `cell_swapped` runs already being generated: no fresh GPU needed. *Criterion: Δ
   (similarity to its own cell's profile minus similarity to the other's) positive with sign test
   p < 0.05.* **Script ready on 6 Dec**: `analysis_cell_swapped.py`. Validated without
   seeing a single number: the positive control (`--smoke`) separates chance (p = 0.25), the
   confounder "genes high in both cells" (p = 1) and genuine signal (p = 1.7e-18); the `--dry-run`
   mode checks the plumbing on the runs that exist (62 of 62 usable) and does **not** compute Δ;
   without the 100 runs the script refuses to give the result. Measured fact: A(tahoe) and A(k562)
   share only 3 genes, so the two profiles are almost disjoint. When the GPU run finishes: one command
   and done.
6. ~~Remove the prior's direction and see whether structure is left~~ **DONE on 6 Dec, and
   the criterion was NOT met: the structure survives.** Residualising (R² 0.804 → −0.083) the
   families hold up, and the orthographic control shows it is biology and not the gene's name
   (cholesterol 0.1135 with no shared prefix; ZNF 0.0113 with one). First positive result about the
   model. In its place, the natural continuation: **measure how many pathways it learned, in
   bulk.** With a public pathway collection (Reactome, CC BY), run this same measurement over
   hundreds of sets and give the ranking of which biology is in CellGemma's vocabulary and which is
   not. That would be the map of what the model knows, and nobody has it. **DONE on 6 Dec
   and the criterion is met**: at the top RNA, cell cycle and DNA replication (the biology of a cell
   proliferating in a dish), "Neuronal System" third from last, and in the size-matched control the
   brain pathways fall at percentile 16 among pathways of their own size. `findings/pathway-map.md`.
7. ~~A front page that organises the repo along this line~~ **DONE on 6 Dec.** `README.md`
   is now the front page organised along the line: the three rules, the fourteen measured claims in
   three blocks (how the apparatus is built / what it knows / what it does with what you give it),
   each with its script, how to check the whole thing without a GPU, the folder map, and what will
   not be reopened. The 411 chronological lines that used to be there are intact in
   **`HISTORY.md`**, linked from the top: nothing has been lost.
8. ~~Whether the emitted list is the prompt reordered~~ **DONE on 6 Dec.** A question that
   came out of step 2: if the number is not informative, the list is, and we had to rule out the
   list being the prompt. **It is not** (ρ = +0.30 in tahoe, far from a copy and outside the null
   of the mean, 95 % CI ±0.036), but **only 31 % of the genes named were in the prompt's window**,
   and coverage falls from 73 % in the first 25 to 14 % past rank 400. With window exhaustion ruled
   out (it uses 20 % of it). Third independent fall with depth, and the working conclusion: **from
   a response, you use the head of the list.** `prompt_order.py`,
   `findings/only-the-head-is-your-cell.md`.
9. ~~What a knockdown prompt gives it before it answers~~ **DONE on 6 Dec, and it turned
   up an internal control I was not expecting.** A mandatory question before reading the globin
   results: if the graph sentence already names the gene in the answer, getting it right is not
   biology. **It does name it in 2 of the 8 scored pairs** (`BCL11A functional HBG1`,
   `KLF1 functional HBG1`; HBG1 appears in 19 of 19,881 sentences, 5.5e-06 by chance). But the
   whole graph is 1,248,735 edges with **a single relation type, `functional`**: it gives away the
   gene and never the direction, which is what the gold standard scores. And trying to knock it
   down produced the control: **HBG2 is in none of the four sentences and is expressed more than
   HBG1** (3.12 against 1.88, rank 88 against 285), both are one token and both fall in the window,
   so the HBG1/HBG2 contrast runs **against** the leak. 6 clean pairs of 8 are left. *Criterion
   fixed before the data: naming HBG1 in BCL11A or KLF1 does not count; getting its direction right
   does; and if it moves HBG1 and not HBG2 in exactly those two, that is reading.*
   `findings/graph-leak.md`.
10. ~~Which inputs the decoder actually uses~~ **DONE on 6 Dec, and it closes stage 2.**
    Among its inputs are `n_subidos` and `n_bajados`, that is, **how many genes the model named**,
    which is sampling and not biology. Measured: the length of the response explains **8.9 %** of
    the number (33 % in tisch), **nine times more than your cell**, and with the same gene at the
    same absolute rank **the delta flips sign in 9 of the 13 decoders** when the list goes from 100
    to 2,000 genes (in the other 4, factors of 2.8 to 40.6). Fixing the **relative position** it
    comes down to a factor of 1.6: *never compare absolute ranks between responses of different
    lengths; compare fractions.* By sensitivity, the order of the inputs is task one-hot (×100,
    constant within the protocol but a trap when reusing it) > rank > sign > length > **baseline,
    last of all**. Mandatory controls: the floor, 0 violations over 390 points; decay with rank,
    13/13. Plus one badly posed control of my own (asking a model trained on data that lacks it for
    up/down symmetry), written into the finding so as not to repeat it.
    `findings/decoder-inputs.md`.
11. **Separate sampling from model in that drop**: a run at temperature 0 would say whether
    coverage falls because the model degrades or because the sampling scatters. *Criterion: if at
    temperature 0 the coverage of the 401+ stretch rises above 40 %, the drop was sampling.* Needs
    a GPU, and a cheap one: 4 or 5 runs are enough.

## What is left out, and will not be reopened

- Compound screening for a single gene (the public labels are artefacts: 19 of 25 carry a flag).
- Training a "brain" decoder: it cannot see the gene, it would only recalibrate magnitudes.
- Anything that needs more GPU than we have to produce its first number.

## How all of it is reproduced (6 Dec, checked from scratch)

None of this needs a GPU. Each one runs on its own, with `python -I`:

    python -I scripts/preflight.py --cell tahoe --panel neurologia
    python -I scripts/decoder_coverage.py
    python -I scripts/probe_decoder.py
    python -I scripts/verify_real_sign.py results/identity tahoe
    python -I scripts/extract_embeddings.py emb.npy genes.json      # ~200 MB, not stored in the repo
    python -I scripts/probe_embeddings.py
    python -I scripts/probe_embedding_readout.py emb.npy genes.json
    python -I scripts/probe_minus_the_prior.py emb.npy genes.json
    python -I scripts/pathway_map.py third_party_data/reactome/ReactomePathways.gmt emb.npy genes.json         model third_party_data/reactome/ReactomePathwaysRelation.txt         third_party_data/reactome/ReactomePathways.txt
    python -I scripts/reliable_cut.py results/identity tahoe
    python -I scripts/variance_split.py results/identity
    python -I scripts/prompt_order.py results/identity
    python -I scripts/merge_batches.py                              # the two 4-bit batches, before pooling them
    python -I scripts/control_discordant_v2.py results/k562_v2_112
    python -I scripts/discordant_window.py results/k562_v2_112
    python -I scripts/graph_leak.py
    python -I scripts/decoder_inputs.py
    python -I scripts/length_and_discordant.py
    python -I scripts/analysis_identity.py --smoke
    python -I scripts/analysis_cell_swapped.py --smoke
    python -I scripts/score_gold_standard.py --validate third_party_data/zhaojie-bench

For the neurology-table appendix, with real baselines:

    curl -sL -o hpa.zip https://www.proteinatlas.org/download/tsv/rna_single_cell_type.tsv.zip
    python -I scripts/hpa_profiles.py rna_single_cell_type.tsv <output_folder>
    python -I scripts/preflight.py --cell <output_folder>/hpa_neurona_excitatoria.json --panel neurologia

Three defects found by checking it, now fixed: `probe_decoder.py` read `sys.argv` on import
(anyone importing it with their own arguments got the first one taken as the model folder);
`verify_real_sign.py` could not find the neighbouring module because `python -I` does not put the
script's directory on `sys.path`; and `score_gold_standard.py --validate` with no folder died with an
`IndexError` instead of saying what was missing. **Checking that it runs from scratch is part of the
line**, not an extra: a script that only works the way it was launched once is not reproducible.

---

## Added on 6 Dec, with the GPU runs going

10. **For the direction of one gene, switching the model on adds nothing over the file.**
    (⚠ Corrected on 6 Dec and corrected again on 7 Dec: the original headline said the
    file **won**. Those runs went without the turn wrapper. With a properly formed prompt, 86.4 %
    the model against 88.0 % the file, p = 0.27: it matches it and does not improve on it. Below is
    the text as it was written, which is what the badly invoked batch measured.) The 70.6 %
    accuracy of the emitted sign against real K562 only makes sense beside its natural rival:
    reading the k562 decoder's `mean_delta_global`, without switching the model on, is right
    **79.0 %** of the time on the same genes, and in the 125 genes where emitted and prior disagree
    **the prior wins 81 to 44** (p = 0.0012). The gap does not close by demanding more runs per
    gene (−12, −8, −12 pt). `prior_vs_real.py`, `findings/prior-vs-emitted.md`.
11. **Norman's CRISPRa raises its own target: 355 of 361**, median percentile 0.999 against 0.544
    for a random gene (p = 2.9e-93). Preregistered criterion **calibrated against the random
    control**, not against a made-up number. It validates, in the opposite direction to Tian, the
    vector that the ceiling (+0.819), the validation against Google (ρ = +0.935) and the judgement
    of the sign all depend on. `control_activation_target.py`,
    `findings/control-activation-target.md`.
12. **The `cellgemma-bench` gold standard cannot tell a model from a constant.** Of its 20 pairs,
    13 expect "up": answering **always "up"** scores **13/20**, against 11/20 for CellGemma and
    8/19 for the mean-change reference. In the globin block, 6/8 against 5/8 and 2/8. The reference
    its table compares against is a negative constant and **cannot win** any of the 6 "up" pairs.
    Measured, **before** any run of ours existed.
    `findings/gold-standard-vs-a-constant.md`.
    - Immediate consequence: the **bar for our globin run is 6/8, not 2/8**, and the block only has
      resolution in the 2 `GATA1` pairs. Preregistered with that condition and with no pass/fail
      criterion, because the measurement cannot support one:
      `preregistrations/globin-gold-standard.md`.
13. **Gemma overflows in fp16.** The globin notebook failed with
    `CUDA error: device-side assert triggered` on the first call to `multinomial`, because it was
    using `bnb_4bit_compute_dtype=torch.float16` (NaN logits). The error is sticky and takes the
    whole session down with it. Fixed to bfloat16 — the exact configuration the 112 k562 runs came
    out of. The fix is in the repo's notebook, not just in the cell that was running.

## Added on 7 Dec (cold review of the whole repo, before publishing)

14. **Three obvious objections to results that do stand, measured and closed.** None of them was a
    new headline: they are the controls a reviewer would demand.
    - *Adjacency*: the identity null shuffled labels run by run, so it did not separate "same
      compound" from "neighbouring runs". Generation was round-robin (**59 of 59 consecutive runs
      are of different compounds**) and with fake labels of contiguous blocks of 6 the Success
      drops from **0.983 to 0.257**. `control_identity_adjacency.py`.
    - *Depth*: the obvious objection to the ceiling was that the neurons might be sequenced more
      shallowly. Tian 13,609 counts/cell and 4,521 genes; Norman 13,855 and 3,233 → **1.02x**, and
      the neurons detect **more** genes. `control_ceiling_depth.py`.
    - *Rank–baseline confounding*: the 85–91 % is a **counterfactual grid**, and in real runs rank
      and baseline go together (ρ −0.35 to −0.44). With the partial measured, **rank dominates
      anyway** (ρ 0.66–0.96 against 0.04–0.39). What is left is a label, not a refutation.
      `control_rank_baseline_confound.py`.
15. **And one fall of our own, number 16**: the finding that criticises another group's gold
    standard said the constant "**wins**" at 13/20 against 11/20 and that "it is not a tie",
    **with no test whatsoever**. Exact McNemar gives a bound of **p = 0.50**: they cannot be told
    apart. Corrected in the finding, on the front page and in the notes, with a script
    (`mcnemar_bound_gold_standard.py`). **Sixth lesson of the repo, and the most uncomfortable:** when
    judging other people's work, the bar is your own or higher; rule 1 applies to the word *wins*
    too.
