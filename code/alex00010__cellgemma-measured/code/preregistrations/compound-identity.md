# Preregistration — does the signature CellGemma predicts identify the compound?

**Written 5 Dec 2026 at 22:15, before generating a single run of the study.** It replaces the ATXN2
screen, which died in its own gate (see "Why" below).

---

## 0. Why the study is being changed

The previous study asked: *is CellGemma any use for finding drugs that lower ATXN2?* Its
preregistered gate said: **continue only if ≥ 40 of the 400 actives would be scorable**.

Measured on 5 Dec over **68 clean runs already on disk** (no GPU spent,
`run_reproducibility.py` and the notebook's own prior band):

| | |
|---|---|
| p (a gene in ATXN2's prior band gets named) | **0.024** |
| ATXN2 specifically | 1 of 68 runs (expected 1.6: not an anomaly) |
| projection to 800 compounds | ~19 scorable, ~**10 actives** |
| preregistered criterion | ≥ 40 actives → **STOP** |

And it is not ATXN2's fault. The probability of a gene being named depends on its rank in the prior,
and **not even the best possible band saves it**:

| prior rank | p per run | scorable actives of 400 |
|---|---|---|
| 1–50 | 0.159 | 64 |
| 101–200 | 0.094 | 37 |
| 401–800 | 0.045 | 18 |
| 1601–3200 (where ATXN2 lives) | 0.020 | 8 |

The most named gene of all, SFPQ, comes out in 36 of 68 runs (53 %). **No screen on a target gene
works with one run per compound**, whichever gene is chosen.

Second finding, from the same measurement: two replicates of the **same** compound share only **4 %**
of their upregulated genes (Jaccard 0.040), against 0.5 % between different compounds. There is
signal — eight times the background — but one run per compound is noise.

Those two numbers together say which study **does** fit: one that does not depend on a specific gene
and that uses several replicates per compound. That is what follows.

---

## 1. The question

**Does the transcriptional signature CellGemma predicts identify the compound that caused it?**

It is the sister question to the 4-bit batch's (*does it use the cell you describe or repeat its prior?*), but
from the chemical side: *does it use the drug you describe, or write more or less the same thing
always?*

It is answered as a **retrieval** problem, following the frame of
[Chem2Gen-Bench](https://arxiv.org/abs/2606.21109): given a run's signature, the candidate compounds
are ranked by similarity and the true one's position is read off. Its null is built by **permuting
the labels** with the similarities held fixed, and that is the one used here.

## 2. What gets generated

- **Phase A (main):** 10 compounds × 6 replicates = **60 runs**.
- **Phase B (cell ablation):** the same 10 compounds × 2 replicates, with the **baseline cell
  swapped** (K562's control instead of Tahoe's) = **20 runs**.
- Total **80 runs**, ~6.4 min each on a 2×T4 → ~8.5 h. It fits in a 12 h session.
- **Each run is saved to its own file as soon as it finishes.** The gate of 5 Dec was lost entirely
  because it wrote at the end and the GPU fell over halfway. That mistake is not repeated.

**The 10 compounds, fixed now:** the first 10 drawn by
`random.Random(20261205).sample(...)` from the frozen sample of 800 (sha256 `69247db87ad71614`), 5
actives and 5 inactives from the PubChem assay. The exact list is written to `compounds_used.json`
**before** generating, and its sha256 is checked at analysis time.

*(Corrected at 22:25, before generating anything: the first version included the 3 compounds we
already had from the 4-bit batch — 17-AAG, digoxin, panobinostat — to compare bf16 against 4-bit. That does not
work: those runs use another protocol (k562 dataset and the drug name) and not this one's (tahoe and
SMILES), so the comparison would mix quantisation with protocol. That comparison drops out of the
list in section 6.)*

Generation protocol, identical to the screen's: `do_sample=True, temperature=0.7`, ceiling **4,096**
tokens, `tahoe` decoder, the model card's prompt.

## 3. The measurement

For each run the list of upregulated (`+GENE`) and downregulated (`-GENE`) genes is extracted.

1. **Degenerate** runs are discarded: sign alternation ≥ 0.95 (alternating loop) or a monotone
   single-sign list with ≥ 500 tokens and no stop token. Both failure modes are documented and
   counted separately; they are never imputed.
2. Similarity between two runs = **Jaccard of the upregulated genes** (the downregulated one and the
   signed union are also reported, as declared secondary analyses).
3. For each run *q*: the 10 compounds are ranked by *q*'s mean similarity with the **other**
   replicates of each compound (never with itself). Let *r* be the true compound's rank, with
   averaged ties:
   - **Success** = 1 − (r − 1)/9  (0.5 = chance, 1 = always first)
   - **MRR** = 1/r
4. **Length control, validated on 5 Dec before generating:** a compound that always made longer lists
   would have trivially more similar replicates. Checked in synthetic data (10 compounds with their
   own typical length from 30 to 1,500 genes and random genes, with no identity signal at all):
   Success 0.474 with p = 0.70. The Jaccard, by dividing by the union, absorbs length and **gives no
   false positive**. Even so, the median length per compound is reported.
5. **Null:** 10,000 permutations of the compound labels with the similarities held fixed
   (Chem2Gen-Bench's construction). From that come the p value and the null's interval.

## 4. What decides, written before seeing it

| result | reading |
|---|---|
| Success **≤ null** (p ≥ 0.05) | The model does **not** use the drug: it writes its prior. A clean negative answer to question 2. |
| Success > null with p < 0.05 but **< 0.65** | There is real chemical signal but small; **no use for screening** (the true compound does not even land, on average, in the top third of 10). This is the result we expect from what has been measured so far. |
| Success ≥ **0.65** and p < 0.05 | Usable chemical signal. Then — and only then — it makes sense to propose a screen again, with replicates. |

**The effect size is always reported, not just the p value.** With 60 runs, a small p can accompany a
useless effect; that happened to us tonight and it is exactly what the 0.65 threshold measures.

**Phase B, declared separately:** Success with the correct cell is compared against Success with the
swapped cell.
- If it **does not fall**: the model predicts the compound without looking at the cell → question 1
  (the 4-bit batch's) is damaged, and that has to be said.
- If it **falls a lot**: cell and drug combine, which is what the model promises.
- If **the compound's identity is not recovered in either**: there is nothing to ablate.

## 5. What this study does NOT say

- It does not say whether the signatures are biologically correct. There is no gold standard:
  Tahoe-100M, SciPlex 3, EmeraldBay and LINCS L1000 are **inside the model's fine-tuning**
  (`model/README.md`), so comparing against them would be circular. This design avoids it entirely:
  **it uses no external label**, only the compound's identity, which is ours.
- It says nothing about ATXN2.
- 10 compounds are not chemical space. It is a lower bound on what the model distinguishes.

## 6. Things noted in passing (they are not the result)

Rate of degenerate runs and of lists truncated at 4,096 tokens, in bf16 (the stop-reason question is
about this), and list length.

---

**Seed:** 20261205. **Analysis:** `analysis_identity.py`, written and validated on synthetic data
**before** looking at a single real run.

---

## 7. Amendment of 5 Dec at 22:35 — before any phase B run exists

**Why.** I applied the analysis to the earlier 4-bit data (another protocol, as a preview only): Success
**0.973** with 3 compounds, and 1.000 dropping DMSO. If phase A comes out at the ceiling — and it
looks like it will — **phase B as written measures nothing**: a Success of 1.0 with the correct cell
and 1.0 with the swapped one does not distinguish "the cell does not matter" from "the task is too
easy". A ceiling is not a result.

**What changes.**

1. **Phase B's main reading becomes continuous, with no ceiling.** Within each compound, three
   median similarities are compared (Jaccard of upregulated genes):
   - `S_same`: two replicates of the compound, both with the **correct** cell.
   - `S_swapped`: one replicate with the correct cell and another with the **swapped** cell.
   - `S_others`: replicates of **different compounds** (the floor).

   and the statistic is the **relative drop**:

   > **drop = (S_same − S_swapped) / (S_same − S_others)**

   **0** = swapping the cell does not alter the signature: the model holds on to the drug's text and
   the cellular context barely intervenes. **1** = swapping the cell is as big as swapping compound.
   It is given with a bootstrap interval over the 10 compounds (compound as the unit, 10,000
   resamples, seed 20261205). Reading declared now: **< 0.2** the cell barely intervenes; **> 0.6**
   it weighs as much as the drug; in between, both count.

   Success with the swapped cell is still reported, but as a **secondary**, with the ceiling warning
   written beside it.

2. **Phase B rises from 2 to 4 replicates** (10 compounds × 4 = 40 runs instead of 20), so that
   comparison has precision. Study total: **100 runs, ~10.6 h.** Nothing needs interrupting: the
   script is resumable and phase B comes last, so it is enough to change the constant and rerun the
   cell; what is done is skipped. If the session ends earlier, replicates 3 and 4 of phase B are lost
   and the design reverts to 2, which is the original.

3. **Phase A's 0.65 threshold does not move**, even though it now looks easy to beat. It was written
   before looking at anything and it stays; if it comes out at 1.0, what is reported is "at the
   ceiling", not an impressive number.

What this amendment does **not** touch: the 10 compounds (frozen, sha256 `1103b171349acb63`), the
generation protocol, the degeneracy filter, or the permutation null.

---

## 8. Amendment of 5 Dec at 22:45 — the degeneracy filter was wrong

**What happened.** the first batch came out like this: `+HSP90AA1 -NDRG1 +RPS17 -RAB1A …`,
alternation **1.00**, 4,096 tokens, no stop token. Under the criterion written in §3 (alternation
≥ 0.95 = degenerate loop) **all 80 runs of the study would have been thrown away**. But they are not
loops: that run has **1,778 distinct genes out of 2,048**. In the tahoe protocol the model
**interleaves up and down by rank**, so alternating is its normal format, not a failure.

And the error was older: that criterion had discarded **10 runs of the old data that were good**
(54–83 % distinct genes), **panobinostat entirely** among them. Hence "panobinostat gave empty
lists": it did not — I was throwing them away.

**What changes, and why these values.**

1. **Degenerate = repeats genes**, not = alternates signs. Criterion: **fewer than 50 % distinct
   genes**. A real loop repeats the same handful of genes; this format does not.
2. **The signature becomes the first 200 genes emitted, with their sign** and with no gene repeated.
   Measured on the old data, comparing alternatives:

   | signature | usable runs | Jaccard within / between | Success |
   |---|---|---|---|
   | whole set of upregulated | 43 | 0.071 / 0.020 (3.5×) | 0.977 |
   | **top 200 with sign** | **55** | **0.212 / 0.013 (17×)** | **0.988** |
   | top 200 without sign | 55 | 0.216 / 0.026 (8×) | 0.976 |
   | top 100 with sign | 66 | 0.123 / 0.010 (12×) | 1.000 |

   Top 200 with sign keeps more runs and separates far better.
3. **The ceiling drops from 4,096 to 1,024 tokens.** It does not touch the measurement: generation
   goes left to right, so **the first 200 genes are identical whether it is cut at 1,024 or at
   4,096**. What changes is the cost: the first batch took **24.7 min for 2 runs** (12.35 min each,
   not the 6.4 estimated), which gave 16.5 h for 80 and did not fit in the 12 h session. At 1,024 it
   is ~3 min per run: **100 runs in ~5 h**.
4. The 2 runs already done at 4,096 **still count** and are not repeated, precisely because of
   point 3.

**This is a change of criterion made after seeing data, and it has to be said so.** No hypothesis and
no threshold has been moved: what has been corrected is a **broken measuring instrument**, which
discarded 100 % of the runs by mistaking the output format for a failure. The evidence that forces it
(1,778 distinct genes out of 2,048) is above and is verifiable.

---

## §9 Amendment of 5 Dec 2026, 23:35 — the ORDER of the queue, not the design

**What changes:** the queue did the **60 phase A runs and then the 40 of phase B**
(`identity_gpu.py:108-114`). Now the two phases go **interleaved replicate by replicate**:
replicate 0 of A, replicate 0 of B, replicate 1 of A, replicate 1 of B…

**What does NOT change:** the set of 100 runs, the 10 compounds, the replicates (6 and 4), the 1,024
ceiling, the signature, the degeneracy filter, the metrics or the null. **The preregistered analysis
is the same.** Only the minute at which each run executes changes.

**Why:** with the old order, phase B did not start until run 61 (~01:30). A crash before then — and
tonight one session has already fallen once and another a second time — would have left **only phase A**, which is
exactly the question three third parties have already answered (`dsugurtuna` AUROC 1.000,
`irshad0819` 8 % vs 77 %, `sunpunggi1/auditcell` 12/12). Phase B (B3, whether the identification
survives swapping the baseline cell) is **the only one of the three with no owner** among the 90 repos
surveyed. The old order put the only valuable thing last, behind the replicable one.

**When each thing becomes readable under the new order** (simulated before touching anything, at
2.8 min/run):

| replicate complete in BOTH arms | runs more | approx. time |
|---|---|---|
| 0 | 10 | ~00:05 |
| 1 | 22 | ~00:35 |
| 2 | 42 | ~01:35 |
| 3 | 62 | ~02:30 |

With the old order, replicate 0 of phase B was not there until **01:56**.

**Safeguard against tuning n with the data in view:** this amendment is written **without having
computed a single similarity from tonight's data**. The 18 runs already done are kept (the filename is
`r_<cid>_<condition>_<replicate>.json`, it does not carry the order, and the resume filters by name).
If in the end it has to stop before 100, **the real n will be declared, and that the stop was for
time and not for what the numbers said**.

**Execution:** kernel restart (to free both T4s' memory before reloading the model), cell replaced
and relaunched at 23:33. Checked in the cell's output: list sha256 `1103b171349acb63`, model loaded in
4 s, contexts of 1,000 genes, **"82 runs to do of 100"** — exactly what the simulation predicted (18
done + 82). The "~8.7 h" it prints is the old constant of 6.4 min/run; at the real rate it finishes
around 03:20.

---

## §10 Amendment of 6 Dec 2026, 00:25 — the ceiling went back to 4,096 through a mistake of mine, and ceilings got mixed

**What happened.** §8 lowered the ceiling from 4,096 to 1,024, but that change **was only made in the
the notebook cell and never saved to `notebooks/identity_gpu.py`**, which stayed at `TOKENS = 4096`. When
that file was re-pasted at 23:33 to reorder the queue (§9), the ceiling went back to 4,096 without my
noticing. The pace gave it away: phase B's first batch took **22 min** instead of ~5.6, and one run
came out with **3,647 tokens**, impossible with a ceiling of 1,024.

**What has been done.** `TOKENS = 1024` now written in the repo's file, with the warning beside it,
and a **homogeneity guard** in the cell itself: on resuming, any saved run whose `max_new_tokens` is
not the current one is deleted and redone. That way the resume cannot mix two ceilings again, whatever
happens to the file.

**And the guard found more than I thought.** It was not 2 out-of-spec runs, it was **4**: tonight's
two phase B runs plus `r_46903135_normal_0` and `r_16745861_normal_0`, which came from before §8. So
**the batch of 18 I took to be homogeneous at 1,024 already had two runs at 4,096**, and I would have
analysed it without knowing. 16 valid are left and 84 to do.

**What this costs and what it does not.** The signature is the first 200 genes with their sign and is
built left to right, so it is independent of the ceiling **as long as the run reaches 200 distinct
genes**; on that count the damage would have been small. But `tokens` and `termino` do depend on the
ceiling, and the degeneracy filter uses length, so mixing ceilings contaminates the filter. Redoing
the 4 is cheaper than reasoning over mixed data.

**A fact that matters for the gold standard, and I did not expect it.** With a ceiling of 4,096 both
phase B runs **finished on their own** (605 and 3,647 tokens, `termino: true`), whereas at 1,024 none
of the 18 did. It confirms that the fetal globin batch for `cellgemma-bench` needs a high ceiling, and
gives the measure: at 4,096 it costs ~11 min per run, not 2.8.

**New schedule:** 84 runs at ~2.8 min ≈ **4 h**, finishing around 04:20.

**Lesson, and it is about process:** an amendment applied only where it executes and not in the repo's
file is not an amendment, it is a trap waiting. The homogeneity guard is what turns the preregistration
into something the code enforces.

### Correction to amendment 9 (6 Dec 2026, 00:35): the interleaved queue is NOT running

Checked against the files already saved, not against the code. The 18 runs done come out in this
order: **the 10 of `normal` rep 0, and then those of `normal` rep 1**. With §9's interleaved queue
there would have been 10 of `normal` rep 0 and then 10 of `cell_swapped` rep 0. All carry
`max_new_tokens` 1024 and 17 of 18 have `termino` false (they are cut at the ceiling).

**What is running is the old queue: the 60 of phase A first and the 40 of phase B last.**
`notebooks/identity_gpu.py` does have the interleaved queue; the cell does not. It is **the same error
as amendment 10**, one day later: the amendment was written in the repo and the paste that restored
the 1,024 ceiling came from a copy predating §9, which wiped it out. It confirms amendment 10's lesson
and the memory `enmienda-solo-en-la-celda-es-trampa`: **until it is checked against the data, a
protocol amendment is not applied.** What has to be checked is not that the repo's file is right, but
that the runs coming out behave as the amendment says.

Consequences, without touching anything:
- The preregistered design is still valid: the signature is the first 200 genes, independent of the
  ceiling, and phase B arrives all the same, just at the end. Measured pace 5.6 min/run since 22:46 →
  phase B starts around **04:20** and the 100 finish around **08:05**.
- The risk amendment 9 was meant to cover is open again: **if the GPU session falls before 04:20,
  B3 (the baseline cell's role) is left with zero runs**, because everything done would be of a single
  condition. With the interleaved queue, whatever survived would be balanced.
- The 1,024 ceiling is **not touched**: the 18 runs are homogeneous and the signature does not depend
  on the ceiling. But with `termino` false in 17 of 18, **this batch cannot be scored with the gold
  standard** of `score_gold_standard.py` (which discards cut runs). The number against the literature's
  truth needs its own high-ceiling batch, which is already pending item 4.

**Decision (6 Dec, 00:45): do NOT touch it. Leave it running with the old queue.** Reasons, in order of
weight: (1) at the measured pace the 100 finish around 08:05, within the session's window, and it has
not stalled in 95 min; (2) **the bad scenario does not lose B3 for ever**: the phase A runs stay on
disk and the resume guard respects them, so phase B is 40 runs (~3.7 h) that can be run on their own
another day, which disarms almost all the insurance's value; (3) both of tonight's mistakes came from
touching a running protocol in the small hours, and that notebook has already
hung once. The cost of getting it wrong now is the whole session; the cost of doing nothing is, at
most, a second sitting.
If by tomorrow morning phase B has not started (it should around 04:20), **that is the signal** to run
it separately with the repo's corrected cell, which does carry the interleaved queue.

### Correction to the correction (6 Dec, 01:25): amendment 9 IS running

**I was wrong at 00:35 and the section above is mistaken.** At 00:26 `cell_swapped` runs of
replicate 0 started coming out, in batches of 2 every 5 min. The interleaved queue works.

What actually happened, read off the arrival times:
- until 23:31, with the old queue: 8 `normal` rep 0 runs and 8 `normal` rep 1, all at 1,024;
- at 00:21, the two `normal` rep 0 runs the homogeneity guard had deleted for being at 4,096 (46903135
  and 16745861), redone;
- from 00:26, `cell_swapped` rep 0: the interleaved queue, which had already skipped the ones done.

**Why I was wrong:** I saw the order "10 of rep 0 and then 8 of rep 1" and read it as proof of the old
queue. It was not. That order is also produced by the INTERLEAVED queue when it resumes over a `hechos`
list built earlier, under the old queue: it skips what is done and carries on where it should. Both
hypotheses predicted the same thing, and I picked one. **The right check was to read the queue of the
cell that is running, or to wait one more batch**; not the order of the files, which does not
discriminate.

Lesson, which is almost the opposite of amendment 10's and both have to be kept: checking against the
data is necessary, but **a datum compatible with two hypotheses decides neither**. Saying "it is wrong"
on that basis costs exactly as much as saying "it is right" without looking.

Consequences: the risk that worried me (the session falling before 04:20 and B3 being left with no
data) **does not exist**: B3 has been answered since 00:26. The decision to touch nothing is still the
right one, for a different reason. The 100 finish all the same around 08:00.
