# Evaluation protocol

Binding from 2026-09-23. It replaces every earlier habit of judging a
candidate by a correlation.

## 1. The only admissible verdict is a leaderboard metric

A candidate predictor is never accepted or rejected on the strength of a
correlation, a sign accuracy, a Pearson on the top-200, or any other proxy.
Those quantities measure something adjacent to the task and have been wrong
about it repeatedly:

* L1000 was closed on a profile correlation of 0.009 against a null of 0.011.
  That number says nothing about whether its **gene sets** overlap the
  reference's significant set, which is what `jac` pays for.
* The K562+HCT116 consensus has a **higher** ρ than K562 alone (0.061 against
  0.049) and scores **0.018 worse** under the metric suite.
* Zero-shot STATE is poor on everything correlation-like — `pds` 0.27,
  `nmae` −0.13 — and beats us on `jac` by 0.34.

A proxy may be used to *screen* a large space cheaply. It may never close a
question.

## 2. The standard measurement

Every candidate is turned into a profile pool and run through one command:

```
src/stage10_submission.py --line jurkat --profiles <pool> --profile-scale 1.0 \
    --dispersion 0.0 --least-essential 0.3 --n-perts 300 --cells 400 \
    --raw-counts --skip-eval --emit-seed {11,12,13}
BUNDLE=data/proc/ce2/jurkat_bundle_le30 src/ce2_pipeline.sh jurkat le30_s1.0 <tags>
```

* **Least-essential 30%** of the Jurkat panel, because the challenge's 300
  targets are non-essential (DepMap median +0.099) while a screen's
  best-covered genes are the opposite.
* **Dispersion-0 emission at ×1**, the configuration the leaderboard selected.
* **Three emission seeds, compared on the mean.** A single run resolves nothing
  below 0.015 on the overall or 0.05 on `pds` (Part 6 of the audit).


### 2a. Amendments of 2026-09-25

* Every candidate is scored on **both** harnesses, `jurkat_bundle_le30` and
  `hepg2_bundle`, because contexts B and C are epithelial and the two lines
  have already disagreed on the sign of one change (the cross-line operator,
  Audit 9.1.1).
* The `mse` member is reported **unclamped**, as the ratio
  `expr_mse_unbiased_capped_norm` from `agg_results.csv`, alongside the scaled
  value. The clamped value is 0 for every configuration we have ever run and
  carries no information (Audit 9.1.3).
* The local overall is not reported. Members are compared one by one against
  the base.

### 2b. Amendment of 2026-09-27: the H1 platform harness

* **Donor and pool decisions are screened first on the VCC 2025 H1 screen**
  (`src/stage57_h1_bench.py`), the only data on the board's own CRISPRi +
  10x Flex platform. It is pds on pseudobulk with panel-gene exclusion and a
  paired bootstrap over targets; a candidate whose 95 % interval against the
  shipped pool excludes zero is a submission candidate. It reproduced both
  board nulls the Jurkat harness got wrong (centring, `plus` → `plus2`).
* The two cell-eval2 harnesses remain the check on everything else (the DE
  members, the unclamped `mse` ratio, amplitude), now both least-essential:
  `jurkat_bundle_le30` and `hepg2_bundle_le30`. The old `hepg2_bundle`
  (56.5 % essential targets) is retired.
* A pool scored on a harness never contains that harness's own line.
* cell-eval2's "scored WITHOUT exclusion" warning on these harnesses is its
  benign case (the gene is absent from the gene space); unresolved targets
  score lower, not higher (Audit 11.1).

## 3. Reading the result

| member | local noise (std) | transfers to the board? |
|---|---|---|
| `pds` | 0.019 | **yes** — `board = 1.111 × local − 0.395`, r = 0.9988 over five configurations, residual std 0.0034 |
| `jac` | 0.0005 | weakly, and the local scale is not the challenge's |
| `fid` | 0.005 | **no** — wrong sign twice |
| `reach` | 0.019 | no |
| `nmae` | 0.017 | no |
| `mse` | 0 | clamped at 0 for anything we can build |

So the decision rule is:

1. **`pds` decides.** It carries 87% of our leaderboard score and it is the one
   member with a validated local-to-board mapping. A candidate that lowers
   local `pds` is rejected regardless of what it does elsewhere.
2. A candidate that raises local `pds` by more than 0.05 is a submission
   candidate.
3. `jac` may break a tie when `pds` is unchanged within noise, because its
   measurement noise is negligible — but its *size* must be converted through
   both anchor sets before it is believed (`src/stage45_project.py`), since the
   local `jac` span is 0.22 against the challenge's 0.37 and the local `fid`
   span is 0.64 against the challenge's 0.30.
4. No submission on a margin under 0.02 overall.

## 4. What this protocol cannot do

It cannot rank two candidates that differ only in the DE members, because
those do not transfer. When a change is structural rather than statistical —
replacing a trained model with a measured profile for 31 targets, say — the
proxy has no power and the decision is made on the mechanism, stated as such.

## 5. Sources ruled out by decision, not by measurement

**L1000 / LINCS is not to be used**, and the reason given is specific: its
RNA-seq-like genes are inferred, not measured. The platform reads 978 landmarks
and computes the other ~12,000 from them, and those values are not good enough
to build on. The 15 GB Phase 1 download was deleted; do not propose it again.

**The same objection rules out imputing genes ourselves.** Filling the 2,830
genes the K562 screen does not read by regressing them on the 7,093 it does is
the identical construction. Fitted on 14,206 genome-wide perturbation profiles
and tested on held-out perturbations it reaches R2 +0.052 and **sign agreement
0.538** — a coin flip. The branch is closed.

What replaces it is a measured value: when a gene is missing from one screen's
readout, take it from a screen that actually measured it. Orion reads all 9,923
genes the scorer can call in context A, against K562's 7,093.


## 6. Branches closed by measurement (2026-09-26)

Do not re-propose these without new data; each was closed on `pds`, the member
that decides, and the evidence is in Audit Part 10.

* **Transfer operators, all of them.** Cross-line loses on Jurkat (−0.032
  overall), on HepG2 (−0.096 `pds`, three seeds) and on the board (−0.099
  `pds`). The same-line operator on context A, the one configuration Stage 37
  left standing, loses on the board by about 0.21 of `pds` on that context.
  An operator buys direction fidelity and sells perturbation discrimination;
  at 87% of the score that trade cannot win.
* **Per-gene reweighting of the transferred profile.** Within-K562 coherence,
  cross-line reliability slopes pooled over three donors, and the same slopes
  from RPE1 alone all lower `pds` and all *raise* the unclamped `mse` ratio
  they were meant to lower (1.90 → 2.9, 2.9, 4.4). Three for three, wrong sign
  on the target member.

* **CRISPRi cis-spreading amplification** (Audit 11.2): the lookup already
  carries the neighbour knockdown; amplifying or flooring it is a wash.

What has ever gained on the board is replacing an absent or modelled value with
a measured one — and, from 27 September, averaging more measured screens:
the centred seven-screen ensemble `ens7n` gained +0.0286 (Audit 11.6). Presentational changes to an existing
profile are 2 for 16 and both of the two were that same replacement.
