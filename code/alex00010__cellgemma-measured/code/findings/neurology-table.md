# Which neurology genes can you ask CellGemma about?

> **Correction, 6 Dec 2026 — do not quote the appendix percentiles on their own.** The measure
> "percentile of |mean_delta_global|" used by the 13-decoder appendix and by the second half of
> the neural-baseline appendix **is confounded with expression**: a gene's |delta| percentile is
> close to its expression percentile (Spearman +0.53 in k562, +0.57 in tahoe, +0.71 in a neuron
> vector). With expression controlled, the "74–92 own tissue vs 11–62 neural" contrast flattens
> to 38–72: k562 own 92.2 → 66.3; tahoe own 78.5 → 72.1; tahoe neural 52.3 → 66.7. Measured in
> [brain-decoder.md](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/brain-decoder.md), which also builds the brain vector that was missing.
> **What survives and what does not is set out there.**

The only two control cells the model ships:

- **tahoe** — A549, lung adenocarcinoma. 33 runs of ours.
- **k562** — K562, myeloid leukaemia. 94 runs of ours.

The prompt carries **only the 1,000 most expressed genes** of the cell. A gene below that cut is
never read from your cell: the model gives it the dataset's mean change, the same for every
perturbation.

## Background curve: how often a gene is named, by rank band

| band | tahoe | k562 |
|---|---|---|
| 1–50 | 32.3 % (53 genes) | 32.0 % (51 genes) |
| 51–100 | 26.4 % (58) | 30.4 % (49) |
| 101–200 | 27.9 % (107) | 23.1 % (111) |
| 201–300 | 28.4 % (99) | 16.5 % (114) |
| 301–500 | 23.3 % (189) | 13.7 % (188) |
| 501–700 | 19.9 % (232) | 12.1 % (215) |
| 701–1000 | 17.8 % (417) | 9.3 % (416) |
| outside the 1,000 | 4.2 % (18,565) | 2.6 % (17,094) |

## The panel, gene by gene

`—` = not expressed in that cell: there is nothing to ask. `out` = expressed, but below the
1,000-gene cut.

| group | gene | tahoe rank | tahoe named | k562 rank | k562 named | verdict |
|---|---|---|---|---|---|---|
| Dementias | APP | 148 | 7/33 | — | — | **yes (tahoe)** · 21 %, 10 runs to see it once |
| Dementias | PSEN1 | 568 | 5/33 | 2927 (out) | 0/94 | **yes (tahoe)** · 15 %, 15 runs |
| Dementias | APOE | — | — | 118 | 22/94 | **yes (k562)** · 23 %, 9 runs |
| Dementias | MAPT | 3206 (out) | 6/33 | — | — | **memory** · 18 % in tahoe, outside the window |
| Dementias | GRN | 3206 (out) | 4/33 | 2191 (out) | 11/94 | **no** · rarely named (4/33 tahoe) |
| Dementias | TARDBP | 5444 (out) | 5/33 | 2191 (out) | 9/94 | **memory** · 15 % in tahoe, outside the window |
| ALS / motor neuron | SOD1 | 4109 (out) | 9/33 | 243 | 16/94 | **memory** · 27 % in tahoe, outside the window |
| ALS / motor neuron | FUS | 1835 (out) | 10/33 | 254 | 11/94 | **memory** · 30 % in tahoe, outside the window |
| ALS / motor neuron | VAPB | 3206 (out) | 0/33 | 4065 (out) | 1/94 | **no** · rarely named (1/94 k562) |
| ALS / motor neuron | OPTN | 318 | 9/33 | — | — | **yes (tahoe)** · 27 %, 8 runs |
| Ataxias / polyQ | ATXN1 | 651 | 12/33 | — | — | **yes (tahoe)** · 36 %, 6 runs |
| Ataxias / polyQ | ATXN2 | 507 | 5/33 | 2927 (out) | 6/94 | **yes (tahoe)** · 15 %, 15 runs |
| Ataxias / polyQ | ATXN3 | 2632 (out) | 0/33 | — | — | **no** · rarely named (0/33 tahoe) |
| Ataxias / polyQ | ATXN7 | 3206 (out) | 7/33 | 4065 (out) | 5/94 | **memory** · 21 % in tahoe, outside the window |
| Ataxias / polyQ | HTT | 2207 (out) | 0/33 | 1431 (out) | 2/94 | **no** · rarely named (2/94 k562) |
| Ataxias / polyQ | FXN | 5444 (out) | 0/33 | 4065 (out) | 13/94 | **no** · rarely named (13/94 k562) |
| Ataxias / polyQ | ATM | 651 | 10/33 | 4065 (out) | 1/94 | **yes (tahoe)** · 30 %, 7 runs |
| Parkinson | SNCA | 5444 (out) | 1/33 | — | — | **no** · rarely named (1/33 tahoe) |
| Parkinson | PRKN | 4109 (out) | 8/33 | — | — | **memory** · 24 % in tahoe, outside the window |
| Parkinson | PARK7 | 3206 (out) | 3/33 | 220 | 11/94 | **no** · rarely named (11/94 k562) |
| Parkinson | VPS35 | 651 | 0/33 | 651 | 2/94 | **no** · rarely named (2/94 k562) |
| Parkinson | ATP13A2 | 5444 (out) | 0/33 | 4065 (out) | 2/94 | **no** · rarely named (2/94 k562) |
| Epilepsy / channels | DEPDC5 | 2632 (out) | 1/33 | — | — | **no** · rarely named (1/33 tahoe) |
| Neuromuscular | PMP22 | 1341 (out) | 3/33 | — | — | **no** · rarely named (3/33 tahoe) |
| Neuromuscular | MFN2 | — | — | 4065 (out) | 0/94 | **no** · rarely named (0/94 k562) |
| Demyelinating / leukodystrophies | MBP | 2632 (out) | 11/33 | — | — | **memory** · 33 % in tahoe, outside the window |
| Demyelinating / leukodystrophies | GALC | 5444 (out) | 0/33 | 4065 (out) | 1/94 | **no** · rarely named (1/94 k562) |
| Neurocutaneous / tumours | NF1 | 99 | 19/33 | 4065 (out) | 0/94 | **yes (tahoe)** · 58 %, 3 runs |
| Neurocutaneous / tumours | NF2 | 4109 (out) | 1/33 | 2927 (out) | 0/94 | **no** · rarely named (1/33 tahoe) |
| Neurocutaneous / tumours | TSC1 | 1156 (out) | 1/33 | 1773 (out) | 2/94 | **no** · rarely named (1/33 tahoe) |
| Neurocutaneous / tumours | TSC2 | — | — | 4065 (out) | 8/94 | **no** · rarely named (8/94 k562) |
| Neurocutaneous / tumours | VHL | 5444 (out) | 5/33 | 2927 (out) | 0/94 | **memory** · 15 % in tahoe, outside the window |
| Neurocutaneous / tumours | PTEN | 739 | 1/33 | — | — | **no** · rarely named (1/33 tahoe) |
| Neurocutaneous / tumours | EGFR | 1835 (out) | 8/33 | — | — | **memory** · 24 % in tahoe, outside the window |
| Vascular / prion | COL4A1 | 4109 (out) | 5/33 | — | — | **memory** · 15 % in tahoe, outside the window |
| Vascular / prion | PRNP | 4109 (out) | 7/33 | — | — | **memory** · 21 % in tahoe, outside the window |
| Metabolic / lysosomal | HEXA | 3206 (out) | 0/33 | 2191 (out) | 5/94 | **no** · rarely named (5/94 k562) |
| Metabolic / lysosomal | IDUA | 5444 (out) | 1/33 | — | — | **no** · rarely named (1/33 tahoe) |
| Metabolic / lysosomal | NPC1 | 219 | 15/33 | — | — | **yes (tahoe)** · 45 %, 4 runs |
| Metabolic / lysosomal | ATP7B | 4109 (out) | 1/33 | 2191 (out) | 2/94 | **no** · rarely named (1/33 tahoe) |
| Metabolic / lysosomal | POLG | 5444 (out) | 5/33 | 4065 (out) | 2/94 | **memory** · 15 % in tahoe, outside the window |
| Cell-type markers | NEFL | 4109 (out) | 7/33 | — | — | **memory** · 21 % in tahoe, outside the window |
| Cell-type markers | TUBB3 | — | — | 4065 (out) | 11/94 | **no** · rarely named (11/94 k562) |

The following **36 of the 79** are not expressed in either cell, so there is nothing to
ask about them in A549 or K562: PSEN2, C9orf72, TREM2, SMN1, CACNA1A, LRRK2, PINK1, GBA, SCN1A, SCN2A, KCNQ2, KCNT1, GABRA1, DMD, MPZ, GJB1, CHRNA1, DYSF, CAPN3, PLP1, ABCD1, ARSA, AQP4, MOG, IDH1, MGMT, NOTCH3, TTR, HTRA1, TFEB, GFAP, OLIG2, RBFOX3, AIF1, SNAP25, SYP.

## Count

- **can be asked** (named, and your cell was read): **9 of 79** — APP, PSEN1, APOE, OPTN, ATXN1,
  ATXN2, ATM, NF1, NPC1.
- **answers from memory** (named without your cell being read): **13 of 79** — MAPT, TARDBP,
  SOD1, FUS, ATXN7, PRKN, MBP, VHL, EGFR, COL4A1, PRNP, POLG, NEFL.
- **cannot be asked** (not expressed, or almost never named): **57 of 79**.

How to read the three verdicts: **"yes (X)"** means the gene is among the 1,000 most expressed of
that cell, so **its value in your cell does enter the prompt**, and the model names it often —
the only case where the answer can be about your experiment rather than about its training.
**"memory"** means the model names it but the gene is below the 1,000 cut, so **its value in your
cell was never read**: whatever it says comes from the training prior. These are the dangerous
ones — a normal-looking answer that does not depend on your experiment. **"no"** means either not
expressed in that cell, or named in under 15 % of runs.

## Limits, and they are large

1. **Neither cell is neural.** The model ships control cells only for `tahoe` (A549, lung
   adenocarcinoma) and `k562` (myeloid leukaemia). This table says what can be asked **in a lung
   and in a leukaemia**, not in a neuron. That is why the cell-type markers (GFAP, SNAP25, SYP,
   RBFOX3) and almost all of epilepsy drop out at once: in those cells those genes are not
   transcribed.
2. **The frequencies come from our runs** — 33 in tahoe, 92 in k562, with different compounds and
   token caps. A coarse rate, not a calibrated one: a gene at 5/33 could be anywhere between 5 %
   and 32 %.
3. **The prompt rank is cell 0's** of each dataset. Across the 100 control cells a gene's rank
   moves, and a gene near the cut will sometimes enter and sometimes not.
4. **Naming is not getting it right.** This table only says whether the model can talk about the
   gene. Whether what it says is true is a separate question, and there the field has already
   measured that it does not beat the training-set mean (four independent groups, 5 Dec 2026).
5. A gene being in the window **does not guarantee** the model uses its value — only that it had
   it in front of it. That is what [cell-swapped.md](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/cell-swapped.md) measures.

**Method.** `neurology_table.py`, CPU only. The rank is the gene's rank in the control cell that
goes into the prompt (`try_model.celula_control`, the same 1,000-gene cut `construir_prompt` uses).
The frequency is how many of our runs for that cell name the gene, counted once per run. The
background curve is fitted on **all** genes of the cell, not on the panel's.

---

## Appendix (6 Dec 2026): none of the 13 decoders is neural

From the 13 decoders' `mean_delta_global.json`, CPU only.

At first `l1000` looked neural: PLP1 1.16, SOX2 0.68, SYP 0.50, NEUROD1 0.48, while the other 12
never passed 0.30 on any marker. **It is a scale artefact.** `l1000`'s median |delta| is
**0.2894**, two orders of magnitude above the rest (0.0005 to 0.0067): it lives in LINCS
log-fold-change space, not in the single-cell decoders' residual space. Put in percentiles of its
own distribution, `l1000`'s 14 neural markers land at the **66th percentile** — the middle of the
pile. In `tisch` they land at 53.6 and in `tahoe` at 43.4.

| decoder | genes | median \|delta\| | percentile of the neural markers |
|---|---|---|---|
| l1000 | 11,923 | 0.2894 | 66.4 % |
| tisch | 18,542 | 0.0067 | 53.6 % |
| vcc | 18,080 | 0.0043 | 48.8 % |
| tahoe | 19,720 | 0.0009 | 43.4 % |
| k562 | 18,238 | 0.0033 | 15.9 % |

It fits the dataset names, which are public: A549, K562, HepG2, Jurkat, RPE1, CD8 lymphocytes
(`dong`), tumour atlas (`tisch`), LINCS (`l1000`). **There is no neuron, no astrocyte, no
microglia in any of them.**

**Lesson**: before celebrating a large number from another decoder, look at that decoder's scale.
It is the same trap as the ~0 deltas in [sign-decoder-artefact.md](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/sign-decoder-artefact.md).

---

## `preflight.py`: the check, for any gene and any cell (6 Dec 2026)

The table above is the neurology panel in the two cells the model ships. `preflight.py` is the
same for **your** panel and **your** cell, standalone: numpy only, no GPU and none of the 15 GB of
weights. It reads `controls_sample.json` and `decoders/<ds>/mean_delta_global.json`.

```
python -I scripts/preflight.py --cell tahoe --panel neurologia
python -I scripts/preflight.py --cell k562  --genes APP,ATXN2,MAPT,SOD1
python -I scripts/preflight.py --cell mi_pseudobulk.json --decoder parse --genes @genes.txt
```

It exits with **code 1 if no gene of the panel enters the window**, so it works as a gate in a
script or in CI: if the model cannot see your genes, the screen does not start.

Two things it found on its first real run:

**1. In monocytes, the neuroinflammation genes are outside the window.** With the 4,292
classical-monocyte baseline from `cellgemma-bench`: `AIF1` 104 and `STAT1` 482 enter, but
**`TREM2`, `CD33`, `NLRP3`, `MERTK` and `APOE` stay out**. TREM2 and CD33 are the two big
Alzheimer GWAS hits and NLRP3 is the inflammasome. Even in the most promising neuro-adjacent cell,
the genes a neurologist cares about are not read from your cell. That sinks the
"neuroinflammation via monocytes" idea.

**2. The model's cells arrive normalised, and almost nobody will notice.** `tahoe` and `k562` have
maxima 2.0 and 5.7 and sums 1,266 and 4,323 — not integers. The `cellgemma-bench` monocyte profile
is **raw counts**: maximum 664,672, sum 41 million. Ranks survive (normalising is monotonic and
does not change the order), but adding `mean_delta_global` (median 0.005) to counts in the
thousands means nothing, and a prompt built from raw counts is on a different scale from the one
the model expects. `preflight.py` detects this and warns.

**Two rank definitions, so there are not two numbers.** `preflight.py` gives the **position in the
prompt list** (the `argsort` order, which is what builds `top_genes`). `analysis_threshold.rangos_prompt`,
which made the table above, uses a tie-aware rank (`sum(v > v[i]) + 1`). Hence APP 148 there and
150 here, ATXN2 507 there and 530 here. **The one that decides whether a gene enters the prompt is
`preflight.py`'s.** The difference is 2–4 % and changes no verdict.

## Appendix, 6 Dec 2026: and with a real neuron baseline?

The obvious objection: **the 1,000-gene window is a property of the cell, not of the gene**, so in
a neuron the neurology genes ought to enter. Measured, not argued. Baselines: **Human Protein
Atlas**, `rna_single_cell_type.tsv` (nCPM per cell type, 19,574 genes, downloaded 6 Dec 2026,
16 MB), run through `preflight.py --panel neurologia`.

### First half: with the right cell, the genes DO enter

| cell | yes | memory | no | examples that enter (prompt rank) |
|---|---|---|---|---|
| excitatory neuron | **12** | 36 | 3 | SNAP25 (68), CACNA1A (164), ATXN1 (223), APP (228), MAPT (450) |
| inhibitory neuron | **11** | 36 | 4 | ATXN1 (145), SNAP25 (163), APP (193), CACNA1A (208), SCN1A (303) |
| astrocyte | **9** | 40 | 2 | APOE (76), GFAP (106), AQP4 (109), PRKN (116), ATXN1 (309) |
| microglia | **11** | 37 | 3 | PRKN (195), ATXN1 (215), APOE (238), MBP (564), FUS (850) |
| oligodendrocyte | **12** | 36 | 3 | PLP1 (5), MBP (12), APP (113), DMD (171), PMP22 (679) |

Against 9 in A549 and K562 together, and the identity genes appear: SNAP25, GFAP, AQP4, PLP1, MBP.
**The objection was right: the window is not the obstacle.** APOE, not even expressed in A549, is
rank 76 in an astrocyte. This corrects the weight I had given the window in the verdict.

### Second half: there is no decoder to translate it

`decoder_coverage.py`, over the 13 decoders the model ships. Two measures.

**Coverage is not the problem.** 14–16 of 16 neural markers are in each decoder's
`mean_delta_global`, and 8–9 of the 9 disease genes a neuron makes visible. The model *can* emit a
number for them.

**Information is where it falls** — but see the header correction: most of this contrast is
expression. Percentile of |mean_delta_global| for the 16 neural markers, by decoder: dong 11,
k562 25, parse 27, norman 31, rpe1 32, sciplex 38, jurkat 38, hepg2 40, tisch 43, emeraldbay 47,
vcc 50, tahoe 52, l1000 62. **None passes the 62nd percentile.**

**Positive control**, without which the above would prove nothing: each decoder's own-tissue
markers do rise.

| decoder | tissue | own markers | neural markers |
|---|---|---|---|
| k562 | erythroid | **92.2** | 25.2 |
| hepg2 | hepatocyte | **92.0** | 40.1 |
| tahoe | lung epithelium (A549) | **78.5** | 52.3 |
| jurkat | T lymphocyte | **74.2** | 38.5 |

The measure discriminates (74–92 against 25–52), so the ~50 for neural means absence of
information rather than a broken metric.

### What is left standing, and what would knock it down

The bottleneck is **not** that the model cannot see the genes, nor that they are missing from its
vocabulary: it is that **the number it answers with comes from a decoder that knows nothing about
brain**, and all 13 are cell lines and LINCS. With a neural baseline, what comes back is the mean
change of the tissues it does know.

The falsifiable prediction was: **a brain-trained decoder would have to push the neural markers
above the 90th percentile**, as k562 does for erythroid ones. **Done on 6 Dec: the brain vector
comes out at 79.5, the criterion was miscalibrated (tahoe scores 78.5 on its own tissue) and the
measure turns out to be expression — see [brain-decoder.md](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/brain-decoder.md).**
`raphaelhauser/cellgemma-brain` trained such a decoder, with 24 human Perturb-seq cohorts, and
failed 30 of its 64 preregistered criteria without beating the mean change. The path is
identified, and someone with far more resources already tried it.

Reproduce the appendix:

    curl -sL -o hpa.zip https://www.proteinatlas.org/download/tsv/rna_single_cell_type.tsv.zip
    python -I scripts/preflight.py --cell hpa_neurona_excitatoria.json --panel neurologia
    python -I scripts/decoder_coverage.py
