# Generation notebooks

These are the notebooks and scripts that **generate runs**. They need a GPU; everything else in the
repo is CPU-only and reads the runs already stored in `results/`, so none of the measurements
depends on being able to run these.

They upload nothing: the model (15.5 GB) is pulled from Hugging Face inside the GPU machine. Each
one saves **one run at a time** and is resumable — relaunch it and it skips whatever is already
saved, so a session that is cut off loses nothing.

> The save-path cell of each notebook names the two hosted-GPU services it detects, because that is
> what the code has to call to find its output directory. That is the only place any service is
> named, and nothing about the measurements depends on which one was used.

## `cellgemma_globin_gold.ipynb` — the literature gold standard (6 Dec 2026)

The **4 fetal-globin questions** of the gold standard in `ZhaojieC/cellgemma-bench`, answered by
CellGemma in k562 with the ceiling at 8,192. It is the one measurement that compares the model
against the **truth from the literature** instead of against itself.

| question | HBG1/HBG2 | source |
|---|---|---|
| BCL11A knockdown | up | Sankaran et al., Science 322, 1839 (2008) |
| ZBTB7A knockdown | up | Masuda et al., Science 351, 285 (2016) |
| KLF1 knockdown | up | Zhou et al., Nat. Genet. 42, 742 (2010) |
| GATA1 knockdown | down | Kim et al., Nucleic Acids Res. 39, 6944 (2011) |

> **Already run.** The result is in `findings/globin-gold-standard.md`: **7 of 8** with every run
> and **5 of 8** with the preregistered rule, against a bar of **6 of 8** for answering "up" every
> time. What follows is the procedure, kept because it is what has to be repeated to reproduce it.

### How to launch it

Open the notebook on a **T4 GPU** and run all the cells. 64 runs (16 replicates × 4 questions),
interleaved, about 2–3 hours.

### What to do when it finishes

Download the `cellgemma_globin_gold` folder into `results/globin_gold/`, then assemble and score:

    .venv/Scripts/python.exe -I scripts/export_gold_standard.py results/globin_gold ^
        results/globin_gold/tabla.csv --gold third_party_data/zhaojie-bench
    .venv/Scripts/python.exe -I scripts/score_gold_standard.py third_party_data/zhaojie-bench ^
        results/globin_gold/tabla.csv

`--question` and `--genes` are not needed: the exporter takes the questions from the `pregunta`
field of the `gold_*.json` files and **the genes are decided by the gold standard**, which is who
should decide them.

### Three decisions in the notebook, and why

1. **Batch of 1.** Generating in batches breaks the `termino` flag: short sequences are padded with
   `<pad>` and come out marked as truncated. That already invalidated one analysis on 5 Dec and
   caught me again on 6 Dec. With batch 1 the count of generated tokens is exact.
2. **Ceiling 8,192**, the model card's. The gold standard **only scores answers the model finished
   on its own**; a truncated one is discarded, not repaired.
3. **The model card's literal prompt format**, including the knowledge-graph sentence
   (`kg_sentences.json`) after `Gene knockdown:` instead of the bare symbol. Changing it degrades
   the prediction and would stop being comparable with the gold standard.

### Dry run of the scoring (6 Dec)

Before there was a single real data point the whole chain was tested with **64 fake runs** shaped
like the notebook's (11 of 16 in the expected direction, 2 against, 3 not naming it, 2 truncated,
per question). **It found two defects, both fixed**, and that is why it was done:

1. `score_gold_standard.py` **died with a `UnicodeEncodeError`** printing the ✔/✘ symbols in the
   Windows console (cp1252). With real data it would have blown up right at the end.
2. The exporter demanded `--question` and `--genes` by hand for runs that already carry the label:
   an invitation to mistype the label and score 0 without noticing.

**Which number gets cited.** The gold standard has 20 pairs, but 12 are monocyte ones that this run
does not answer: they come out as "no data", which counts as a miss. **The number from this run is
the fetal-globin block's, over 8 pairs**, and it has to be stated that way.

**And before reading it, `findings/graph-leak.md`**: in 2 of those 8 pairs the gene in the answer is
written into the prompt (the graph sentence for BCL11A and for KLF1 names HBG1). Naming it does not
count; getting the direction right does. The 6 clean ones are the ones that measure prediction.

### What it is compared against

The scorer is validated against the gold standard's four published figures and reproduces all four
(`--validate`). For the fetal-globin block:

| who | hits |
|---|---|
| CellGemma, in its own run | **5 of 8** |
| the mean-change reference | 2 of 8 |

Their run used a larger context than ours, so landing somewhat below would not necessarily be the
model: it could be the ceiling. **The bar that matters is neither of those two: it is 6 of 8**,
which is what answering "up" every time scores, because 6 of the 8 pairs expect "up"
(`findings/gold-standard-vs-a-constant.md`).

## `cellgemma_check.ipynb` — stop reason and the 8,192 ceiling

Two things that cannot be done on the laptop (the model does not fit in 32 GB with the K562 sweep
under way):

1. **Checking the stop reason.** The notebook prints whether generation ended on its own or was cut
   off by the token budget.
2. **Generating at the recommended 8,192.** Every run we had was made with the ceiling at ≤ 4,096,
   and the abstention rate depends on the length of the list, so the figure in the `cellgemma-abstain`
   example is not the one that comes out at the recommended setting. Cells 2–4 generate at 8,192 and
   leave a `corridas_8192.json` the tool reads as is.

| cell | what it does | how long |
|---|---|---|
| 0–2 | GPU, output directory, dependencies | 2 min |
| 3 | downloads and loads the model (15.5 GB) | 10–20 min |
| 4–5 | model-card-style prompt + the generation function | instant |
| **1** | **the `stop_reason` line at 50 tokens** | 1 min |
| 2 | times one run at 8,192 | 5–20 min |
| 3 | panel of 3 conditions × N replicates, saving one at a time | per the timing |
| 4 | pools everything into `corridas_8192.json` | instant |

## `cellgemma_screen.ipynb` — the ATXN2 screen

Here the GPU is not merely useful, **it is the only way**: the PC does 2.6 tok/s, good for the pilot
and nothing else. On a T4, in batches of 8 with `padding_side="left"`, it goes about 7× faster than
one at a time.

**The sample, frozen before generating anything:** `results/atxn2_sample.json` — 800 compounds from
PubChem AID 1745845, drawn with seed `20261205`, 400 actives + 400 inactives.
**Preregistration: sha256 of the CIDs = `69247db87ad71614be1d7551…`**, and the notebook refuses to
continue if the file does not match that hash. The order is shuffled with the seed, so **any prefix
of the list is also a valid random sample**: if the GPU runs out halfway you stop, and what is done
is still preregistered, with no after-the-fact choice of which compounds went in.

Two things checked while drawing it:
- The counts match the report: 2,593 actives, 340,490 inactives, 18,630 inconclusive.
- **All 2,593 actives are `Inhibitor`, every one.** They all lower ATXN2, so a hit is a `-ATXN2` in
  the list, unambiguously.

### Why the gate measures a band and not ATXN2 (5 Dec)

Scoring forces the use of **ATXN2's rank in stage 1** (the decoder cannot see the gene's identity),
so ATXN2 has to appear in the output. Over the 32 generations stored in `results/` that gives
**0 usable of 18**. My first reading was "the experiment is dead". **That is false**:

| | |
|---|---|
| ATXN2's rank by \|prior\| | **1,402 of 19,720 — percentile 7**, not the tail |
| deepest gene named in any run | rank 19,607 |
| genes named deeper than ATXN2 | 46 % of all of them |
| genes in ATXN2's band (rank 1200–1600) named **0 times** in 18 runs | **302 of 401 (75 %)** |

ATXN2's 0/18 **is what is normal for any gene in its band**. What limits this is not the prior, it
is that the list is short against 19,720 genes. The figure that decides is the per-run probability
that a gene from that band gets named:

```
prior-rank band 1200-1600: 401 genes x 18 runs
  named in 447 of 7218 pairs  ->  p = 0.062 per run   (with the ceiling at 4096)
```

At 4,096 tokens, out of 400 actives ~25 would be scorable; if the list grows ×2.5 at 8,192, ~60. An
AUC with 60 actives and 60 inactives makes sense; with 6, none. So **the gate no longer asks about
ATXN2 alone**: it measures the **401 genes of its band**, each generation contributes 401
observations, and 20 are enough to estimate `p` at 8,192. The cell prints the projection and the
verdict: GO (≥ 40 scorable actives), TIGHT, or STOP. If it says STOP the data is still useful: the
abstention rate is itself the result.

The earlier 300-compound sample (sha256 `21baf463…`) is void and was never used for anything.

To declare in any publication: the screen was an ATXN2-luc reporter line and the `tahoe` decoder is
a panel of tumour lines. It is not the same cell. That is a real limitation.

## If something fails

- `OutOfMemoryError` on a single 16 GB T4: add
  `quantization_config=BitsAndBytesConfig(load_in_4bit=True, bnb_4bit_compute_dtype=torch.bfloat16)`
  to `from_pretrained`.
- `gemma4_text` not recognised: the `%pip install -U transformers` cell was not run.
- An endless `+GENE -GENE +GENE…` comes out: that is the degenerate loop of limitation 4, known and
  not fixable by sampling. `cellgemma-abstain` discards those runs on its own.
