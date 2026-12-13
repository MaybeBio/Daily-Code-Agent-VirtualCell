# A gene's embedding has written into it how much that gene moves in the screens

> **Read section 6 before citing anything from here.** The first version of this finding implied a
> gene's embedding was that magnitude and little else. **Measured on 6 Dec: that is
> false.** Underneath the prior there is biological-pathway structure, and it is not an artefact of
> the gene's name.

Measured on 6 Dec 2026, CPU, about an hour. `probe_embeddings.py`,
`probe_embedding_readout.py`. Data in `results/probe_embedding_readout.json`.

## First, two things that make the measurement possible

**The gene tokens are new.** CellGemma's vocabulary has 282,240 tokens; Gemma 4 E4B's, 262,144. Of
the 19,720 genes with a token of their own, **19,560 have id ≥ 262,144**: CellGemma added them. Only
160 already existed (symbols that are ordinary words). That is, **a gene's embedding was learned
almost entirely in cell training**, and nothing has to be subtracted from the base model to
attribute it: what is measured there is what the screens taught.

> Settled more precisely on 6 Dec: **all 18,238 are in `added_tokens`** and they occupy Gemma's
> `<unusedNN>` slots, so the id threshold used here is not the right criterion even though the
> conclusion holds (`findings/the-embeddings-were-new.md`).

**A discarded hypothesis, written down so as not to repeat it.** I thought distance to the centroid
would measure "how much the model learned about that gene". It does not: the farthest are MYL2,
CSRP3 and CYP11B1 (heart and adrenal), which are in none of the training lines.

## The measurement

A linear probe (ridge, 80/20, out of sample) from the **direction** of each gene's embedding to two
targets taken from the model itself:

| target | R² | Spearman | shuffled R² | shuffled ρ |
|---|---|---|---|---|
| **how much that gene MOVES** (log \|mean_delta_global\| of tahoe) | **0.804** | **0.930** | −0.019 | 0.005 |
| how much it is EXPRESSED (log1p of tahoe's baseline) | 0.654 | 0.647 | −0.025 | 0.014 |

**ρ = 0.93.** With 2,560 numbers and nothing else, how much a gene moves in the screen can be read
off.

## The four controls

| control | result | what it rules out |
|---|---|---|
| baseline expression only (1 variable) | R² 0.186 · ρ 0.563 | that it was "the embedding encodes expression level" |
| embedding + expression | R² 0.807 · ρ 0.930 | expression adds nothing: it is already inside the embedding |
| **residual target** (what expression explains removed) | **R² 0.712 · ρ 0.851** | the effect survives whole without the expression level |
| other decoders | k562 ρ 0.811 · hepg2 ρ 0.766 · l1000 ρ 0.588 | that it was a quirk of tahoe |

## What it means

Putting this together with `findings/decoder-blind-to-the-gene.md`:

- **stage 2** does not receive the gene's identity: it cannot contain biology about any gene;
- **stage 1** represents each gene with a vector whose main readable axis is **how much that gene
  moves in the screens**.

So **the mean change is not only in `mean_delta_global`: it is written inside each gene's token.**
It is a mechanism for the result four independent groups found (⚠ with an in-domain counterexample,
`radutanasa/cellgemma-lusc-bench`: see `findings/compared-with-the-others.md`) and none explained —
that the model does not beat the mean change: the mean change *is* the way the model represents a
gene. To beat it, it would have to depart from its own vocabulary.

And it fits the gradient in `findings/gene-embeddings.md`: the strong families are the ones that
move in every screen (interferon 0.136, ribosomal 0.11) and the weakest of fifteen is myelin
(0.0139), which moves in none because it is not there.

## What this does NOT say

"How much a gene moves" is partly real biology, not just statistics: a stress-response gene moves
because it is a stress-response gene. What is measured is that **the dominant readable axis of the
embedding is that magnitude**, not that there is nothing else. To claim there is nothing else, you
would have to show that, with that direction removed, no family structure is left; that is the next
measurement.

Reproduce:

    python -I scripts/probe_embeddings.py
    python -I scripts/probe_embedding_readout.py <emb.npy> <genes.json>

---

## 6. CORRECTED on 6 Dec: there is biology underneath the prior

The previous section ended by saying that to claim the embedding is only that magnitude you would
have to show that, with that direction removed, no family structure is left. **Measured, and the
answer is that it IS.** The criterion I had written beforehand (that the positive controls fall to
chance level) **is not met.**

### First attempt, failed, and why

I began by projecting out the **direction** of the ridge weights. That is no good: the probe only
fell from R² 0.804 to 0.781, i.e. the "how much it moves" information is distributed, not on one
axis. **An ablation that does not ablate proves nothing**, and presenting "the families survive"
with that would have been a mistake. The right thing is to **residualise**: remove from each
coordinate its part explained by y, `E_res = E − y (y'E / y'y)`. Then no linear probe can predict y.
Checked:

| embedding | R² to "how much it moves" | Spearman |
|---|---|---|
| as is | 0.804 | 0.930 |
| **prior residualised** | **−0.083** | −0.554 |
| control: residualised against a shuffled y | 0.804 | 0.930 |

### And the families hold

| family | as is | without the prior |
|---|---|---|
| interferon | 0.1451 | 0.1298 |
| small ribosomal | 0.1236 | 0.0995 |
| large ribosomal | 0.1165 | 0.0938 |
| **globins** | 0.0693 | **0.0810** (rises) |
| collagens | 0.0633 | 0.0582 |
| HOX | 0.0428 | 0.0430 |
| glutamate receptor | 0.0417 | 0.0417 |
| myelin | 0.0179 | 0.0192 (rises) |

All of them stay at the ~100th percentile of the null. The only one that really falls is
"neurodegeneration" (0.0160 → 0.0067), which is not a family but a list of disease genes with
nothing in common except, apparently, how much they move.

### The control I was missing: what if the "family" was the name?

Nearly all my families share a prefix (RPL*, RPS*, HOX*, COL*, HB*, GABR*). If the gene tokens had
been initialised from the pieces of the name, the structure could be **orthographic**. Two new
groups separate it:

| group | cosine within | what it proves |
|---|---|---|
| **cholesterol synthesis** (HMGCR, SQLE, LDLR, INSIG1, FDFT1, MVD, DHCR7, IDI1…) | **0.1135** | real pathway, **no shared prefix** |
| **glycolysis** (HK1, GPI, PFKM, ALDOA, GAPDH, PGK1, ENO1, PKM, TPI1) | **0.0760** | same |
| proteasome (PSMA1, PSMB1, PSMC1, PSMD1, POMP, PSME1) | 0.0671 | same |
| TMEM (same prefix, unrelated function) | 0.0224 | same name, no biology |
| **ZNF** (same prefix, unrelated function) | **0.0113** | same, and the weakest of all |

**Cholesterol synthesis, nine genes that do not share a single letter, clusters as strongly as the
ribosomal ones. And the ZNFs, eight genes that all start the same, land at the level of the mixed
neural group.** The structure is biological, not orthographic.

### What stands, then

1. The **most readable** axis of a gene's embedding is how much it moves in the screens (ρ 0.93).
   That does not change, and it remains a mechanism for why the model does not beat the mean change.
2. **But the token has more**: it carries pathway membership, independent of the above, and learned
   from cell training (the gene tokens are new, they do not come from Gemma). **It is the first
   positive result about the model in the whole series.**
3. And the nervous system is still the weakest part (myelin 0.0146), now with a more precise
   meaning: **it is not that the model cannot represent pathways, it is that it did not learn the
   brain's.**

Reproduce: `python -I scripts/probe_minus_the_prior.py <emb.npy> <genes.json>` and
`python -I scripts/probe_embeddings.py`

---

## Appendix, 6 Dec: and in a tissue the model never saw?

Preregistration in `preregistrations/does-the-prior-work-for-brain.md`, written before computing it.
Script `does_the_prior_work_for_brain.py`, outputs in
`findings/does-the-prior-work-for-brain-output.txt` and `findings/magnitude-across-tissues.txt`. The
question can be asked now because we have a **brain** `mean_delta_global` built by us and validated
(the same pipeline reproduces the model's `norman` at ρ = +0.935,
`findings/validate-pipeline-norman.md`).

**The same probe, the same 13,578 shared genes, out-of-sample R² and ρ:**

| target (log \|mean_delta\|) | R² | Spearman | shuffled |
|---|---|---|---|
| **`tahoe`** (its own dataset) | 0.835 | **0.934** | 0.010 |
| `k562` (training) | 0.313 | 0.692 | −0.003 |
| *(confounder reference: baseline expression)* | 0.653 | *0.640* | 0.011 |
| `norman` (training) | 0.314 | 0.618 | 0.006 |
| **`BRAIN`** (never seen) | 0.052 | **0.386** | −0.002 |

**The preregistered criterion CANNOT be applied, and its own gate says so**: it asked to compare
brain's drop with that of the training targets, and those already drop 0.316 among themselves
(0.934 → 0.618). The probe largely measures "similarity to `tahoe`", not "transferable prior". Said,
rather than forcing a verdict.

**What can be read, as description:**

- The embedding predicts its own dataset (0.934) far better than any other, **including two that are
  in its training** (0.692 and 0.618). The token's prior is not "the model's", it is mostly
  **`tahoe`'s**.
- In brain it falls to **0.386**, below even what the same probe gets predicting **baseline
  expression** (0.640). That is: about a gene in a neuron, the token knows *how much it is
  expressed* better than *how much it moves*.
- **But it is not zero, and it is better than copying a tissue.** Predicting brain's magnitude by
  directly using a training dataset's magnitude gives ρ = 0.272 with `tahoe` and 0.296 with `k562`;
  the embedding gives **0.386**. The token carries something generic about how much a gene moves
  that is in no single decoder.

**And the matrix of magnitudes across tissues**, which explains why: what moves a lot in one tissue
moves somewhat in another, but only somewhat (Spearman of log|delta|): tahoe–k562 **0.413**,
tahoe–norman 0.372, k562–norman **0.770** (same cell line), and brain against the three, 0.272 /
0.296 / 0.288. Note the contrast with the **signed** correlations, which are ~0
(`findings/are-the-decoders-alike.md`): across tissues what is shared is **how much** a gene moves,
not **which way**.
