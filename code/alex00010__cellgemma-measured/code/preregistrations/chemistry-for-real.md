# Does the signature CellGemma predicts follow real chemistry, or only the compound's identity?

**Written 6 Dec 2026 at 05:50, BEFORE computing anything.** Run **once**.

## Where it comes from

The preregistered identity result came out positive: the signature the model emits allows recovery of
which compound caused it (**Success 0.903**, null 0.497, p = 0.0001;
[`findings/compound-identity.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/compound-identity.md)). And reproducibility between
replicates of the same compound is high with a properly formed prompt (Jaccard 0.467;
[`findings/reproducibility-with-the-wrapper.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/reproducibility-with-the-wrapper.md)).

That leaves one question open, and it is the one that decides whether the model is any use for
screening new compounds. Each compound's prompt carries **two things**:

    Drug name: PubChem CID 940768
    Drug SMILES: CCOC1=CC=CC=C1N/C=C(\C#N)/C2=NC3=CC=CC=C3N2C

- If the model responds to the **CID**, it is recalling that compound from its training
  (Tahoe-100M). Then it predicts nothing about a new compound: it retrieves it from memory.
- If it responds to the **SMILES**, it is reading chemical structure. Then a new compound with a
  structure similar to a known one should give a similar signature, and **screening is possible**.

Separating the two completely needs a GPU (remove the CID from the prompt and generate again: the
step left noted for when there is one). **What can be measured today, without a GPU, is the
observable consequence of the second**: if the model reads chemistry, pairs of **chemically similar**
compounds have to give more similar signatures than disparate pairs.

## What is measured, exactly

Data: the **60 `normal` runs** of the identity study (10 compounds × 6 replicates, tahoe decoder,
bf16, turn wrapper, temperature 0.7). The `cell_swapped` ones are left out: another cell and
another decoder.

1. **Each compound's consensus signature:** the genes named with `+` in **≥ 4 of its 6 replicates**
   (strict majority). Fixed here; no other cuts are tried.
2. **Chemical similarity** of each pair: Tanimoto of **Morgan** fingerprints, **radius 2, 2,048
   bits** (`rdkit`, the default setting). 45 pairs.
3. **Signature similarity** of each pair: Jaccard of the two consensus signatures.
4. **Main statistic: Spearman between the 45 Tanimoto values and the 45 Jaccard values.**

## Controls, fixed beforehand

- **Positive control (does the measure have resolution?):** the Jaccard between replicates of the
  **same** compound has to be much larger than between different compounds. Already measured: 0.467
  against 0.029. If in these data the difference came out < 0.10, the measure has no resolution and
  nothing is interpreted.
- **Null:** shuffle the compound → signature assignment 10,000 times and recompute Spearman. The
  null's median and its 95 % CI are reported.
- **Size control:** Jaccard rises when both signatures are large. The partial Spearman removing size
  (number of genes in the smaller signature of the pair) by rank regression is also reported, and if
  the two disagree in sign **the partial governs**.

## Reading, fixed beforehand

- **ρ > 0 and outside the null's 95 % CI** → the model reads chemical structure, not just identity.
  It would be the first evidence that screening new compounds is feasible, and it has to be said with
  the caveat that n = 45 pairs and 10 compounds.
- **ρ inside the null** → with these data it cannot be said that it reads chemistry. The 0.903 of
  identity stays compatible with recalling the CID, and screening new compounds remains unsupported.
  **The opposite is not concluded** (absence of evidence with 10 compounds is not evidence of
  absence).
- **ρ < 0 and outside the null** → an anomaly: not predicted by either hypothesis. It is published as
  an anomaly and not interpreted without a mechanical explanation.

No other majority cuts, fingerprint radii or compound subsets are tried. If any of that is looked at
afterwards, it is marked exploratory.

## Output

`findings/chemistry-for-real.md`, script `chemistry_for_real.py`.
