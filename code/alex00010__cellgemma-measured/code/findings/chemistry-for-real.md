> **Historical.** First attempt (6 Dec), with 10 dissimilar compounds: ρ = −0.07 and **no power**.
> The question was closed on 7 Dec in
> [`chemistry-without-literature.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/chemistry-without-literature.md): **it does not read chemical
> structure**.

# Does it read chemistry or remember the CID? With these 10 compounds there is no way to tell

**6 Dec 2026.** **Preregistered** analysis in `preregistrations/chemistry-for-real.md`
(written, before anything was computed). Script `chemistry_for_real.py`, output in
`findings/chemistry-for-real.txt`. Run **once**.

## The question

Each compound's prompt carries the **PubChem CID** and the **SMILES**. If the model responds to the
CID, it is remembering that compound from Tahoe-100M and predicts nothing about a new compound. If
it responds to the SMILES, it reads structure and **screening is possible**. Observable consequence
of the second: pairs of chemically similar compounds should give similar signatures.

## The result

Over the 60 `normal` runs, consensus signature = genes marked `+` in ≥ 4 of the 6 replicates:

- positive control, fixed beforehand: Jaccard same compound **0.639** against 0.166 for different
  compounds (difference +0.472, far above the 0.10 required) → the measurement has resolution **on
  the signature's axis**.
- **Spearman(Tanimoto, Jaccard) = −0.068**, null median −0.009, **null 95 % CI −0.337 to +0.370**,
  **p = 0.73**. Inside the null.
- partial, removing signature size: **+0.019** (size does correlate with the Jaccard, ρ = +0.53, and
  that is why it was planned to report it).

**Reading from the preregistration:** ρ inside the null → with this data **it cannot be said that it
reads chemistry**, and the 0.903 for identity stays compatible with remembering the CID. The
preregistration also said the converse: **it is not concluded that it does not read chemistry.**

## And here there is a failure of mine that has to be noted

The positive control I wrote checks that **the signature's axis** has resolution. **It does not
check the chemical axis, which is the one that decides.** And looking at it afterwards: the 45
Tanimotos run from **0.063 to 0.253**, median 0.131. The 10 compounds of the identity
preregistration were chosen at random from Tahoe, so **there is not one chemically similar pair**:
they are all dissimilar to each other. A correlation with chemical similarity cannot be detected in a
range where there is no similarity. The null's 95 % CI (±0.35) says it by itself: the test **has no
power**.

It is the **third time** in two days that I fix a criterion without checking that the measurement can
answer (see `findings/identity-by-condition.md` and the lesson of 5 Dec). The rule that was missing,
and which goes into the repo's line:

> **A positive control has to cover the statistic's axis, not just the data's.** If the statistic is
> a correlation between A and B, you have to check that A *varies* enough, not only that B is
> measured well.

## How it actually gets answered

1. **No new GPU, with a different list — ALREADY PREPARED.**
   `preregistrations/chemistry-pairs.md` and `notebooks/chemistry_pairs_gpu.py`: **6 disjoint pairs**
   drawn from the 800 already-frozen compounds of the ATXN2 sample, with Tanimoto **within** pair
   0.556–0.968 (median 0.697) and **between** pairs at most 0.197 — not one pair above 0.30. Three
   pairs of actives, two of inactives and one mixed, so that activity does not ride along with
   similarity. 12 compounds × 6 replicates = **72 runs of 1,024 tokens**, the same rig as the
   identity study; it fits in one GPU session. List sealed (`results/chemistry_pair_list.json`,
   sha256 `47598cef…`). **This time the chemical axis has range, so a result inside the null would
   conclude something.** All that is left is launching it.
2. **With a GPU, and this is the direct test:** generate the same compound **removing the line
   `Drug name: PubChem CID …`** and leaving only the SMILES. If the signature does not change, it
   reads structure; if it falls apart, it was the CID. Two conditions × 10 compounds × 3 replicates.

The descriptive part that can be said, marked as exploratory: the pairs with the most similar
signatures are **not** the chemically closest. The pair with the most shared signature is CID
16012574 / 298474 (Jaccard 0.622) with Tanimoto 0.122, and the chemically closest pair (16745861 /
4435623, Tanimoto 0.253) has Jaccard 0.253, right at the median.

## Reproduce

    .venv/Scripts/python.exe -I scripts/chemistry_for_real.py
