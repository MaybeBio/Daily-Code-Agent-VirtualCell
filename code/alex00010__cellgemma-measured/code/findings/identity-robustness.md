# Trying to knock down compound identity, and failing

**Measured on 6 Dec 2026** with `identity_robustness.py`, over the same 100 bf16 runs in
`results/identity/`. Raw output: `findings/identity-robustness.txt`.

`analysis_identity.py` gives **Success 0.903** (p = 1e-04): the signature CellGemma writes
identifies the compound it was given. It is the repo's most model-favourable number, so rule 3 says
to try to knock it down. Six attacks, all six fail.

## First, the two controls

- **Correctness.** This script precomputes the similarity matrix to run 100 times faster. It must
  return *exactly* what `analysis_identity.recuperacion` returns, which recomputes the Jaccards
  each time. It returns Success 0.903333 and MRR 0.804107, **identical**. If not, the thing that
  would be wrong is this script.
- **Positive, on the statistic's axis** (rule 4 of `RESEARCH-LINE.md`): on synthetic data with no
  signal, Success 0.467 (p = 0.72), and with injected signal, 1.000 (p = 0.0033). The statistic
  moves with what it should. **Limitation, stated here:** it saturates — 12 shared genes out of 200
  already give 1.000 — so it tells you it is not broken, not *how much* signal there is.

## Attack 1 · does it identify LENGTH instead of the compound?

That is the failure that ate the first chemistry test (`findings/chemistry-for-real.md`), where
signature size correlated with the Jaccard at rho = +0.53.

**It cannot happen here, and it is checked rather than assumed:** all 100 signatures have **exactly
200 genes** (min 200, max 200), because the signature is by rank and not by a token ceiling.
rho(size, similarity to its own replicates) = **+0.000**; with generated tokens, +0.119.

## Attack 2 · is one compound pulling the cart?

| compound | Success | Jaccard within / between |
|---|---|---|
| 16012574 | 1.000 | 0.2588 / 0.1244 |
| 23723852 | 1.000 | 0.1994 / 0.0419 |
| 904031 | 1.000 | 0.2645 / 0.0764 |
| 940768 | 1.000 | 0.2003 / 0.0533 |
| 2231873 | 0.911 | 0.2525 / 0.1228 |
| 16745861 | 0.878 | 0.1997 / 0.0955 |
| 46903135 | 0.856 | 0.2719 / 0.1113 |
| 298474 | 0.811 | 0.2188 / 0.1198 |
| 4435623 | 0.811 | 0.1781 / 0.1154 |
| 10692407 | 0.767 | 0.2402 / 0.1144 |

**All ten are above 0.76**, four at 1.000. Leaving one out, the remaining nine give Success
**0.881 to 0.924** (worst case: dropping 904031).

**Worth saying:** the Jaccard *between different compounds* is ~0.11, not ~0. The model names a
common core whatever happens, and the signal is roughly a **2×** enrichment over that background,
not a clean signature.

## Attack 3 · is the 200-gene cut a lucky number?

| cut | runs | Success | MRR |
|---|---|---|---|
| 50 | 100 | 0.894 | 0.749 |
| 100 | 100 | 0.900 | 0.785 |
| **200** (preregistered) | 100 | **0.903** | 0.804 |
| 400 | 100 | 0.899 | 0.784 |
| 800 | 95 | 0.903 | 0.776 |

Flat from 50 to 800, all at p = 5e-04.

## Attack 4 · WHICH genes or WHICH WAY? — here something new comes out

The preregistered signature keeps the sign attached to the gene (`+TP53` differs from `-TP53`).
Removing it, keeping only *which* genes it names:

| signature | Success |
|---|---|
| with sign (preregistered) | 0.903 |
| **without sign (genes only)** | **0.908** |

**What identifies the compound is the list of genes, not the direction.** This **trims the claim**,
and fits the rest of the repo: the decoder inverts the sign for 31.9 % of genes in tahoe and 53.7 %
in k562 (`verify_real_sign.py`), and across cell types what is shared is how much a gene moves,
not which way (`findings/are-the-decoders-alike.md`).

So the correct sentence is not "it predicts the transcriptional response to the drug" but **"it
chooses which genes to name as a function of the drug"**.

## Attack 5 · does the aggregate hide two different things?

| condition | n | Success | p |
|---|---|---|---|
| normal | 60 | 0.983 | 5e-04 |
| cell swapped | 40 | 0.853 | 5e-04 |
| all 100 together | 100 | 0.903 | 1e-04 |

Both significant and the aggregate in between: **pooling conditions dilutes, it does not inflate**.

## Attack 6 · could the null tell "compound" from "generation drift"? — 7 Dec, cold review

The identity null shuffles labels **run by run**. If the runs of one compound had been generated
back to back, that null would not separate "same compound" from "neighbouring runs in time": any
drift of the generator would give the same Success. Same class of error as rule 4.

Measured (`control_identity_adjacency.py`, 60 usable runs, 10 compounds, generation order by
mtime):

- **59 of 59 consecutive runs are of different compounds**: generation was a perfect round-robin,
  **interleaved**, not blocked.
- And the axis is covered explicitly: with the true labels, Success **0.983**; with fake labels of
  **contiguous blocks of 6** — exactly what drift would look like — Success **0.257**.

**VERDICT: PASSES**, and now as a script instead of an assumption about how the runs were launched.

## What stands

> **The signature CellGemma writes identifies the compound it was given (Success 0.903, p = 1e-04),
> and survives the attacks: it is not length (all 100 signatures are exactly 200 genes), not one
> compound (all ≥ 0.76; leave-one-out ≥ 0.881), not the cut (0.894 to 0.903 from 50 to 800 genes),
> not the aggregate (0.983 and 0.853 separately) and not generation adjacency (fake blocks give
> 0.257). What it is not, and was thought to be: a matter of direction. Without the sign it is the
> same. It identifies BY WHICH GENES IT NAMES.**

Still unanswered — and it decides whether this is practically useful — whether that is reading
chemical structure or remembering the Tahoe-100M CID: `findings/chemistry-without-literature.md`.
