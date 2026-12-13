# The identity result replicates in 24 compounds, in 6 near-identical pairs, and with real names

**7 Dec 2026.** Script `identity_other_batches.py`, output in `findings/identity-other-batches.txt`.
No GPU: runs already stored.

The preregistered identity test ran on 100 runs over 10 compounds, all prompted as
`Drug name: PubChem CID <cid>` with PubChem Kekule SMILES. Two limitations of that result can be
attacked with stored runs: ten compounds is few, and the naming and SMILES convention is the one a
community report flags as fragile (discussion #9).

| batch | runs | compounds | Success | null | p | top-1 (chance) |
|---|---|---|---|---|---|---|
| B1, CID + Kekule (preregistered) | 100 | 10 | 0.903 | 0.497 | 1e-4 | 72.0 % (10 %) |
| B4, CID + Kekule, sealed list | 144 | 24 | **0.993** | 0.496 | 1e-4 | 86.8 % (4.2 %) |
| B5, 6 near-identical pairs | 72 | 12 | **0.999** | 0.497 | 1e-4 | 98.6 % (8.3 %) |
| CPU sessions, **real drug name + RDKit canonical (aromatic) SMILES** | 32 | 4 | 1.000 | 0.495 | 1e-4 | 100 % (25 %) |

Same measurement as the preregistration (signature = first 200 signed gene mentions, retrieval
against the other replicates, 10,000 label permutations), computed from a precomputed Jaccard
matrix so that it finishes on a CPU.

Success is a rank score (1 = own compound always first, 0.5 = chance), not the share of runs where the
own compound comes first. That share, **top-1**, was added on 9 Dec 2026 after John6666 replayed B4
on the forum (cosine over decoded vectors, also 86.8 %): with 24 compounds the right one is first
in 86.8 % of runs and usually near the top otherwise.

Three things follow:

1. The result is not a property of ten compounds: with 24 it is 0.993.
2. It is not a property of the CID naming or of Kekule SMILES: with the real drug name and the
   aromatic form the four compounds are separated perfectly. That batch is weak evidence on its own
   (chance is 0.5 with four labels, and the replicates of one compound came out of a single
   generation call, so adjacency is not controlled), but it points the same way.
3. **B5 is the sharpest contrast with the retracted chemistry claim.** The model separates
   compounds that differ by one substituent almost perfectly, while the similarity between their
   signatures does **not** track chemical similarity (`chemistry-for-real.md`: rho +0.093,
   p = 0.382 on these same runs). Compound-specific is not structure-reading.
