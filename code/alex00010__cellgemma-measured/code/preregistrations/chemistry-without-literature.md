# Does it read chemical structure in compounds it cannot remember? A powered replication

**Written 6 Dec 2026 at ~19:30, BEFORE generating any run of this batch.** Compound list **frozen**
in `results/pairs_without_literature.json`, seal `sha256 = 3468e4fa…3cb4e99a` over the 24 CIDs in
order. If the seal does not match, the batch is not this one.

**It is written knowing the previous study's result** ([`chemistry-pairs.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/preregistrations/chemistry-pairs.md),
ρ = +0.382, p = 0.019). It is not a blind preregistration: it is a replication, and that makes it
obligatory to fix in advance what will count as replicating and what will not, which is what this
document does.

## Why there is a second batch

The first pairs study came out positive, but pressing on it turned up three things:

1. **It was a badly framed question.** It opposed "it reads the SMILES" to "it remembers the compound
   from Tahoe-100M", and it was then checked that **none of the 12 was in Tahoe-100M**
   (`control_were_in_tahoe.py`). The second branch was never alive.
2. **The hypothesis that does stay alive is a different one:** recognising the molecule from
   pretraining text. Measured post hoc, 11 of the 12 have no name in PubChem, only registry codes,
   and the ρ over those 11 is +0.379 (p = 0.0235). **But it is right at the edge**: its null's ceiling
   was +0.374.
3. **Power.** A compound-level bootstrap over today's data (removing the pairs of a compound with
   itself, which gave a false perfect point) gives a 95 % CI of −0.067 to +0.697 and only **54 %** of
   the resamples above +0.35. With 12 compounds, repeating the study is **a coin toss**.

And the repository has already learned the hard way that **its only positive did not reproduce** in
another batch ([`findings/discordant-genes-result.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/discordant-genes-result.md)).
Replicating this one, in independent compounds and with power, is the most useful thing a GPU session
can do.

## What has been frozen

**24 compounds in 12 pairs**, from the ATXN2 sample (`results/atxn2_sample.json`, frozen on 5 Dec),
with four conditions checked before fixing the list:

| condition | checked with |
|---|---|
| **none is in Tahoe-100M** (the 379 drugs of the perturbation training) | `third_party_data/tahoe/drug_metadata.parquet` |
| **none has a proper name in PubChem**, only registry codes | `pubchem_names.py` against the PubChem API |
| **none was used** in the chemistry study or in the identity study | the two frozen lists |
| **all are active** in the ATXN2-luc assay | the sample itself |

Tanimoto **within** pair from **0.413 to 0.817** (median 0.647); **between** pairs, median 0.129 and
maximum 0.403, with 9 pairs above 0.30. **The chemical axis is continuous from 0.04 to 0.82**,
without the 0.20–0.56 gap the previous study had. There are **276 pairs**, not 66.

## Why they are all active, and what is lost

In this sample the high-Tanimoto pairs are **always** active-active: close analogues come from the
same screening series. A design with mixed classes would put the activity class **alongside the main
axis**, which is the confounder sitting right on top of what is being measured. With the class held
constant it disappears instead of being discounted.

**What is lost, said in advance:** the result will hold for compounds **active in ATXN2-luc**, not for
any molecule. And if being active made all signatures resemble each other, the Jaccard's range would
narrow; hence the resolution control below is mandatory.

## Generation

Identical to the previous study's, so the replication is a replication: **tahoe** decoder, baseline
cell `cells[0]`, **with the turn wrapper**, `max_new_tokens=1024`, `temperature=0.7`, bf16, revision
`6212145e…`, dose **10 µM**, **6 replicates** per compound → **144 runs**. At ~3.1 min per run that
is ~7.4 h, within a 12 h session. Queue **interleaved by replicate** (r0 of all 24, then
r1…) so that a cut-off leaves the 24 columns equally full. Resumable: each run is saved on
completion.

## Controls, fixed beforehand

- **Signature axis (resolution):** Jaccard between replicates of the same compound against
  replicates of different compounds. **It has to exceed a 0.10 difference.** Reference from the
  previous study: 0.604 against 0.051. If it does not, **nothing is interpreted**.
- **Chemical axis:** already checked above without generating anything (0.413–0.817 within, up to
  0.403 between).
- **Null:** shuffle the compound → signature assignment 10,000 times. **Each statistic against its
  own null**, the partials included — the previous study compared the partials with the raw
  statistic's null, which is not theirs, and it had to be redone.
- **Covariates discounted:** signature size and proximity to training (maximum Tanimoto against
  Tahoe's 379). **Not** the activity class, because it is constant by design.
- **Average-rank ties**, not `argsort` of `argsort`: in the previous study that moved the size
  partial from +0.365 to +0.415 depending on the array order.

## Main statistic, and what will count as replicating

**Spearman between the 276 Tanimoto values and the 276 Jaccard values** of consensus signatures
(genes `+` in ≥ 4 of the 6 replicates, the same cut as always; no others are tried).

> **It replicates** if ρ is **positive and lands outside the 95 % CI of its own null**.
> **It does not replicate** if ρ falls **inside** the null. In that case it is written that the
> +0.382 of 6 Dec did not hold in an independent set, and the chemistry headline is withdrawn.
> **ρ negative and outside the null** → an anomaly: published and not interpreted without a
> mechanism.

The previous study's ρ (+0.382) and that of its 55 unnamed pairs (+0.379) are **always reported
alongside**, with their p values.

**Estimated power, with its method and its weakness:** the bootstrap above gives SE ≈ 0.195 with 12
compounds; with 24 compounds the SE falls to ≈ 0.14 and the null's ceiling also narrows with 276
pairs, which puts the power **around 80 %** if the real effect is today's. It is a coarse estimate
from a single small study, not a closed calculation. **With 80 % power, a result inside the null will
still be compatible with a smaller real effect**, and it will be said so.

## Secondary analyses, declared here

1. The same ρ **restricted to pairs with Tanimoto < 0.30** (the non-analogues), to see whether the
   signal lives only in the pairs or also in the disperse background.
2. The estimate **combining both studies** (this one and 6 Dec's), as two independent measurements of
   the same effect.
3. Jaccard **within each pair** against the typical between-pair value, as in the previous one.

If a secondary and the main one disagree, **the main one governs**.

## Exclusions

- Degenerate runs (distinct genes < 50 % of those emitted), by the same criterion as the rest of the
  repository.
- Runs that do not terminate: **not** excluded; the majority consensus already absorbs them.
- **If the session is cut:** with **≥ 4 replicates** per compound the analysis holds, lowering the
  consensus to ≥ 3 of 4. **With fewer than 4 replicates in any compound, it is not analysed** and it
  is said that it was left incomplete. The number of replicates is not lowered after seeing anything.

## What this batch CANNOT answer

- **Whether the signature is correct.** All of this measures **consistency** (similar compounds →
  similar signatures), never whether the signature matches what the compound really does to a cell. A
  model that invented signatures systematically would give the same result.
- **Whether it is any use for screening.** That would need per-compound ground truth, which we do not
  have.
- **Whether the model knows the molecule from its structure in PubChem.** Having no name and no
  literature does not stop the CID → SMILES pair being on the web. What is ruled out is **functional**
  knowledge from text, which is the only kind that could produce a signature from memory.

## Stopping rule, closed 6 Dec 2026 at 17:40 (before looking at any result)

The preregistration allowed analysing with ≥ 4 replicates (consensus ≥ 3 of 4) if the session was
cut. That exit is **reserved for a forced cut** (session death or the 12 h ceiling). **It
will not be used to stop by choice**: stopping on seeing the partial result would be moving the
goalposts, just like trimming the globin's 16 replicates after seeing the 3/8.

**The decision, with the numbers in front:** the batch runs **in full, 6 replicates,
144 runs**.

What was known when deciding (measured, not estimated):
- the GPU time left: **8 h 39**;
- **132 runs at 2.95 min** were left = **6 h 30 min**, with room for 176 → **it fits with ~2 h to
  spare**, and the session ceiling (12 h) is not tight either: it had been running 43 min;
- accepted consequence: **after this batch there are ~2 h of GPU left**. There is
  no second batch this week. The globin runs elsewhere and does not take from the same time.

So the analysis is done **with the 144 runs**. If the session still cuts out on its own, the
preregistered exit of ≥ 4 replicates with consensus ≥ 3 of 4 applies, and the report says the cut was
forced and at which replicate.

---

## Closed 7 Dec 2026, 00:55

The 144 runs were generated on GPU (24 compounds × 6 replicates, none with fewer than 6) and the
list's seal matched at analysis time: `3468e4fa…3cb4e99a`. The resolution control passed (Jaccard
0.499 within against 0.152 between; it required > 0.10).

**ρ = +0.093, inside its null (95 % CI −0.188 to +0.227, p = 0.382)**, and so are the three partials.
By the criterion written above: **IT DOES NOT REPLICATE, the chemistry headline is withdrawn.** The
full reading is in
[`findings/chemistry-without-literature.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/chemistry-without-literature.md).

Nothing in the criterion was changed after seeing the numbers.
