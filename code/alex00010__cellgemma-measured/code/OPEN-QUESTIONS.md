# What we know and what we were measuring

**A snapshot from 5 Dec 2026**, kept as written apart from the translation, because the
value of this page is being the state of the questions *before* the answers came in. Each answer
carries where it comes from, so it can be argued with or thrown out. **Where a question has since
been settled, the line "Settled:" points at the finding** — and in two places the answer below is
now known to be the wrong number, which is said in place.

---

## A. Answered

### A1. Is CellGemma any use for screening drugs that lower ATXN2? — **No**
Its own preregistered gate says so, measured over 68 clean runs with no GPU spent: the probability
that the model names a gene in ATXN2's band is **0.024**, which projects **~10 scorable actives out
of 400** against the ≥ 40 the criterion required. ATXN2 appeared in 1 of 68 runs, exactly what is
expected (1.6), so it is not bad luck. *Source: `run_reproducibility.py`,
`preregistrations/compound-identity.md` §0.*

### A2. What about another target gene? — **Also no**
The probability of being named depends on the gene's rank in the prior: 0.159 in band 1–50, 0.045
in 401–800, 0.020 where ATXN2 lives. The **most** named gene of all, SFPQ, comes out in 36 of 68
runs (53 %). **No single gene works as a readout** with one run per compound.

### A3. How alike are two runs of the same compound? — **17× apart**
With the proper signature (the first 200 genes **with their sign**): Jaccard **0.212** between
replicates of the same compound against **0.013** between different compounds. With the whole set
of upregulated genes, unranked, it only separated 3.5× (0.071 against 0.020): rank and sign carry
almost all the information.
> **Since corrected:** those runs were generated with a malformed prompt. Invoked properly it is
> **0.467 against 0.029** — see [`findings/reproducibility-with-the-wrapper.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/reproducibility-with-the-wrapper.md).

### A4. Does the model use the drug you describe, or always write the same thing? — **It uses it** (preliminary)
Recovery over the earlier 4-bit data: **Success 0.988** against 0.500 by chance, p = 0.001, MRR 0.965,
with **4 compounds** and 55 usable runs. Dropping DMSO — a control that could have been holding it
up — does not sink it. **Limits:** 4 compounds, a single protocol (4-bit, k562 dataset, drug name)
and data not generated for this. Hence "preliminary", and hence B2.
> **Settled:** [`findings/compound-identity.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/compound-identity.md) — Success 0.903 over
> 10 compounds × 10 replicates, p = 0.0001, and it survives six attacks.

### A5. Is the "decoder sign bug" going round real? — **The number yes, the diagnosis no**
It reproduces, and worse than published (60.8 % of the `+GEN` against the 50.8 % they report). But
the decoder **does use** the sign (flipping the token changes the delta in 82–96 % of cases); the
disagreement concentrates in genes with baseline ≈ 0, where the formula collapses to ±1e-6. With
|delta| > 0.1 the sign is right 73 % of the time. **The patch they propose does not apply.**
*See [`findings/sign-decoder-artefact.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/sign-decoder-artefact.md).*

### A6. Can we use Tahoe-100M, SciPlex 3, EmeraldBay or LINCS as a gold standard? — **No**
They are in the model's **fine-tuning** data (`model/README.md`). This is not a risk of
circularity: it is circularity. That is why the study under way uses no external label at all.

### A7. Did the 800-compound sample have a confounder? — **Yes, and a large one**
Of the 400 actives, **122 are cytotoxic** in PubChem's counter-assays; of the 400 inactives,
**none**. A model that only detected "this kills cells" would have produced a pretty AUC. Measured
and written up, even though that study is no longer being run.

### A8. Are the `termino` and `tokens` flags reliable when generating in batches? — **They were not**
In batch generation, short sequences were labelled as truncated with their batch-mate's count. The
text was always right. **Fixed** in the new code: real position of the stop token, padding not
counted.

### A9. Why is it so slow on a T4, and why the OOM? — **`global_head_dim = 512`**
It breaks FlashAttention (limit 256) and vLLM's Triton kernel on Turing, and forces the
mathematical SDPA path at O(n²) cost. Hence the ~7 tok/s and the OOM with a batch of 8.

### A10. Were the alternating-sign runs degenerate loops? — **No, and it was a mistake of mine**
`+HSP90AA1 -NDRG1 +RPS17 -RAB1A …` with alternation 1.00 **is not a loop**: that run has **1,778
distinct genes out of 2,048**. The model **interleaves up and down by rank**; alternating is its
format. My filter (alternation ≥ 0.95 = degenerate) would have thrown out **all 80 runs** of the
bf16 study, and in the old data it threw out 10 that were good, **panobinostat entirely** among
them — hence the false impression that "panobinostat gave empty lists".
**The right criterion:** degenerate = *repeats genes* (< 50 % distinct), not = alternates signs.
**What does stand:** if the list is interleaved, position decides the sign, so counting how many go
up and how many down is arithmetic, not a result. What informs is **which** gene it puts in each
slot.

---

## B. The ones being measured right now

### B1. Does CellGemma use the cell's baseline expression, or repeat its prior? — **running on GPU**
Measured on the **discordant genes**: the ones highly expressed in that cell which the model does
not usually name, and vice versa. **The run is the unit**, 120 runs, with permutation. So far it
points at a small effect, ~2.5 points, in the same direction in two versions. At 76 of 120.
**It decides how the model should be described.**
**Amendment of 5 Dec, before the data arrive:** this batch is **4-bit NF4** and measures
**which genes it names**, which is exactly what quantisation moves. Measured by `ghchinoy/cellgemma`:
between T4 at 4-bit and L4 at bf16 the **Jaccard of the first 10 `+GENE` is 0.250** (the decoded
values do agree, r = 0.851 per `sunpunggi1/auditcell`; it is the identity of the head genes that
shifts). All 120 runs are 4-bit, so the **internal** contrast still holds; what **cannot** be done
is to pool it with the bf16 numbers or present it as "what CellGemma does" without stating
the precision. If the effect comes out small (~2.5 points, as it points), **it will not be
distinguishable from quantisation noise** without repeating one arm in bf16.
> **Settled, and the other way round:** [`findings/cell-swapped.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/cell-swapped.md) — the
> decoder's prior wins, not the cell's expression (−1.72 pt in k562, −2.17 pt in tahoe), and the
> +2.7 pt of this batch **does not reproduce**
> ([`findings/discordant-genes-result.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/discordant-genes-result.md)).

### B2. Does the predicted signature identify the compound? — **running on GPU, phase A**
A4 done properly: **10 compounds** (not 3), the other protocol (bf16, tahoe, SMILES instead of the
name), 6 replicates, Success + MRR with a label-permutation null, in the frame of
[Chem2Gen-Bench](https://arxiv.org/abs/2606.21109). Utility threshold **0.65** on top of the p.
**Amendment of 5 Dec:** third parties have answered this **three times** —
`dsugurtuna/cellgemma-chemistry-bench` (AUROC 1.000), `irshad0819/cellgemma-name-vs-structure` (one
drug's name with another's molecule: 8 % overlap with the first and **77 %** with the second, noise
floor 76 %) and `sunpunggi1/auditcell` in bf16 (**12/12 `SMILES_WINS`**). Structure governs and the
name is ignored. **B2 becomes replication and calibration**, not a finding: its job is to give the
noise floor of OUR pipeline so B3 can be read, and our Jaccard must be **converted to their overlap
metric** before comparing (76 % overlap in the top 100 ≈ Jaccard 0.61).
> **Settled:** [`findings/compound-identity.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/compound-identity.md).

### B3. Does the identification survive swapping the baseline cell? — **running on GPU, phase B**
**The most interesting of the three, because it joins B1 and B2.** The same 10 compounds with
K562's control instead of Tahoe's. A continuous reading with no ceiling:

> drop = (S_same − S_swapped) / (S_same − S_others)

**0** = swapping the cell does not alter the signature → the model holds on to the drug's text and
the cellular context barely intervenes, which **would contradict** a positive answer to B1.
**1** = swapping the cell weighs as much as swapping compound.
**It is the only one of the three with no owner** after the third pass over GitHub (90 repos):
nobody has swapped the baseline cell with the compound held fixed.
> **Settled:** [`findings/identity-by-condition.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/identity-by-condition.md) — 0.983 with
> tahoe's baseline and 0.853 with k562's.

### B4. And in passing, for the documentation
Rate of degenerate runs (both forms: alternating loop and endless monotone list) and of lists
truncated at 4,096 tokens, now in **bf16**; list length per compound.

---

## C. What we are NOT going to answer, and it is worth saying out loud

**Whether the signatures are biologically correct.** There is no clean gold standard: all four
candidates are inside the fine-tuning (A6). Everything we measure is **internal consistency** —
whether the model uses the cell, whether it uses the drug — not biological accuracy. That is a limit
of the available material, not a choice.

---

## A11. Are the compounds that really do lower ATXN2 starting points for a drug?

**No.** Measured 5 Dec 2026 with `atxn2_hit_triage.py` over the 25 compounds of the gold standard
(active + specific in the counter-assays + confirmed in a second assay):

- **25 distinct Murcko scaffolds in 25 compounds.** No chemical series, no structure–activity
  relationship. 25 loose cases, not a family to optimise.
- **19 of 25 raise a structural alert** (RDKit's PAINS / Brenk / NIH). Six are phenol
  acyl-hydrazones (`hzone_phenol_A/B`), the classic PAINS; the rest, Michael acceptors, azo/diazo,
  nitro, phthalimide, saponin, polycyclic aromatic hydrocarbon.
- And the 6 "clean" ones do not survive a look at what they are: **etoposide** (topoisomerase II
  poison), **digoxin** (cardiac glycoside, the textbook false positive of cell assays),
  **β-zearalenol** (oestrogenic mycotoxin), **5-chloro-8-hydroxyquinoline** (metal chelator,
  promiscuous), **1-aminoacridine** (DNA intercalator) and a natural steroid.

That leaves **2–3** that look like real chemistry (CID 980159, 3751638, perhaps 23641076).

**Consequence for the screen we had planned:** the AUC was going to be computed against these
labels. A model that got them right would have learned to recognise etoposide and digoxin, which
lower ATXN2 because they kill or stress the cell. The experiment's ceiling was not the model: it was
the labels. This is normal in a primary screen — hence hit triage exists — but it means that
**"look for the compound in a public list of actives" is not a path**.
