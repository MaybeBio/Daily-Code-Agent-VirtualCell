# The chemistry replication: it does NOT replicate, and the headline is withdrawn

Measured on 7 Dec 2026 over `results/chemistry_nolit/` (144 runs: 24 compounds × 6 replicates, none
with fewer than 6). Script `chemistry_without_literature.py`, criterion written beforehand in
`preregistrations/chemistry-without-literature.md`, compound list sealed `3468e4fa…3cb4e99a`
**before** generating anything (the script checks the seal and aborts if it does not match: it
matched).

## The question

On 6 Dec the 72 runs of 12 similar-compound pairs gave ρ(structural Tanimoto, gene-signature
Jaccard) = **+0.382**, outside its null (p = 0.0189). If real, CellGemma reads the compound's
chemistry and does not merely remember its CID, and then screening new compounds is possible. But
the per-compound bootstrap gave **54 % power**: with that sample, a real effect of that size is
detected less than half the time, and such a positive is as compatible with luck as with signal.

The replication is twice the compounds (24, 12 new pairs), with the same activity class within each
pair so that chemistry does not ride along with pharmacology.

## The result

| measure | ρ | null (95 % CI, 10,000 shuffles) | p | outside? |
|---|---|---|---|---|
| raw | **+0.093** | −0.188 to +0.227 | 0.382 | **inside** |
| without signature size | +0.093 | −0.172 to +0.213 | 0.338 | inside |
| without closeness to training | +0.117 | −0.189 to +0.224 | 0.271 | inside |
| without both | +0.098 | −0.175 to +0.205 | 0.312 | inside |

**IT DOES NOT REPLICATE.** The main ρ falls inside its own null, and so do the three partials. The
preregistration said what to do in this case, in these words: *"if ρ falls inside its null, the
chemistry headline is withdrawn"*. It is withdrawn.

The sign does not flip: ρ is still positive, just small and indistinguishable from chance. At ~80 %
power this does **not** prove the effect is zero; it proves the +0.382 was too large. The two
measurements together (+0.382 and +0.093) average **+0.237**, which is the best number available and
which neither sample is large enough to distinguish from chance on its own.

## The positive control passed

The preregistration required checking that the statistic's axis has resolution **before** reading
anything, because a Jaccard that distinguishes nothing cannot correlate with anything:

- Jaccard between replicates of the **same** compound: **0.499**
- Jaccard between **different** compounds: **0.152**
- difference **+0.347**, far above the 0.10 the criterion required

Consensus signatures (genes marked `+` in ≥ 4 of 6 replicates) run from 115 to 255 genes, and the
observed Jaccard between pairs spans 0.003–0.770. The axis measures. The negative is the model's,
not the rig's.

## What can be seen, and why it does not change the reading

Secondary 3 asked to look pair by pair. The 12 split into two clean groups:

| pair | Tanimoto | Jaccard | excess over the typical between pairs (0.183) |
|---|---|---|---|
| P08 | 0.716 | **0.770** | +0.587 |
| P12 | 0.817 | **0.716** | +0.533 |
| P11 | 0.809 | **0.710** | +0.527 |
| P10 | 0.774 | **0.642** | +0.459 |
| P01 | 0.413 | 0.420 | +0.237 |
| P05 | 0.591 | 0.409 | +0.226 |
| P04 | 0.590 | 0.247 | +0.064 |
| P06 | 0.592 | 0.227 | +0.044 |
| P09 | 0.736 | 0.055 | −0.128 |
| P02 | 0.431 | 0.044 | −0.139 |
| P07 | 0.703 | 0.039 | −0.144 |
| P03 | 0.438 | 0.031 | −0.152 |

Six pairs of twelve have signatures more alike than usual, four of them far more. Over the 12 pairs,
ρ(Tanimoto, Jaccard) = **+0.538**. That is what produced the +0.382 on 6 Dec.

But **P09 and P07, with Tanimoto 0.74 and 0.70, are below typical**. Two nearly identical compounds
giving signatures with nothing in common destroy the "it reads the structure" explanation: if it
read it, it could not fail precisely there. And secondary 1 closes it from the other side: dropping
the analogues and keeping the **254 pairs with Tanimoto < 0.30**, ρ = **+0.008**. Outside the
analogues there is nothing.

The honest reading: signature similarity between two **very** similar compounds is sometimes high,
but erratically, and in the range where it would be useful for screening (different compounds) there
is no signal. That is compatible with the model recognising a few specific pairs — from memory, from
the name, or because they share a target — and not with it reading the structure.

## What stands

- **Withdrawn**: "CellGemma reads chemical structure". Not cited as a property of the model.
- **Still standing**, measured separately with its own control: *it identifies the compound*
  (Success 0.903, p = 0.0001) and keeps identifying it with the cell swapped
  (`findings/identity-by-condition.md`). What it writes depends on the drug; what does not hold is
  that it depends on its **chemistry**.
- **Not possible**: screening new compounds from their structure. With ρ = +0.008 between
  non-analogues there is nothing to extrapolate.
- **The rig is good for something else**: the resolution control (0.499 within against 0.152
  between) says the 6-replicate consensus signatures are stable and do distinguish compounds. That
  is the basis of **per-compound** screening, which does fit.

## Method note

This is the second time in the repo that an underpowered positive does not survive replication (the
first, the discordant genes: `findings/cell-swapped.md`). The pattern has a name: a ρ of 0.3–0.4
with 10–12 independent units is not a result, it is a hypothesis. The rule that comes out of here,
now in `RESEARCH-LINE.md`: **measure power before reporting the headline, not after**; below 80 %,
the finding is logged as open and not cited until it replicates.

What worked: the criterion was written, with the compound list sealed, **before** a single number
was seen. There was no room to move the goalposts, and no need to argue about whether they moved.
