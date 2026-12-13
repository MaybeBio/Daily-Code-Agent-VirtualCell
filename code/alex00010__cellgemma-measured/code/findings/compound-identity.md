# The signature CellGemma writes DOES identify the compound: Success 0.903

**6 Dec 2026.** `analysis_identity.py`, run once over the 100 bf16 runs as soon as they
reached 100. Preregistration: `preregistrations/compound-identity.md`, written on 5 Dec
**before a single run was generated**, with the measurement, the null and the three reading
thresholds closed. Output in `findings/identity-output.txt`.

## The result

- **100 usable runs**, none discarded. 10 compounds × 10 runs each.
- **Success 0.903** (chance 0.5; measured null 0.497 with 95 % CI 0.403–0.583), **p = 0.0001** with
  10,000 permutations of the labels.
- **MRR 0.804**, p = 0.0001.

The preregistration fixed three readings. The one that came out is the third, the highest:

> "Success ≥ **0.65** and p < 0.05 → **usable chemical signal**. Then — and only then — does it make
> sense to raise a screen again, with replicates."

**And the preregistration explicitly said it expected the middle rung** ("it is the result we expect
from what has been measured so far"). It came out better than predicted, and that has to be said
too.

What Success 0.903 means in plain terms: given a run, the 10 compounds are ranked by similarity to
the **other** replicates of each, and the true one comes out on average **almost always first**
(0.903 on a scale where 1 is always first and 0.5 is chance).

## Why this design is not circular

It uses **no external label**. Tahoe-100M, SciPlex 3, EmeraldBay and L1000 are inside the model's
fine-tuning, so comparing against them would be circular; here the only label is the compound's
identity, which we put there ourselves. The null is Chem2Gen-Bench's: permute the labels keeping the
similarities fixed.

**The length control was validated before generating**: in synthetic data, 10 compounds with
different typical lengths and random genes give Success 0.474 with p = 0.70. The Jaccard absorbs
length and gives no false positive.

## One deviation from the preregistration, declared

The preregistration of 5 Dec excluded runs with **sign alternation ≥ 0.95**. Half an hour
later,, it was measured that **alternating is not degenerating**: it is the model's normal
format, an interleaved `+gene -gene` list with no repeated genes (memory
`truncadura-es-bucle-degenerado`). The script implements the corrected criterion — degenerate =
**repeats genes**, fewer than 50 % distinct — and that is why it discards none.

It is the right decision and it is dated before the analysis, but it is a deviation and it gets
said. Under the old criterion 68 of the 100 runs would have been thrown away, which are precisely
the well-formed ones (`findings/the-prompt-without-the-wrapper.md`).

## What it says and what it does not

**It says:** what the model writes depends on the drug you describe to it. With 10 compounds and 10
replicates, the compound is recovered from its own signature. It is the positive answer to "does it
use the drug, or does it always write the same thing?".

**It does not say** that the signatures are biologically correct: there is no gold standard that is
not circular. It also says nothing about ATXN2. And 10 compounds are not chemical space: it is a
**lower bound** on what the model distinguishes.

**And it should be read alongside the rest of that day's results.** The model distinguishes compounds
(this), but its decoder cannot see which gene it is, the final number is 1 % your cell, and when
choosing which genes to name the prior beats the control's expression. Both things fit together:
**stage 1 uses the drug; what is not demonstrated is that it uses the cell**.

## Phase B

The preregistration requires comparing recovery with the right cell and with the swapped one.
`identity_by_condition.py` breaks it down, and also tries the crossed version (ranking a tahoe run
by its similarity to the k562 runs of the same compound), which is phase B's question in its
cleanest form. Results in `findings/identity-by-condition.md`.

## Reproduce

    .venv/Scripts/python.exe -I scripts/analysis_identity.py --smoke   # validates itself on synthetic data
    .venv/Scripts/python.exe -I scripts/analysis_identity.py            # ~30 min, 10,000 permutations
    .venv/Scripts/python.exe -I scripts/identity_by_condition.py
