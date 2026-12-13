# The 86 % of the sign, with its control measured over the same genes

**Measured on 6 Dec 2026** with `sign_robustness.py`. Raw output:
`findings/sign-robustness.txt`. These are the 40 bf16 runs with the k562 baseline — the only ones
that can be scored against Norman 2019 — with a properly formed prompt.

## The hole that gets fixed

`sign_by_batch.py` gave EMITTED 86.4 %, PRIOR 88.0 % and BRAIN (negative control) 56.5 %. The ~30
points of difference are what supports the accuracy being **specific** and not "nearly everything
goes up". But those numbers **were not over the same genes**: the 86.4 % came from the 551 genes
shared by emitted, real and prior, and the 56.5 % from the 510 shared by emitted and brain. Part of
the difference could have been the set.

**Over the 500 genes present in all four vectors:**

| | accuracy | null | p |
|---|---|---|---|
| EMITTED vs real K562 | **86.2 %** | 51.5 % | 9e-61 |
| PRIOR vs real K562 (positive control) | 88.2 % | 53.0 % | 3e-64 |
| EMITTED vs brain (negative control) | **57.4 %** | 50.5 % | 0.0011 |

**Separation: +28.8 points.** The hole did not change the result: the 30 points were real. The
figures cited from now on are these, not ones from different sets.

Two notes that go with them:

- The brain is **not at chance**: 57.4 % with p = 0.0011. There is a small generic component, and it
  is better to say so than to present the control as a clean 50 %.
- The prior stays **two points above** the model, consistent with switching the model on not
  improving the direction it already carries written down (`findings/prior-vs-emitted.md`,
  p = 0.27).

## Does the accuracy live only in the easy genes?

A gene that moves a lot in real K562 is easy to get right. Split into quarters by |real delta|:

| quarter | genes | EMITTED | brain | p |
|---|---|---|---|---|
| 1 (move least) | 125 | **73.6 %** | 59.2 % | 3.5e-04 |
| 2 | 125 | 82.4 % | 56.8 % | 2.7e-14 |
| 3 | 125 | 90.4 % | 53.6 % | 4.2e-13 |
| 4 (move most) | 125 | **98.4 %** | 60.0 % | 1.6e-08 |

**The 86 % is an average that hides a ramp from 74 to 98.** It does not live only in the easy ones —
in the hardest quarter it is still 14 points above brain and significant — but anyone who wants to
use this for a gene that barely moves should count on **74 %**, not 86 %.

## And if the unit is the runs, not the genes?

The p above treats 500 genes as independent, and they come from the same 40 runs. Resampling **runs**
(500 bootstraps): median **86.1 %**, 95 % CI **84.0–91.2 %**. The point estimate falls inside and the
interval is narrow: it is not a pseudoreplication artefact.

## Correctness control

Without filtering by quarter or resampling, this script reproduces `sign_by_batch.py`'s 86.4 % over
the old set. If it did not, the thing that was wrong would be this script.

## The sentence that stands

> **With a properly formed prompt, the sign it emits for K562 is right 86.2 % of the time against
> real data, against 57.4 % for the same emitted output scored against a brain vector over the same
> 500 genes: 29 points of specificity. The accuracy rises with how much the gene moves (74 % in the
> quarter that moves least, 98 % in the one that moves most) and survives resampling runs (95 % CI
> 84–91 %). Its prior stays two points ahead.**
