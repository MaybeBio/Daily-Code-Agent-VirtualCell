# Overnight run, 19–20 September 2026 — result

## Leaderboard

| entry | model | overall | rank |
|---|---|---|---|
| `Dr1drwuE7fXwlrHE6ALN` | model + Poisson sampler | 0.0102 | 604 |
| `llcHaL0zBoaWI9ROqYeu` | + amplitude calibration | 0.0175 | 590 |
| **`nkrlKJzvYUjJuAatU5Gw`** | **`gwps-lookup`** | **0.0948** | **390** |
| `7utiBHdWLexyajsTDVMQ` | `gwps-lookup-x2` | 0.0705 | 474 |

**Overall ×5.4 and 200 places**, from deleting the model from the path rather
than improving it.

## Why

269 of the 300 challenge targets are measured directly in the K562 genome-wide
Replogle screen; both essential screens cover **zero**. And none of the 300 is
an essential gene, while the RPE1 screen this project validated on is 58%
essential. The track had been training on 2,057 essential genes to predict 300
non-essential ones whose answers were already public.

What ships now: each target's own gwps profile transferred to the context, the
31 uncovered ones from the old programs+DepMap model with the target gene
knocked down, the context's own controls as the baseline, Poisson sampling.

## The A/B, and what it bought

Doubling the transferred fold changes improves discrimination (+0.394 →
+0.442), reach, fid and jac — four of six — and loses `nmae` (+0.063 →
−0.142), which costs more than all of it. Locally that trade looked cheap (16%
MAE); on the reference-normalised aggregate it is decisive. **Amplitude stays
at ×1, and `nmae` is the binding constraint on any future amplitude change.**

## Standing: `fid` and `jac` are still negative

Both measure which genes move and in which direction. They improved (−0.035 →
−0.021, −0.017 → −0.012) but remain the only negative metrics.

## Next two slots (after 00:00 UTC)

1. **`val_arrest135.vcc`** — already built. Adds the essentiality-gated arrest
   direction (RPE1 minus its own gwps lookup) per context by p53-target
   expression. On RPE1's essential genes it doubles DE overlap; on
   non-essential ones it is nearly neutral, so this is a genuine open question.
   Contexts B and C carry 10–20× context A's TP53 message, so if it works
   anywhere it works there.
2. **lookup × 0.7** — `nmae` is the binding metric and the cross-line
   least-squares optimum is 0.333, so the amplitude curve should be probed
   downward as well as up. Needs one generation run (~35 min).

Everything else measured overnight is in `reports/gates.md`, Stages 15–17b.
