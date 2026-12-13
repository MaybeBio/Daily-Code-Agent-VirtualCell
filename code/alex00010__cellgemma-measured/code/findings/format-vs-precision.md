# Is it the format or the 4 bits? Mostly not the 4 bits

**7 Dec 2026.** Script `format_vs_precision.py`, output in `findings/format-vs-precision.txt`.
No GPU: runs already stored.

The unwrapped batch behind the "69 % against 86 %" contrast was also the 4-bit one, so the two
causes were not separated. The repository already holds a 4-bit batch **with** the wrapper: the 64
fetal-globin runs.

| batch | runs | only "+" | sign agreement (named in >= 10 runs) |
|---|---|---|---|
| bf16, wrapper | 40 | 0 | 86.4 % |
| 4-bit, wrapper (globin) | 64 | 0 | 90.5 % |
| 4-bit, **no** wrapper | 112 | 61 | 69.0 % |

4-bit runs with the wrapper show neither the low agreement nor the all-"+" lists. That points at the
format. It does not prove it: globin runs are knockdowns, the other two batches are compounds.

## And a correction against the size of the gap

112 runs were being compared with 40, and the number of runs changes which genes pass the
threshold. With 40 runs on both sides (500 draws):

| named in >= | bf16, wrapper | 4-bit, no wrapper (95 % of draws) | gap |
|---|---|---|---|
| 3 | 87.5 % | 65.6 % (59.5–70.8) | 22 pt |
| 5 | 87.8 % | 71.1 % (64.1–77.5) | 17 pt |
| 10 | 86.4 % | 78.6 % (63.9–84.3) | **8 pt** |

The direction holds at the three thresholds. The 17-point figure at threshold 10 does not: at equal
size it is about 8. Still not done: the same compounds at 4-bit with the wrapper.
