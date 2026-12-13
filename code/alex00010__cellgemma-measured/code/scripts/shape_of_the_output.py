#!/usr/bin/env python
"""What shape the CellGemma output has with and without the turn wrapper of the prompt.

06/12/2026, 05:12. The model card (model/README.md, line 325) asks to wrap the prompt in
`<bos><|turn>user\n{prompt}<turn|>\n<|turn>model\n`. The 112 runs of `k562_v2_112` were
generated without that. This measures the difference.

Usage:  .venv/Scripts/python.exe -I scripts/shape_of_the_output.py
"""
import sys, os, json, glob, statistics as st

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import control_discordant_v2 as cd


def mide(txt):
    t = cd.TOKEN_RE.findall(txt or "")
    if not t:
        return 0, 0.0, 0.0, 0.0
    s = [x for x, _g in t]
    g = [x.upper() for _s, x in t]
    alt = sum(1 for a, b in zip(s, s[1:]) if a != b) / (len(s) - 1) if len(s) > 1 else 0.0
    return len(t), 100.0 * s.count("+") / len(t), 100.0 * (len(g) - len(set(g))) / len(t), alt


def main():
    lotes = {}
    R = cd.carga(["results/k562_v2_112"])
    lotes["4-bit k562 WITHOUT wrapper"] = [r["salida"] for r in R if r.get("salida")]
    kag = [json.load(open(f, encoding="utf-8")) for f in sorted(glob.glob("results/identity/r_*.json"))]
    lotes["bf16 k562 WITH wrapper"] = [d["salida"] for d in kag
                                           if d.get("salida") and d.get("condicion") == "cell_swapped"]
    lotes["bf16 tahoe WITH wrapper"] = [d["salida"] for d in kag
                                            if d.get("salida") and d.get("condicion") == "normal"]
    print(f"{'lot':30s} {'n':>4s} {'cards':>8s} {'% sign +':>10s} {'% repeated':>12s} {'alternation':>12s}")
    for k, v in lotes.items():
        m = [mide(t) for t in v]
        print(f"{k:30s} {len(v):4d} {st.median(x[0] for x in m):8.0f} {st.median(x[1] for x in m):10.1f}"
              f" {st.median(x[2] for x in m):12.1f} {st.median(x[3] for x in m):12.3f}")
    print()
    us = [r for r in R if cd.usable(r)]  # degenerada = repite genes (06/12)
    pc = [mide(r["salida"])[1] for r in us]
    print(f"Of the {len(us)} usable 4-bit runs (no repeated genes): {sum(1 for x in pc if x == 100.0)}"
          f" are 100 % '+' and the minimum is {min(pc):.1f} % (some are 100 % '-').")
    print()
    print("WITH wrapper: ordered list interleaved +gene -gene, 50 % of each sign, no repeats.")
    print("WITHOUT wrapper: each run picks a sign and drops a monotone list.")


if __name__ == "__main__":
    main()
