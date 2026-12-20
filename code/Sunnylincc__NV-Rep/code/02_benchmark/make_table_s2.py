import os as _os; WORK = _os.environ.get("NVREP_WORK", _os.path.dirname(_os.path.abspath(__file__))); UPLOADS = _os.environ.get("NVREP_UPLOADS", _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "data"))  # configurable paths, see README
"""Table S2: compute cost and model size. Reads res_timing.csv (timing.py) and res_timing_nested.csv (timing_nested.py; NV-Rep at the K chosen
by nested cross-validation, with and without the cost of choosing K); scFoundation times come from the Colab run
(prep/scFoundation_embed.ipynb: RGC 7 min 52 s, MN 55 min 2 s on a T4 GPU). Writes Table_S2_compute.xlsx and table_s2.json (used by pptx/build_supp.js)."""
import json, pandas as pd
T = pd.concat([pd.read_csv("res_timing.csv"), pd.read_csv("res_timing_nested.csv")]); g = lambda ds, m: float(T[(T.dataset == ds) & (T.method == m)].seconds.iloc[0])
sec = {"NV-Rep": (g("RGC", "NV-Rep, final model at chosen K"), g("MN", "NV-Rep, final model at chosen K")),
       "NV-Rep, including choice of K": (g("RGC", "NV-Rep, including nested choice of K"), g("MN", "NV-Rep, including nested choice of K")), "GenePT": (g("RGC", "GenePT"), g("MN", "GenePT")),
       "scVI": (g("RGC", "scVI"), g("MN", "scVI")), "scGPT": (g("RGC", "scGPT"), g("MN", "scGPT")), "scFoundation": (472.0, 3302.0)}
info = {"NV-Rep": ("0.85 M (projection head)", "None; uses the public GenePT gene vectors", "CPU, 2 threads"),
        "NV-Rep, including choice of K": ("0.85 M (projection head)", "None; uses the public GenePT gene vectors", "CPU, 2 threads"),
        "GenePT": ("None (fixed gene vectors, weighted average)", "None; uses the public GenePT gene vectors", "CPU, 2 threads"),
        "scVI": ("1.34 M", "None; trained on each dataset", "CPU, 2 threads"),
        "scGPT": ("51 M", "13.2 million brain cells", "CPU, 2 threads"),
        "scFoundation": ("About 100 M (reported)", "About 50 million human cells (reported)", "NVIDIA T4 GPU")}
fmt = lambda t: f"{t:.1f} s" if t < 60 else f"{t / 60:.1f} min"
rel = lambda x: f"{x:.1f}×" if x < 10 else f"{x:,.0f}×"
nr, nn = sec["NV-Rep"]; rows = []
for m in ["NV-Rep", "NV-Rep, including choice of K", "GenePT", "scVI", "scGPT", "scFoundation"]:
    r, n = sec[m]
    rows.append({"Model": m, "Parameters": info[m][0], "Pretraining data": info[m][1], "Hardware": info[m][2],
                 "Time, RGC (575 cells)": fmt(r) + ("" if m == "NV-Rep" else f" ({rel(r / nr)})"),
                 "Time, MN (3,308 cells)": fmt(n) + ("" if m == "NV-Rep" else f" ({rel(n / nn)})"), "RGC_seconds": round(r, 2), "MN_seconds": round(n, 2)})
pd.DataFrame(rows).to_excel("Table_S2_compute.xlsx", index=False); json.dump(rows, open("table_s2.json", "w"), ensure_ascii=False); print(pd.DataFrame(rows))
