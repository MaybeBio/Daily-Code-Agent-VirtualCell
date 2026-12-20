"""Average the MLP-reader results over the three seeds (run after the reader stage of run_experiments.sh).

Each reader run (reader_probe.py, one seed) writes summary_k30.csv with one row per method and test section,
plus an "all test" row (all test cells together). This script takes the "all test" JS of every seed and writes
  results/a3_reader/a3_3seeds_summary.csv          MERFISH: method, mean, std, min, max over seeds 0-2
  results/reader_xen_cosmx/reader_3seeds_summary.csv  Xenium and CosMx: ds, method, mean, std
std is the sample standard deviation (ddof = 1), as pandas computes it.
"""
from pathlib import Path
import pandas as pd

R = Path(__file__).resolve().parents[1] / "results"


def all_test(folder):
    d = pd.read_csv(folder / "summary_k30.csv")
    return d[d.section == "all test"].set_index("method").js_mean


# MERFISH: seeds 0-2 in a3_reader/seed<s>/
m = pd.concat([all_test(R / "a3_reader" / f"seed{s}") for s in range(3)], axis=1)
out = pd.DataFrame({"mean": m.mean(axis=1), "std": m.std(axis=1), "min": m.min(axis=1), "max": m.max(axis=1)}).sort_values("mean")
out.rename_axis("method").to_csv(R / "a3_reader" / "a3_3seeds_summary.csv")

# Xenium and CosMx: <ds>_seed<s>/ in reader_xen_cosmx/
rows = []
for ds in ["cosmx", "xenium"]:
    x = pd.concat([all_test(R / "reader_xen_cosmx" / f"{ds}_seed{s}") for s in range(3)], axis=1)
    rows.append(pd.DataFrame({"ds": ds, "method": x.index, "mean": x.mean(axis=1).values, "std": x.std(axis=1).values}).sort_values("mean"))
pd.concat(rows).to_csv(R / "reader_xen_cosmx" / "reader_3seeds_summary.csv", index=False)
print("written a3_3seeds_summary.csv and reader_3seeds_summary.csv")
