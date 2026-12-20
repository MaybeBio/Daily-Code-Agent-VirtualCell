"""Check that the nvrep package reproduces the benchmark's nested results on the RGC subtype task.

    python tests/check_nvrep_matches_benchmark.py            # seeds 42, 123, 456 (about 5 min on 2 CPU cores)

Needs the RGC input and GenePT vectors under data/ (or NVREP_UPLOADS), as described in 02_benchmark/README.md.
Expected output, for every seed, the same K, the same inner scores and the same test accuracy as
results/benchmark/nested_metrics_RGC.csv.
"""
import os
import sys

import numpy as np
import pandas as pd
import torch
from sklearn.model_selection import train_test_split

torch.set_num_threads(2)
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)
sys.path.insert(0, os.path.join(REPO, "02_benchmark"))
import genept_lib as G  # noqa: E402  (loads the counts exactly as the benchmark does)
from nvrep import NVRep, knn_predict, load_gene_vectors  # noqa: E402

X, genes, lab, _ = G.load_counts("RGC")
y = lab["subtype"]
gv, gidx = load_gene_vectors(f"{G.G}/genept_ada_subset.npy", f"{G.G}/genept_ada_subset_genes.txt")
R = os.path.join(REPO, "results", "benchmark")
if not os.path.exists(f"{R}/nested_metrics_RGC.csv"):
    sys.exit("results/benchmark/nested_metrics_RGC.csv is needed for this check; result tables will be added on publication.")
NK = pd.read_csv(f"{R}/nested_metrics_RGC.csv")
IN = pd.read_csv(f"{R}/nested_inner_RGC.csv")
ok = True
for s in [42, 123, 456]:
    row = NK[(NK.task == "subtype") & (NK.seed == s) & (NK.variant == "+ NV-Rep")].iloc[0]
    tr, te = train_test_split(np.arange(X.shape[0]), test_size=0.2, stratify=y, random_state=s)
    m = NVRep(gv, gidx, seed=s)
    Z = m.fit_transform(X, genes, y, tr)
    p, _, _ = knn_predict(Z, y, tr, te)
    acc = (p == y[te]).mean()
    inner = IN[(IN.task == "subtype") & (IN.seed == s)].set_index("K").inner_accuracy.to_dict()
    d = max(abs(inner[k] - v) for k, v in m.inner_scores_.items())
    same = m.k_ == row.K_selected and abs(acc - row.Accuracy) < 1e-9 and d < 1e-9
    ok &= same
    print(f"seed {s}  K {m.k_} (saved {row.K_selected})  accuracy {acc:.4f} (saved {row.Accuracy:.4f})  "
          f"inner max difference {d:.1e}  {'OK' if same else 'DIFFERENT'}", flush=True)
print("all identical" if ok else "differences found")
