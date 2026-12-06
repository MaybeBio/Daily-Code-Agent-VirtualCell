"""At which layer does each level of cell-type annotation saturate (Table S3, blood)?

For the 8 (l1), 31 (l2) and 58 (l3) types, the first layer whose validation macro-F1 is within 2 % of the best layer.
l2 and l3 come from the probes of probe.py. l1 is not a target there, so its probes are fitted here in the same way.
Writes results/hierarchy_saturation.csv.
"""
import numpy as np
import pandas as pd

from common import MODELS, fit_cls, labels, load, standardise

D = load()
S = D.S
y1, n1 = labels(D.obs["celltype.l1"], S["train"])
pr = pd.read_csv("results/probe_results.csv")
pr = pr[(pr.pooling == "mean") & (pr.split == "val") & (pr.metric == "macro_f1")]
rows = []
for m, L in MODELS.items():
    E = np.load(f"emb/{m}_mean.npy", mmap_mode="r")
    val = {"l1": np.array([fit_cls(standardise(E[:, l], S["train"]), y1, n1, S["train"], S["val"])[3] for l in range(L + 1)])}
    for lev in ["l2", "l3"]:
        val[lev] = pr[(pr.model == m) & (pr.task == f"celltype_{lev}")].sort_values("layer").value.to_numpy()
    for lev, v in val.items():
        rows.append(dict(model=m, level=lev, blocks=L, saturation_layer=int(np.argmax(v >= 0.98 * v.max()))))
h = pd.DataFrame(rows)
h.to_csv("results/hierarchy_saturation.csv", index=False)
print(h.to_string(index=False))
