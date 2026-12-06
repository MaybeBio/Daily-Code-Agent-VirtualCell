"""A cell-level H1 harness file: the VCC 2025 H1 screen as a Nadig-style dense h5ad.

The pseudobulk H1 bench (stage57) is the only harness on the board's platform
(Arc CRISPRi + 10x Flex), but it scores pds alone. The board's other members --
mse above all, which scores on both le30 harnesses and 0 on the board -- need
cells. This writes up to 400 cells per target for all 300 H1 targets (train,
validation and test pooled) plus 4000 non-targeting cells, on the genes H1's
controls express, in the layout src/stage10_submission reads for Nadig lines
(dense X, obs['gene']).

    python -m src.stage62_h1_cells   -> data/raw/vcc2025/h1_harness.h5ad
"""
import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

RAW = "data/raw/vcc2025"
SEED, CELLS, NTC, MIN_UMI = 0, 400, 4000, 0.5
rng = np.random.default_rng(SEED)

parts = []
for name in ["Training", "Validation", "Test"]:
    A = ad.read_h5ad(f"{RAW}/adata_{name}.h5ad", backed="r")
    parts.append((name, A, A.obs["target_gene"].astype(str).to_numpy()))
genes = np.asarray(parts[0][1].var_names, dtype=str)

# controls first, to choose the gene set
ntc = [(k, np.where(lab == "non-targeting")[0]) for k, (_, _, lab) in enumerate(parts)]
pool = [(k, r) for k, rows in ntc for r in rows]
pick = rng.choice(len(pool), NTC, replace=False)
sel = {k: [] for k in range(len(parts))}
labels = {k: [] for k in range(len(parts))}
for i in pick:
    k, r = pool[i]
    sel[k].append(r)
    labels[k].append("non-targeting")
for k, (_, _, lab) in enumerate(parts):
    for t in sorted(set(lab) - {"non-targeting"}):
        rows = np.where(lab == t)[0]
        take = rng.choice(rows, min(CELLS, len(rows)), replace=False)
        sel[k] += list(take)
        labels[k] += [t] * len(take)

blocks, obs = [], []
for k, (name, A, _) in enumerate(parts):
    rows = np.array(sel[k])
    order = np.argsort(rows)
    X = A.X[rows[order]]
    X = sp.csr_matrix(X)
    inv = np.empty_like(order)
    inv[order] = np.arange(len(order))
    blocks.append(X[inv])
    obs += labels[k]
    print(f"{name}: {len(rows)} cells read")
X = sp.vstack(blocks).tocsr()
obs = np.array(obs)
ctrl = obs == "non-targeting"
mean = np.asarray(X[ctrl].mean(0)).ravel()
keep = mean >= MIN_UMI
X = X[:, keep].astype(np.float32).toarray()
out = ad.AnnData(X, obs=pd.DataFrame({"gene": obs}, index=[f"c{i}" for i in range(len(obs))]),
                 var=pd.DataFrame(index=genes[keep]))
out.write_h5ad(f"{RAW}/h1_harness.h5ad", compression="gzip")
print(f"h1_harness: {out.shape}, {len(set(obs)) - 1} targets, {keep.sum()} genes >= {MIN_UMI} UMI")
