import os as _os; WORK = _os.environ.get("NVREP_WORK", _os.path.dirname(_os.path.abspath(__file__))); UPLOADS = _os.environ.get("NVREP_UPLOADS", _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "data"))  # configurable paths, see README
"""Wall-clock cost of building each representation on the same CPU (2 threads), seed 42 split.
NV-Rep = stage 1 (top-20 GenePT vectors) + stage 2 (supervised contrastive head on training cells).
scGPT times come from its own embedding logs on the same machine (CPU, brain checkpoint).
Writes res_timing.csv. Usage: python timing.py"""
import sys, os, re, glob, time, warnings; warnings.filterwarnings("ignore")
import numpy as np, pandas as pd
rows = []
for ds in ["RGC", "MN"]:
    sys.argv = ["x", ds, "42"]
    src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "fm_plus_nvrep.py")).read().split("\nseed = (")[0]
    t0 = time.time(); exec(src); t_load = time.time() - t0
    task = "subtype" if ds == "RGC" else "4class"; y = lab[task]
    tr, te = train_test_split(np.arange(n), test_size=.2, stratify=y, random_state=42)
    t0 = time.time(); E1 = topk_embed(L, genes); E2 = topk_embed(L, genes, exclude=HK); t1 = time.time() - t0
    t0 = time.time(); Z = nvrep_module(E1, E2, y, tr, 42); t2 = time.time() - t0
    t0 = time.time(); G = genept_w(L, genes); tg = time.time() - t0
    t0 = time.time(); V = scvi_latent(HVG, 42); tv = time.time() - t0
    for m, s in [("NV-Rep stage 1", t1), ("NV-Rep stage 2", t2), ("NV-Rep total", t1 + t2), ("GenePT", tg), ("scVI", tv)]:
        rows.append(dict(dataset=ds, n_cells=n, method=m, seconds=round(s, 2), hardware="CPU, 2 threads"))
    logs = glob.glob(os.path.join(WORK, "logs", "log_gpt_RGC_*.txt")) if ds == "RGC" else glob.glob(os.path.join(WORK, "logs", "chunks", "log_42_*.txt"))
    secs = [int(re.search(r"embedding \(\d+, 512\) (\d+)s", open(f).read()).group(1)) for f in logs]
    rows.append(dict(dataset=ds, n_cells=n, method="scGPT", seconds=float(np.mean(secs) if ds == "RGC" else np.sum(secs)), hardware="CPU, 2 threads (embedding logs)"))
    print(pd.DataFrame(rows).tail(6), flush=True)
pd.DataFrame(rows).to_csv("res_timing.csv", index=False)
# parameter counts (scVI counted on the MN model, 2,000 genes; NV-Rep head with 1,536-d input; scGPT from its checkpoint)
c = X[:, HVG].copy(); c.data = np.round(np.clip(c.data, 0, None)); b = ad.AnnData(sp.csr_matrix(c)); scvi.model.SCVI.setup_anndata(b)
vi = scvi.model.SCVI(b, n_hidden=128, n_latent=128, n_layers=1, dropout_rate=0.1, gene_likelihood="zinb")
P = dict(scVI=sum(p.numel() for p in vi.module.parameters()), **{"NV-Rep": sum(p.numel() for p in Head(1536).parameters())})
pd.DataFrame([dict(method=k, parameters=v) for k, v in P.items()]).to_csv("res_model_params.csv", index=False); print(P)
