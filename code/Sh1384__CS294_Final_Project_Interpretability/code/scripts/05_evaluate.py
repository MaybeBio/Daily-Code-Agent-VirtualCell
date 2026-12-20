"""Stage 5 (CPU): metrics for every (direction, alpha), alpha selection on VAL, report on TEST.

Effectiveness  E = clip(energy-distance reduction to real target cells, 0, 1)      [final cell embedding]
Specificity    S = rescaled fraction of cells whose nuisance label (cell type) is preserved
Validity       V = clip(Spearman(steering-induced delta predicted expression, measured logFC), 0, 1)
Composite          = harmonic mean(E, S, V)   (AxBench-style); alpha chosen per direction on VAL only.
Additional: probe flip rate, axis shift, off-axis displacement, selectivity, subtype-consistent NN matching,
agreement with an independent experimental signature, program-level co-activation / off-target z-scores.
"""
import argparse
import json
import os
import pickle

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy import stats

from scsteer import data as D
from scsteer.common import load_dataset
from scsteer.metrics import EmbeddingReference, geneset_z, signature_agreement

p = argparse.ArgumentParser()
p.add_argument("--run", required=True)
p.add_argument("--dataset", required=True)
p.add_argument("--layer", type=int, required=True)
p.add_argument("--level", default="token")
p.add_argument("--tier", type=int, default=1)
p.add_argument("--tag", default="")
p.add_argument("--indep", default=None, help="independent signature csv name (data/processed/independent)")
p.add_argument("--nuisance", default="cell_type")
p.add_argument("--alpha_from", default=None, help="*_selected.parquet of another run: reuse its per-direction alpha (transfer)")
p.add_argument("--ref_run", default=None, help="fit the embedding reference on TRAIN cells of this run instead")
p.add_argument("--readout", default=None, choices=["decoder", "ridge", "none"],
                help="expression readout for V / fid* / ind* / program metrics. decoder = the model's cell-embedding "
                     "decoder outputs stored by 04 (default when present); ridge = linear ridge PROBE fit here on TRAIN "
                     "unsteered cells, final-embedding PCA coords -> measured log-normalised expression (default when "
                     "04 stored no decoder outputs, e.g. Geneformer; not part of the model); none = skip them")
p.add_argument("--ridge_lambda", type=float, default=1.0)
p.add_argument("--root", default="results")
a = p.parse_args()

src = f"{a.root}/acts/{a.run}"
sdir = f"{a.root}/steer/{a.run}/L{a.layer}_{a.level}{a.tag}"
R = np.load(f"{sdir}/steer_tier{a.tier}.npz", allow_pickle=True)
info = json.load(open(f"{sdir}/directions_tier{a.tier}.json"))
meta = pd.read_parquet(f"{src}/meta.parquet")
pca = pickle.load(open(f"{sdir}/pca.pkl", "rb"))
tr = (meta["split"] == "train").values
if a.ref_run:
    rmeta = pd.read_parquet(f"{a.root}/acts/{a.ref_run}/meta.parquet")
    rtr = (rmeta["split"] == "train").values
    ref_E, ref_y, ref_n = np.load(f"{a.root}/acts/{a.ref_run}/final_emb.npy")[rtr], rmeta["y"].values[rtr], rmeta[a.nuisance].astype(str).values[rtr]
else:
    ref_E, ref_y, ref_n = (np.load(f"{src}/final_emb.npy")[tr], meta["y"].values[tr],
                           meta[a.nuisance].astype(str).values[tr])
# metrics live in the UNWHITENED PCA-50 space of the final embedding (Zs were stored whitened)
sd = np.sqrt(pca.explained_variance_).astype(np.float32)
Ztr = pca.transform(ref_E).astype(np.float32) * sd
nuis = meta[a.nuisance].astype(str).values
ref = EmbeddingReference(Ztr, ref_y, {a.nuisance: ref_n} if ref_n is not None else {}, n_pc=None)
n_cls = len(np.unique(ref_n)) if ref_n is not None else 2

# ---- measured expression signatures (per split) on the gene panel
ad = load_dataset(a.dataset)
panel = list(R["panel_genes"])
X = ad[:, panel].X[meta["adata_idx"].values].tocsr().astype(np.float32)
lib = np.asarray(ad.X[meta["adata_idx"].values].sum(1)).ravel()
X = sp.diags(1e4 / np.maximum(lib, 1)) @ X
X.data = np.log1p(X.data)


def lfc(rows_t, rows_s):
    return np.asarray(X[rows_t].mean(0)).ravel() - np.asarray(X[rows_s].mean(0)).ravel()


real = {}
for sp_ in ("val", "test"):
    if f"rows_{sp_}_tgt" in R and len(R[f"rows_{sp_}_tgt"]) and f"Z_{sp_}_src" in R:
        real[sp_] = lfc(R[f"rows_{sp_}_tgt"], R[f"rows_{sp_}_src"])
trr = tr if tr.any() else np.ones(len(meta), bool)
real["train"] = lfc(np.where(trr & (meta["y"] == 1))[0], np.where(trr & (meta["y"] == 0))[0])
base_expr = np.asarray(X[trr].mean(0)).ravel()
indep = None
if a.indep:
    s = D.load_independent_signature(a.indep).dropna(subset=["logFC"])
    indep = dict(zip(s["gene"], s["logFC"]))

# ---- expression readout. "decoder" (scGPT) leaves everything below unchanged.
READOUT = a.readout or ("decoder" if any(k.startswith("pred_") for k in R.files) else "ridge")
if READOUT == "ridge":
    # Linear ridge PROBE fit by us (NOT part of the model): whitened PCA-50 coords of the final cell embedding
    # of unsteered TRAIN cells -> measured log-normalised expression of the gene panel. Applied to steered
    # embeddings it gives predicted-expression deltas; being linear, mean prediction = prediction at the mean.
    _E = np.load(f"{src}/final_emb.npy")
    _Zr = pca.transform(_E[trr]).astype(np.float64)
    _zm = _Zr.mean(0)
    _Xtr = X[np.where(trr)[0]]
    ridge_b = np.asarray(_Xtr.mean(0)).ravel()
    ridge_W = np.linalg.solve((_Zr - _zm).T @ (_Zr - _zm) + a.ridge_lambda * np.eye(_Zr.shape[1]),
                              np.asarray(_Xtr.T @ (_Zr - _zm)).T)  # [n_pc, genes]

    def ridge_pred(Zw):
        """mean predicted expression of a set of cells given their whitened PCA coords."""
        return (np.asarray(Zw, dtype=np.float64).mean(0) - _zm) @ ridge_W + ridge_b

    _va = (meta["split"] == "val").values
    if _va.any():
        _Xva = X[np.where(_va)[0]].toarray()
        _P = (pca.transform(_E[_va]) - _zm) @ ridge_W + ridge_b
        _r2 = 1 - ((_Xva - _P) ** 2).sum(0) / (((_Xva - _Xva.mean(0)) ** 2).sum(0) + 1e-12)
        ridge_val_r2 = dict(pooled=float(1 - ((_Xva - _P) ** 2).sum() / ((_Xva - _Xva.mean(0)) ** 2).sum()),
                            median_gene=float(np.median(_r2)), top500_var_genes=float(
                                np.median(_r2[np.argsort(-_Xva.var(0))[:500]])))
        print("ridge readout (probe fit by us on TRAIN cells, not part of the model) held-out VAL R2:",
              ridge_val_r2, flush=True)
        del _Xva, _P
print("expression readout:", READOUT, flush=True)

programs, pmeta = D.load_programs(with_meta=True)
act_genes = set()
for k, v in programs.items():
    if pmeta[k]["kind"] == "activation":
        act_genes |= set(v)
# program reference from measured TRAIN data: which programs truly move with the state change
prog_real = {}
for k, v in programs.items():
    gs = [x for x in v if x not in act_genes] if pmeta[k]["kind"] != "activation" else v
    prog_real[k] = (gs, geneset_z(real["train"], panel, gs, base=base_expr)[1])
co_up = [k for k, (gs, z) in prog_real.items() if pmeta[k]["kind"] != "activation" and z > 3]
flat = [k for k, (gs, z) in prog_real.items() if pmeta[k]["kind"] != "activation" and abs(z) < 1.5]
print("real program z (train):", {k: round(z, 1) for k, (gs, z) in prog_real.items()}, flush=True)
print("expected co-programs:", co_up, "\nunchanged programs:", flat, flush=True)

rows = []
alphas = R["alphas"]
for sp_ in real:
    if sp_ == "train":
        continue
    Zb, Zt = R[f"Z_{sp_}_src"] * sd, R[f"Z_{sp_}_tgt"] * sd
    rs, rt = R[f"rows_{sp_}_src"], R[f"rows_{sp_}_tgt"]
    if READOUT == "decoder":
        pb = R[f"pred_{sp_}_src"]
        model_lfc = R[f"pred_{sp_}_tgt"] - pb
    elif READOUT == "ridge":
        pb = ridge_pred(R[f"Z_{sp_}_src"])
        model_lfc = ridge_pred(R[f"Z_{sp_}_tgt"]) - pb
    prz_real = {k: geneset_z(real[sp_], panel, gs, base=base_expr)[1] for k, (gs, _) in prog_real.items()}
    for i, d in enumerate(info):
        for j, al in enumerate(alphas):
            Zs = R[f"Zs_{sp_}_src"][i, j].astype(np.float32) * sd
            r = dict(d, alpha=float(al), split=sp_)
            r.update(ref.evaluate(Zb, Zs, Zt, {a.nuisance: nuis[rs]}, A_groups=nuis[rt], R_groups=nuis[rs]))
            if READOUT == "none":  # no expression readout: embedding metrics only, composite = hmean(E, S)
                E = float(np.clip(r["ed_reduction"], 0, 1))
                S = float(np.clip((r.get(f"keepbal_{a.nuisance}", np.nan) - 1 / n_cls) / (1 - 1 / n_cls), 0, 1))
                r.update(E=E, S=S, V=np.nan, composite=0.0 if min(E, S) <= 0 else 2 / (1 / E + 1 / S),
                         composite_def="hmean(E,S)", readout=READOUT)
                rows.append(r)
                continue
            delta = (R[f"preds_{sp_}_src"][i, j] if READOUT == "decoder" else ridge_pred(R[f"Zs_{sp_}_src"][i, j])) - pb
            for pre, sig in (("fid", dict(zip(panel, real[sp_]))), ("fidm", dict(zip(panel, model_lfc))),
                             ("ind", indep)):
                if sig is None:
                    continue
                r.update({f"{pre}_{k}": v for k, v in signature_agreement(delta, panel, sig).items()})
            pz = {k: geneset_z(delta, panel, gs, base=base_expr, n_perm=300)[1] for k, (gs, _) in prog_real.items()}
            r.update({f"pz_{k}": v for k, v in pz.items()})
            ks = [k for k in pz if np.isfinite(pz[k]) and np.isfinite(prz_real[k])]
            r["prog_spearman"] = float(stats.spearmanr([pz[k] for k in ks], [prz_real[k] for k in ks])[0])
            r["co_program_recall"] = float(np.mean([pz[k] > 2 for k in co_up])) if co_up else np.nan
            r["co_program_meanz"] = float(np.mean([pz[k] for k in co_up])) if co_up else np.nan
            r["off_program_absz"] = float(np.mean([abs(pz[k]) for k in flat])) if flat else np.nan
            E = float(np.clip(r["ed_reduction"], 0, 1))
            S = float(np.clip((r.get(f"keepbal_{a.nuisance}", np.nan) - 1 / n_cls) / (1 - 1 / n_cls), 0, 1))
            V = float(np.clip(r.get("fid_spearman", 0), 0, 1))
            r.update(E=E, S=S, V=V, composite=0.0 if min(E, S, V) <= 0 else 3 / (1 / E + 1 / S + 1 / V))
            r.update(composite_def="hmean(E,S,V)", readout=READOUT)
            if READOUT == "ridge":  # V comes from our ridge probe, not the model: keep it out of the headline composite
                r.update(composite_ESV_ridge=r["composite"], composite=0.0 if min(E, S) <= 0 else 2 / (1 / E + 1 / S),
                         composite_def="hmean(E,S)", readout="ridge_probe(fit by us on TRAIN cells; not part of the model)")
            rows.append(r)
df = pd.DataFrame(rows)
out = f"{a.root}/eval/{a.run}"
os.makedirs(out, exist_ok=True)
stem = f"{out}/L{a.layer}_{a.level}{a.tag}_tier{a.tier}"
df.to_parquet(f"{stem}_all.parquet")
# alpha selection on val, report on test
if a.alpha_from:
    best = pd.read_parquet(a.alpha_from)[["name", "alpha", "val_composite"]]
else:
    val = df[df["split"] == "val"]
    best = val.loc[val.groupby("name")["composite"].idxmax(), ["name", "alpha", "composite"]].rename(
        columns=dict(composite="val_composite"))
test = df[df["split"] == "test"].merge(best, on=["name", "alpha"])
test.to_parquet(f"{stem}_selected.parquet")
json.dump(dict(prog_real_train={k: z for k, (gs, z) in prog_real.items()}, co_up=co_up, flat=flat),
          open(f"{stem}_programs.json", "w"), indent=1)
print("composite definition:", sorted(df["composite_def"].unique()), "| expression readout:",
      sorted(df["readout"].unique()), flush=True)
cols = ["name", "alpha", "cos_diffmeans", "E", "S", "V", "composite", "composite_ESV_ridge", "probe_frac_target", "axis_shift", "off_axis",
        "selectivity", "nn_group_match", "fidm_spearman", "ind_spearman", "co_program_recall", "off_program_absz"]
pd.set_option("display.width", 250)
print(test[[c for c in cols if c in test]].round(3).sort_values("composite", ascending=False).to_string(), flush=True)
print("DONE", flush=True)
