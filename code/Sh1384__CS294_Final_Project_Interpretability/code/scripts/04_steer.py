"""Stage 4 (GPU): activation steering.

h_l <- h_l + alpha * g * u   at every non-pad token of block `layer`,
u = unit direction of a feature, g = ||mean_target - mean_source|| at that layer (train cells),
so alpha is in units of the natural resting->activated gap and all methods are norm-matched.

Source cells = held-out (val / test) cells in the source state. For each (direction, alpha) we store
  Z      whitened PCA-50 coordinates of the final cell embedding (PCA fit on TRAIN unsteered cells)
  pred   mean over cells of the MVC-decoder predicted expression for a gene panel (val and test separately)
  prog   per-cell mean predicted expression over each program's genes
plus the same for unsteered source cells and real target cells.

Direction tiers:
  1 (headline): diffmeans, probe, top-1 feature of pca / ica / sae_s*, top-m combination, random controls
  2 (feature-level): top-n and random-n individual features of pca / ica / sae_s0 (does association predict control?)
"""
import argparse
import json
import os
import pickle
import time

import numpy as np
import pandas as pd
import torch
from sklearn.decomposition import PCA

from scsteer import data as D
from scsteer.common import iter_batches, load_dataset
from scsteer.dictionaries import Dictionary
from scsteer.models import add_vector, load_model

p = argparse.ArgumentParser()
p.add_argument("--run", required=True)
p.add_argument("--dataset", required=True)
p.add_argument("--model", default="scgpt")
p.add_argument("--layer", type=int, required=True)
p.add_argument("--level", default="token")
p.add_argument("--tier", type=int, default=1)
p.add_argument("--alphas", type=float, nargs="+", default=[0.5, 1, 2, 3, 4, 6, 8, 12, 16])
p.add_argument("--n_val", type=int, default=1500)
p.add_argument("--n_test", type=int, default=2500)
p.add_argument("--n_tgt", type=int, default=2000)
p.add_argument("--combo_m", type=int, default=10)
p.add_argument("--positions", default="all")
p.add_argument("--only", default=None, help="regex on direction names: steer only the matching directions (default: all)")
p.add_argument("--dict_run", default=None, help="take dictionaries from another run (transfer)")
p.add_argument("--subset", default=None, help="restrict source/target cells: pandas query on meta")
p.add_argument("--clamp_acts_run", default=None,
               help="tier 3: run whose labelled TRAIN target-state tokens define the SAE clamp targets "
                    "(default: --dict_run or --run; set to --run when --dict_run has no activations of its own, "
                    "e.g. atlas-trained dictionaries)")
p.add_argument("--tag", default="")
p.add_argument("--ref_run", default=None, help="fit final-embedding PCA / gene panel on TRAIN cells of this run (transfer)")
p.add_argument("--bs", type=int, default=128)
p.add_argument("--max_len", type=int, default=1200)
p.add_argument("--root", default="results")
a = p.parse_args()

src = f"{a.root}/acts/{a.run}"
ddir = f"{a.root}/dicts/{a.dict_run or a.run}/L{a.layer}_{a.level}"
out = f"{a.root}/steer/{a.run}/L{a.layer}_{a.level}{a.tag}"
os.makedirs(out, exist_ok=True)
meta = pd.read_parquet(f"{src}/meta.parquet")
sel = json.load(open(f"{ddir}/selection.json"))


def load(name):
    return Dictionary.from_state(torch.load(f"{ddir}/{name}.pt", weights_only=False))


# ------------------------------------------------------------------ directions
dirs, info = [], []
custom = {}  # direction index -> factory(alpha) -> steer fn (non-additive interventions)


def add(name, u, **kw):
    dirs.append(u / np.linalg.norm(u))
    info.append(dict(name=name, **kw))


dm = load("diffmeans")
g = dm.meta["norm"]
unsup = sorted(k for k in sel if k.startswith(("pca", "ica", "sae")))
if a.tier == 1:
    add("diffmeans", dm.directions[0], method="diffmeans")
    add("probe", load("probe").directions[0], method="probe")
    for name in unsup:
        d = load(name)
        method = name.split("_")[0]
        t = sel[name]["top"][0]
        add(f"{name}:top1", t["sign"] * d.directions[t["feature"]], method=method, dict=name, feature=t["feature"],
            kind="top1", auroc_train=t["auroc_train"])
        tops = sel[name]["top"][: a.combo_m]
        u = sum(abs(t["delta"]) * t["sign"] * d.directions[t["feature"]] for t in tops)
        add(f"{name}:combo{a.combo_m}", u, method=method, dict=name, kind="combo")
    for name in ("random", "random_cov"):
        d = load(name)
        for j in range(3):
            add(f"{name}:{j}", d.directions[j], method=name, kind="control")
elif a.tier == 2:
    for name in [n for n in unsup if not n.startswith("sae") or n == "sae_s0"]:
        d = load(name)
        for kind in ("top", "random"):
            for t in sel[name][kind]:
                add(f"{name}:f{t['feature']}", t["sign"] * d.directions[t["feature"]], method=name.split("_")[0],
                    dict=name, feature=t["feature"], kind=kind, auroc_train=t["auroc_train"])
        for pn, t in sel[name]["programs"].items():
            add(f"{name}:prog:{pn}", t["sign"] * d.directions[t["feature"]], method=name.split("_")[0], dict=name,
                feature=t["feature"], kind="program", program=pn, rho_within=t["rho_within"])
elif a.tier == 4:
    # tier 4: state-dependent ("projection clamp") versions of the linear directions, the fair counterpart of
    # SAE clamping:  h += alpha * (p1 - <h, u>) * u  per token, p1 = mean projection of TRAIN target-state
    # tokens (alpha = 1 sets every token's projection to the activated mean). Additive diff-of-means is
    # included as the in-run reference; random-direction projection clamps are the control.
    _ar = a.clamp_acts_run or a.dict_run or a.run
    _T = np.load(f"{a.root}/acts/{_ar}/tok_L{a.layer}.npy", mmap_mode="r")
    _m = pd.read_parquet(f"{a.root}/acts/{_ar}/meta.parquet")
    _tc = np.load(f"{a.root}/acts/{_ar}/tok_cell.npy")
    _ok = np.where(((_m["split"] == "train") & (_m["y"] == 1)).values[_tc])[0]
    _ok = np.sort(np.random.default_rng(0).choice(_ok, min(300000, len(_ok)), replace=False))
    _X1 = np.asarray(_T[_ok], dtype=np.float32)

    def _pclamp(Um):  # Um: [m, D] orthonormal rows
        Ut = torch.as_tensor(np.ascontiguousarray(Um), device="cuda", dtype=torch.float32)
        p1 = torch.as_tensor(_X1 @ Um.T, device="cuda").mean(0)

        def factory(alpha, Ut=Ut, p1=p1):
            def fn(h, pad):
                delta = ((p1 - h.float() @ Ut.t()) * alpha) @ Ut
                return h + (delta * (~pad).unsqueeze(-1)).to(h.dtype)
            return fn
        return factory

    add("diffmeans", dm.directions[0], method="diffmeans")
    add("diffmeans:pclamp", dm.directions[0], method="diffmeans", kind="pclamp")
    custom[len(dirs) - 1] = _pclamp(dm.directions[:1])
    d = load("pca")
    tops = sel["pca"]["top"][: a.combo_m]
    Um = np.stack([t["sign"] * d.directions[t["feature"]] for t in tops])
    add(f"pca:pclamp{a.combo_m}", Um.sum(0), method="pca", dict="pca", kind="pclamp")
    custom[len(dirs) - 1] = _pclamp(Um)
    d = load("random")
    for j in range(3):
        add(f"random:pclamp{j}", d.directions[j], method="random", kind="control")
        custom[len(dirs) - 1] = _pclamp(d.directions[j:j + 1])
else:
    # tier 3: SAE-native interventions.  top1pos = best feature that FIRES in the target state (additive);
    # clampM = set the top-M label-associated features to their mean TRAIN target-state activation
    # (h += alpha * sum_j (mu1_j - z_j(h)) * dec_j, alpha=1 = full clamp), per token, SAE error term kept.
    Ttok = np.load(f"{a.root}/acts/{a.clamp_acts_run or a.dict_run or a.run}/tok_L{a.layer}.npy", mmap_mode="r")
    dmeta = pd.read_parquet(f"{a.root}/acts/{a.clamp_acts_run or a.dict_run or a.run}/meta.parquet")
    tcell = np.load(f"{a.root}/acts/{a.clamp_acts_run or a.dict_run or a.run}/tok_cell.npy")
    ok = np.where(((dmeta["split"] == "train") & (dmeta["y"] == 1)).values[tcell])[0]
    ok = np.sort(np.random.default_rng(0).choice(ok, min(300000, len(ok)), replace=False))
    Xt1 = np.asarray(Ttok[ok], dtype=np.float32)
    for name in [n for n in unsup if n.startswith("sae")]:
        d = load(name)
        ft = pd.read_parquet(f"{ddir}/{name}.features.parquet")
        ft = ft[ft["alive"]].sort_values("auroc_eff", ascending=False)
        t = ft[ft["sign"] == 1].iloc[0]
        add(f"{name}:top1pos", d.directions[int(t.feature)], method="sae", dict=name, feature=int(t.feature),
            kind="top1pos", auroc_train=float(t.auroc_train))
        mu1 = d.encode(Xt1).mean(0)
        sae = d.sae.to("cuda")
        mean_t, scale = torch.as_tensor(d.mean, device="cuda"), d.scale
        for M in (1, 10, 50):
            J = torch.as_tensor(ft["feature"].values[:M].astype(np.int64), device="cuda")
            mu = torch.as_tensor(mu1[ft["feature"].values[:M]], device="cuda")

            def factory(alpha, sae=sae, J=J, mu=mu, mean_t=mean_t, scale=scale):
                def fn(h, pad):
                    z = sae.encode((h.float() - mean_t) / scale)[..., J]
                    delta = ((mu - z) * alpha) @ sae.W_dec[:, J].t() * scale
                    return h + (delta * (~pad).unsqueeze(-1)).to(h.dtype)
                return fn

            u = ((mu.cpu().numpy() - d.encode(np.asarray(Ttok[:20000], dtype=np.float32))[:, ft["feature"].values[:M]].mean(0))[:, None]
                 * d.directions[ft["feature"].values[:M]]).sum(0)
            add(f"{name}:clamp{M}", u, method="sae", dict=name, kind=f"clamp{M}")
            custom[len(dirs) - 1] = factory
if a.only:  # optional restriction of the direction set (default None = unchanged)
    import re
    _keep = [i for i, d_ in enumerate(info) if re.search(a.only, d_["name"])]
    custom = {_keep.index(i): f for i, f in custom.items() if i in _keep}
    dirs, info = [dirs[i] for i in _keep], [info[i] for i in _keep]
U = np.stack(dirs).astype(np.float32)
cos_dm = U @ dm.directions[0]
for i, c in zip(info, cos_dm):
    i["cos_diffmeans"] = float(c)
print(f"{len(dirs)} directions, gap norm g={g:.3f}", flush=True)
print(pd.DataFrame(info)[["name", "cos_diffmeans"]].to_string(), flush=True)

# ------------------------------------------------------------------ cells
ad = load_dataset(a.dataset)
genes = list(ad.var_names)
m = load_model(a.model, device="cuda")
rng = np.random.default_rng(0)
mm = meta if a.subset is None else meta.query(a.subset, engine="python")


def pick(split, y, n):
    idx = mm.index[(mm["split"] == split) & (mm["y"] == y)].values
    return np.sort(rng.choice(idx, min(n, len(idx)), replace=False))


rows = dict(val_src=pick("val", 0, a.n_val), test_src=pick("test", 0, a.n_test),
            val_tgt=pick("val", 1, a.n_tgt), test_tgt=pick("test", 1, a.n_tgt))
print({k: len(v) for k, v in rows.items()}, flush=True)

# gene panel: detected in >=1% of train cells and in the model vocabulary
trn = meta.index[meta["split"] == "train"].values
if len(trn) == 0:
    trn = meta.index.values
det = np.asarray((ad.X[meta.loc[trn, "adata_idx"].values] > 0).mean(0)).ravel()
gid = m.gene_ids(genes)
panel = np.where((det >= 0.01) & (gid >= 0))[0]
panel_genes = [genes[i] for i in panel]
panel_ids = torch.as_tensor(gid[panel], device="cuda")
gi = {gname: i for i, gname in enumerate(panel_genes)}
programs = D.load_programs()
prog_idx = {k: torch.as_tensor([gi[x] for x in v if x in gi], device="cuda") for k, v in programs.items()}
prog_idx = {k: v for k, v in prog_idx.items() if len(v) >= 5}
pn = list(prog_idx)
print(f"gene panel {len(panel)}; programs {len(pn)}", flush=True)
HAS_DEC = getattr(m, "has_cell_decoder", False)
if not HAS_DEC:  # e.g. Geneformer: no cell-embedding decoder -> store embeddings only (05 uses a ridge readout)
    pn = []
    print("model has no cell-embedding decoder: skipping predicted-expression / program readout", flush=True)

# final-embedding PCA (whitened) on unsteered TRAIN cells
if a.ref_run:
    rmeta = pd.read_parquet(f"{a.root}/acts/{a.ref_run}/meta.parquet")
    E_tr = np.load(f"{a.root}/acts/{a.ref_run}/final_emb.npy")[(rmeta["split"] == "train").values]
else:
    E_tr = np.load(f"{src}/final_emb.npy")[trn]
pca = PCA(n_components=50, whiten=True, random_state=0).fit(E_tr)
pickle.dump(pca, open(f"{out}/pca.pkl", "wb"))
Pm = torch.as_tensor(pca.mean_, device="cuda")
Pc = torch.as_tensor(pca.components_ / np.sqrt(pca.explained_variance_)[:, None], device="cuda").float()


def readout(emb):
    emb = emb.float()
    z = (emb - Pm) @ Pc.t()
    if not HAS_DEC:
        return z.cpu().numpy(), np.zeros(len(panel)), np.zeros((len(emb), 0), np.float32)
    pred = m.predict_from_cell_emb(emb, panel_ids).float()
    prog = torch.stack([pred[:, prog_idx[k]].mean(1) for k in pn], 1)
    return z.cpu().numpy(), pred.sum(0).double().cpu().numpy(), prog.cpu().numpy()


def run(rws, steer_dirs):
    """returns base (Z, predmean, prog) and steered arrays for the given meta rows."""
    X = ad.X[meta.loc[rws, "adata_idx"].values].tocsr()
    n, nd, na = len(rws), len(steer_dirs), len(a.alphas)
    Zb, Pb, Gb = np.zeros((n, 50), np.float32), np.zeros(len(panel)), np.zeros((n, len(pn)), np.float32)
    Zs = np.zeros((nd, na, n, 50), np.float16)
    Ps = np.zeros((nd, na, len(panel)))
    Gs = np.zeros((nd, na, n, len(pn)), np.float16)
    t0 = time.time()
    for s, e in iter_batches(n, a.bs):
        batch = m.tokenize(X[s:e], genes, max_len=a.max_len, seed=0, cell_offset=int(rws[s]))
        o = m.forward(batch, return_expr=False, amp=True)
        Zb[s:e], pb, Gb[s:e] = readout(o["cell_emb"])
        Pb += pb
        for i, u in enumerate(steer_dirs):
            for j, al in enumerate(a.alphas):
                fn = custom[i](al) if i in custom else add_vector(u, al * g, positions=a.positions)
                o = m.forward(batch, steer={a.layer: fn},
                              return_expr=False, amp=True)
                Zs[i, j, s:e], ps, Gs[i, j, s:e] = readout(o["cell_emb"])
                Ps[i, j] += ps
        if (s // a.bs) % 5 == 0:
            print(f"  {e}/{n} cells {time.time() - t0:.0f}s", flush=True)
    return Zb, Pb / n, Gb, Zs, Ps / n, Gs


res = dict(alphas=np.array(a.alphas), panel_genes=np.array(panel_genes), programs=np.array(pn), U=U, g=g)
for k, rws in rows.items():
    res[f"rows_{k}"] = rws
    if len(rws) == 0:
        continue
    print(k, flush=True)
    Zb, Pb, Gb, Zs, Ps, Gs = run(rws, U if k.endswith("src") else [])
    res[f"Z_{k}"], res[f"pred_{k}"], res[f"prog_{k}"] = Zb, Pb, Gb
    if k.endswith("src"):
        res[f"Zs_{k}"], res[f"preds_{k}"], res[f"progs_{k}"] = Zs, Ps, Gs
if not HAS_DEC:  # drop the (all-zero) decoder outputs so nothing downstream mistakes them for predictions
    res = {k: v for k, v in res.items() if not k.startswith(("pred_", "preds_", "prog_", "progs_"))}
    res["has_cell_decoder"] = np.array(False)
np.savez(f"{out}/steer_tier{a.tier}.npz", **res)
json.dump(info, open(f"{out}/directions_tier{a.tier}.json", "w"), indent=1)
print("DONE", out, flush=True)
