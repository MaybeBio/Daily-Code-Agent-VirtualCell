"""Atlas arm, stage 2 (GPU): fit unsupervised dictionaries on atlas token activations of one layer.

PCA-128, ICA-128, TopK SAE 2048 x 5 seeds (k=32) and one wide SAE (8192 latents, k=32, seed 0, saved as
sae_w8192.pt). No diff-of-means / probe: the atlas has no state label. Same functions and hyper-parameters as
02_fit_dicts.py. fit_summary.json reports the fraction of variance unexplained (FVU) on
  (a) held-out atlas tokens (cells with split == 'val' in results/acts/<run>/meta.parquet)
  (b) Cano-Gamez T-cell tokens (results/acts/<ood_run>/tok_L<l>.npy; all sampled tokens of train+val cells),
      i.e. out-of-distribution reconstruction,
and, for context, the FVU of the in-distribution dictionaries (results/dicts/<ood_run>) on the same two token sets.
For SAEs the FVU is || x - x_hat ||^2 / || x - mean(x) ||^2 with the SAE's own centring/scale, as in fit_sae.
"""
import argparse
import fcntl
import glob
import json
import os
import re
import time

import numpy as np
import pandas as pd
import torch

from scsteer.dictionaries import Dictionary, fit_ica, fit_pca, fit_sae, linear_fvu

p = argparse.ArgumentParser()
p.add_argument("--run", default="atlas_scgpt")
p.add_argument("--ood_run", default="tcell_scgpt")
p.add_argument("--layer", type=int, required=True)
p.add_argument("--k_lin", type=int, default=128)
p.add_argument("--sae_latents", type=int, default=2048)
p.add_argument("--sae_wide", type=int, default=8192)
p.add_argument("--sae_k", type=int, default=32)
p.add_argument("--sae_epochs", type=int, default=8)
p.add_argument("--sae_seeds", type=int, default=5)
p.add_argument("--sae_wide_seeds", type=int, default=1, help="1 -> sae_w<width>.pt; >1 -> sae_w<width>_s<seed>.pt")
p.add_argument("--sae_xl", type=int, default=0, help="extra-wide SAE latents (0 = skip), saved as sae_x<width>.pt")
p.add_argument("--sae_xl_k", type=int, default=64)
p.add_argument("--max_val", type=int, default=0, help="cap on held-out atlas tokens used for FVU (0 = all)")
p.add_argument("--ica_max_n", type=int, default=400000)
p.add_argument("--ica_max_iter", type=int, default=1000, help="FastICA iteration cap (default 1000 = previous behaviour)")
p.add_argument("--only", default=None, help="regex (fullmatch) on dictionary names, e.g. 'sae_s\\d+' / 'sae_w.*' / 'sae_x.*': fit "
               "only those, so the dictionaries of one layer can run as parallel jobs; fit_summary.json is then "
               "updated key by key under a file lock (default: fit everything, previous behaviour)")
p.add_argument("--root", default="results")
a = p.parse_args()

src = f"{a.root}/acts/{a.run}"
out = f"{a.root}/dicts/{a.run}/L{a.layer}_token"
os.makedirs(out, exist_ok=True)
meta = pd.read_parquet(f"{src}/meta.parquet")
cell = np.load(f"{src}/tok_cell.npy")
X = np.load(f"{src}/tok_L{a.layer}.npy", mmap_mode="r")
tr = (meta["split"] == "train").values[cell]
Xtr = np.asarray(X[tr], dtype=np.float32)
va_i = np.where(~tr)[0]
if a.max_val and len(va_i) > a.max_val:
    va_i = np.sort(np.random.default_rng(1).choice(va_i, a.max_val, replace=False))
Xva = np.asarray(X[va_i], dtype=np.float32)
Xood = np.asarray(np.load(f"{a.root}/acts/{a.ood_run}/tok_L{a.layer}.npy", mmap_mode="r"), dtype=np.float32)
rng = np.random.default_rng(0)
if len(Xood) > 500000:
    Xood = Xood[np.sort(rng.choice(len(Xood), 500000, replace=False))]
print(f"layer {a.layer}: atlas train {Xtr.shape} atlas val {Xva.shape} T-cell tokens {Xood.shape}", flush=True)


def fvu(d: Dictionary, XX: np.ndarray) -> dict:
    if d.sae is None:
        return dict(fvu=linear_fvu(d, XX))
    z = d.encode(XX)
    xh = z @ d.sae.W_dec.detach().t().cpu().numpy() + d.sae.b_pre.detach().cpu().numpy()
    xc = (XX - d.mean) / d.scale
    return dict(fvu=float(((xc - xh) ** 2).sum() / ((xc - xc.mean(0)) ** 2).sum()),
                alive_frac=float((z > 0).any(0).mean()), l0=float((z > 0).sum(1).mean()))


summary = {}


def want(name):
    return a.only is None or re.fullmatch(a.only, name) is not None


def write_summary(upd):
    """default: overwrite with this process's summary; --only: merge `upd` into the file on disk under a lock."""
    if a.only is None:
        json.dump(summary, open(f"{out}/fit_summary.json", "w"), indent=1)
        return
    with open(f"{out}/fit_summary.lock", "w") as lk:
        fcntl.flock(lk, fcntl.LOCK_EX)
        cur = json.load(open(f"{out}/fit_summary.json")) if os.path.exists(f"{out}/fit_summary.json") else {}
        cur.update(upd)
        json.dump(cur, open(f"{out}/fit_summary.json.part", "w"), indent=1)
        os.replace(f"{out}/fit_summary.json.part", f"{out}/fit_summary.json")


def save(d, name):
    d.name = name
    d.meta["atlas_val"] = fvu(d, Xva)
    d.meta["tcell_ood"] = fvu(d, Xood)
    torch.save(d.state(), f"{out}/{name}.pt")
    summary[name] = dict(n_features=int(d.n_features), fvu_atlas_val=d.meta["atlas_val"]["fvu"],
                         fvu_tcell=d.meta["tcell_ood"]["fvu"],
                         **{k: v for k, v in d.meta.items() if np.isscalar(v)},
                         **{f"tcell_{k}": v for k, v in d.meta["tcell_ood"].items() if k != "fvu"})
    print(f"{name}: FVU atlas-val {summary[name]['fvu_atlas_val']:.4f}  T-cell {summary[name]['fvu_tcell']:.4f}", flush=True)
    write_summary({name: summary[name]})


t = time.time()
if want("pca"):
    save(fit_pca(Xtr, a.k_lin), "pca")
    print(f"pca {time.time() - t:.0f}s", flush=True)
t = time.time()
sub = rng.choice(len(Xtr), min(a.ica_max_n, len(Xtr)), replace=False)
if want("ica"):
    save(fit_ica(Xtr[sub], a.k_lin, max_iter=a.ica_max_iter), "ica")
    print(f"ica {time.time() - t:.0f}s", flush=True)
for s in range(a.sae_seeds):
    if not want(f"sae_s{s}"):
        continue
    t = time.time()
    save(fit_sae(Xtr, n_latents=a.sae_latents, k=a.sae_k, epochs=a.sae_epochs, batch=4096, seed=s, X_val=Xva), f"sae_s{s}")
    print(f"sae seed {s} {time.time() - t:.0f}s", flush=True)
for s in range(a.sae_wide_seeds if a.sae_wide else 0):
    if not want(f"sae_w{a.sae_wide}" if a.sae_wide_seeds == 1 else f"sae_w{a.sae_wide}_s{s}"):
        continue
    t = time.time()
    save(fit_sae(Xtr, n_latents=a.sae_wide, k=a.sae_k, epochs=a.sae_epochs, batch=4096, seed=s, X_val=Xva),
         f"sae_w{a.sae_wide}" if a.sae_wide_seeds == 1 else f"sae_w{a.sae_wide}_s{s}")
    print(f"wide sae seed {s} {time.time() - t:.0f}s", flush=True)
if a.sae_xl and want(f"sae_x{a.sae_xl}"):
    t = time.time()
    save(fit_sae(Xtr, n_latents=a.sae_xl, k=a.sae_xl_k, epochs=a.sae_epochs, batch=4096, seed=0, X_val=Xva),
         f"sae_x{a.sae_xl}")
    print(f"xl sae {time.time() - t:.0f}s", flush=True)

# context: in-distribution (T-cell-trained) dictionaries on the same two token sets
ctx = {}
for f in sorted(glob.glob(f"{a.root}/dicts/{a.ood_run}/L{a.layer}_token/*.pt")):
    name = os.path.basename(f)[:-3]
    if not name.startswith(("pca", "ica", "sae")):
        continue
    d = Dictionary.from_state(torch.load(f, weights_only=False))
    ctx[name] = dict(fvu_atlas_val=fvu(d, Xva)["fvu"], fvu_tcell=fvu(d, Xood)["fvu"])
    print(f"[in-dist] {name}: FVU atlas-val {ctx[name]['fvu_atlas_val']:.4f}  T-cell {ctx[name]['fvu_tcell']:.4f}", flush=True)
summary["_indist_dictionaries"] = ctx
summary["_n"] = dict(atlas_train_tokens=int(len(Xtr)), atlas_val_tokens=int(len(Xva)), tcell_tokens=int(len(Xood)))
write_summary({"_indist_dictionaries": ctx, "_n": summary["_n"]})
print("DONE", flush=True)
