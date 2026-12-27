"""Follow-up Part A (plan in README, 24 Dec): a second section, 10x Visium adult mouse brain sagittal posterior.
Same pipeline as embed.py + predict.py: hires H&E patches of 2 spot diameters, frozen DINOv2 ViT-S/14 [CLS, mean patch],
PCA 128, RidgeCV.
  within: 6x6 spatially blocked 5-fold CV on the new section's own top-50 highly variable genes
  across: train on every coronal spot (cache/dinov2_emb.npy), predict the sagittal section, for the 13 Dec genes
          measured in both sections. No colour normalisation between sections.
Needs cache/dinov2_emb.npy from embed.py. Writes results/v2/section2_*.{json,csv}."""
import json
from pathlib import Path
import numpy as np, pandas as pd, anndata as ad, scanpy as sc, torch
from PIL import Image
from sklearn.linear_model import RidgeCV
from sklearn.model_selection import GroupKFold
from sklearn.decomposition import PCA
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from transformers import AutoImageProcessor, AutoModel

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "v2"; OUT.mkdir(parents=True, exist_ok=True)


def ridge():
    return make_pipeline(StandardScaler(), PCA(128, random_state=0), RidgeCV(alphas=np.logspace(-1, 4, 12)))


def dense(m):
    return m.toarray() if hasattr(m, "toarray") else np.asarray(m)


def summary(r):
    r = np.asarray(r, float)
    return dict(genes=int(np.isfinite(r).sum()), median_r=round(float(np.nanmedian(r)), 3), n_r_gt_0_3=int((r > 0.3).sum()),
                n_r_gt_0_5=int((r > 0.5).sum()))


# --- the sagittal section, normalised like a counts layer in predict.py
s = sc.read_visium(ROOT / "_raw" / "sagittal_posterior")
s.var_names_make_unique()
sc.pp.normalize_total(s); sc.pp.log1p(s)
lib = list(s.uns["spatial"])[0]
sf = s.uns["spatial"][lib]["scalefactors"]
scale = float(sf["tissue_hires_scalef"]); diam = float(sf["spot_diameter_fullres"]) * scale
xy = np.asarray(s.obsm["spatial"], float)
img = np.asarray(s.uns["spatial"][lib]["images"]["hires"])
if img.dtype != np.uint8:
    img = (np.clip(img, 0, 1) * 255).astype(np.uint8)
print("sagittal", s.shape, "image", img.shape, "spot diameter px", round(diam, 1), flush=True)

emb_path = ROOT / "cache" / "dinov2_emb_sagittal.npy"
if emb_path.exists():
    Xs = np.load(emb_path)
else:
    half = int(diam)
    dev = "mps" if torch.backends.mps.is_available() else "cpu"
    proc = AutoImageProcessor.from_pretrained("facebook/dinov2-small")
    model = AutoModel.from_pretrained("facebook/dinov2-small").to(dev).eval()
    feats = []
    for i in range(0, len(xy), 32):
        ims = []
        for x, y in (xy[i:i + 32] * scale).astype(int):
            ims.append(Image.fromarray(np.asarray(img[max(y - half, 0): y + half, max(x - half, 0): x + half, :3])).resize((224, 224)))
        inp = proc(images=ims, return_tensors="pt", do_resize=False, do_center_crop=False).to(dev)
        with torch.no_grad():
            h = model(**inp).last_hidden_state
        feats.append(torch.cat([h[:, 0], h[:, 1:].mean(1)], 1).cpu().numpy())
    Xs = np.concatenate(feats); np.save(emb_path, Xs)
    del model
print("embeddings", Xs.shape, flush=True)

# --- within the new section: blocked CV on its own top-50 HVGs
b = s.copy()
sc.pp.highly_variable_genes(b, n_top_genes=50, flavor="seurat")
genes_w = b.var_names[b.var.highly_variable].tolist()
Y = dense(b[:, genes_w].X)
gx = np.digitize(xy[:, 0], np.quantile(xy[:, 0], np.linspace(0, 1, 7)[1:-1]))
gy = np.digitize(xy[:, 1], np.quantile(xy[:, 1], np.linspace(0, 1, 7)[1:-1]))
P = np.zeros_like(Y)
for tr, te in GroupKFold(5).split(Xs, Y, groups=gx * 6 + gy):
    P[te] = ridge().fit(Xs[tr], Y[tr]).predict(Xs[te])
r_w = [np.corrcoef(P[:, j], Y[:, j])[0, 1] for j in range(Y.shape[1])]

# --- across sections: coronal -> sagittal, the 13 Dec genes measured in both
a = ad.read_h5ad(ROOT / "_raw" / "visium_hne_adata.h5ad")
if "counts" in a.layers:
    a.X = a.layers["counts"].copy(); sc.pp.normalize_total(a); sc.pp.log1p(a)
Xc = np.load(ROOT / "cache" / "dinov2_emb.npy")
g13 = json.load(open(ROOT / "results" / "predict_summary.json"))["genes"]
both = [g for g in g13 if g in s.var_names and g in a.var_names]
Yc, Ys = dense(a[:, both].X), dense(s[:, both].X)
keep = [j for j in range(len(both)) if Ys[:, j].std() > 0]  # a gene with no expression in the new section has no r
Ps = ridge().fit(Xc, Yc).predict(Xs)
r_x = {both[j]: float(np.corrcoef(Ps[:, j], Ys[:, j])[0, 1]) for j in keep}

pd.DataFrame(dict(gene=genes_w, r_blocked=np.round(r_w, 4))).sort_values("r_blocked", ascending=False).to_csv(
    OUT / "section2_within_per_gene_r.csv", index=False)
pd.DataFrame(dict(gene=list(r_x), r_cross=np.round(list(r_x.values()), 4))).sort_values("r_cross", ascending=False).to_csv(
    OUT / "section2_cross_per_gene_r.csv", index=False)
res = dict(section="V1_Mouse_Brain_Sagittal_Posterior", spots=int(s.n_obs), hires_scalef=scale, spot_diameter_px=round(diam, 1),
           within_blocked=summary(r_w), cross_from_coronal=summary(list(r_x.values())),
           cross_genes_dropped=dict(not_in_both=[g for g in g13 if g not in both], no_expression=[both[j] for j in range(len(both)) if j not in keep]),
           failure_lines=dict(within_median_below_0_10=bool(np.nanmedian(r_w) < 0.10), cross_median_at_or_below_0_05=bool(np.nanmedian(list(r_x.values())) <= 0.05)))
json.dump(res, open(OUT / "section2_summary.json", "w"), indent=1)
print(json.dumps(res, indent=1))
