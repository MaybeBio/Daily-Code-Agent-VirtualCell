"""ChIP-seq reference, step A3 (CPU): do ChIP-seq targets of activation TFs rise when scGPT is steered to "activated"?

Non-circular: the ChIP-seq sets were not used to select features, directions or alpha.
For each layer and tier-1 direction: alpha by the two-fold rule of scripts/08_report.py:two_fold (fold A: alpha = argmax
composite on val -> read out on test; fold B: the reverse). Steering-induced change of decoder-predicted expression
= preds_<split>_src[i, j] - pred_<split>_src over panel_genes. For each ChIP-seq target set (all genes of the
activation/TCR programs removed, as 05 does for non-activation programs): scsteer.metrics.geneset_z against
expression-matched random gene sets (10 bins of mean TRAIN expression, 1,000 draws).
Reference rows: `measured` = measured log-normalised expression, activated minus resting cells of the same held-out
split; `decoder_real` = decoder prediction for real activated minus real resting cells (no steering).
Writes results/chipseq/steer_z_long.csv, steer_z_L<layer>.csv (method x TF, mean over folds and seeds/draws),
steer_vs_measured.csv, and results/report/figs/chipseq_steering_targets.{png,pdf}.
Other models: --run <run> [--tag _native] [--tier 3] --layers a,b --fig_layer b writes everything (figure included) to
results/chipseq/<run>/ (tier != 1: file suffix _tier<tier>). The read-out `pred` differs by model: scGPT MVC-decoder
expression, Geneformer MLM logits at <cls>, TranscriptFormer count-head log expression shares (--tag _native), UCE
binary-decoder detection logits; gene-set z is computed on the change of whatever the model reads out.
"""
import argparse
import json
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.sparse as sp
from matplotlib.colors import LinearSegmentedColormap
from scipy import stats

from scsteer import data as D
from scsteer.common import load_dataset
from scsteer.metrics import geneset_z

p = argparse.ArgumentParser()
p.add_argument("--run", default="tcell_scgpt")
p.add_argument("--dataset", default="tcell")
p.add_argument("--layers", default="5,7,9")
p.add_argument("--fig_layer", type=int, default=9)
p.add_argument("--root", default="results")
p.add_argument("--plot_only", action="store_true")
p.add_argument("--variant", default="", help="ChIP set variant (D.load_chipseq_targets(variant=...)), e.g. tcell")
p.add_argument("--keep_activation_genes", action="store_true", help="sensitivity: do not remove activation/TCR-program genes")
p.add_argument("--tag", default="", help="steering tag: results/steer/<run>/L<layer>_token<tag>, results/eval/<run>/L<layer>_token<tag>_tier*")
p.add_argument("--tier", type=int, default=1, help="steering tier (1 = additive directions; 3 = SAE-native: top1pos / clamp1 / clamp10 / clamp50)")
p.add_argument("--out_tag", default=None, help="output dir = results/chipseq/<out_tag>/; default: results/chipseq/ for --run tcell_scgpt "
               "(original paths), <run> for any other run. Tier != 1 adds the file suffix _tier<tier>.")
a = p.parse_args()
otag = a.out_tag if a.out_tag is not None else ("" if a.run == "tcell_scgpt" else a.run)
TS = "" if a.tier == 1 else f"_tier{a.tier}"
out = f"{a.root}/chipseq" + (f"/{otag}" if otag else "") + (f"/steer_{a.variant or 'main'}{'_keepact' if a.keep_activation_genes else ''}" if (a.variant or a.keep_activation_genes) else "")
SENS = bool(a.variant or a.keep_activation_genes)
os.makedirs(out, exist_ok=True)
os.makedirs(f"{a.root}/report/figs", exist_ok=True)

# style: copied from the top of scripts/08_report.py
INK, MUTED, GRID = "#1f1f1f", "#6b6b6b", "#e4e4e4"
DIV = LinearSegmentedColormap.from_list("div", ["#257de0", "#f0f0f0", "#f47230"])
plt.rcParams.update({"font.size": 9, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "text.color": INK,
                     "xtick.color": MUTED, "ytick.color": MUTED, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "axes.axisbelow": True,
                     "legend.frameon": False, "figure.dpi": 150, "savefig.bbox": "tight", "lines.linewidth": 2,
                     "axes.titlesize": 10, "axes.titleweight": "bold", "axes.titlelocation": "left"})
ORDER = ["measured", "decoder_real", "diffmeans", "probe", "pca:top1", "ica:top1", "sae:top1", "pca:combo10", "ica:combo10",
         "sae:combo10", "random"]
if a.tier == 3:
    ORDER = ["measured", "decoder_real", "sae:top1pos", "sae:clamp1", "sae:clamp10", "sae:clamp50"]
NICE = {"measured": "MEASURED (act. - rest.)", "decoder_real": "Decoder, real cells", "diffmeans": "Diff-of-means",
        "probe": "Logistic probe", "pca:top1": "PCA top-1", "ica:top1": "ICA top-1", "sae:top1": "SAE top-1",
        "pca:combo10": "PCA top-10", "ica:combo10": "ICA top-10", "sae:combo10": "SAE top-10", "random": "Random dir.",
        "sae:top1pos": "SAE top-1 (fires in act.)", "sae:clamp1": "SAE clamp top-1", "sae:clamp10": "SAE clamp top-10",
        "sae:clamp50": "SAE clamp top-50"}


def label(name):  # as 08_report.label
    if ":" not in name:
        return name
    d, k = name.split(":", 1)
    if d.startswith("random"):
        return "random"
    return f"{d.split('_s')[0]}:{k}"


sets, cmeta = D.load_chipseq_targets(with_meta=True, variant=a.variant)
tfs = list(sets)
grp = {k: cmeta["tfs"][k]["group"] for k in tfs}

if not a.plot_only:
    programs, pmeta = D.load_programs(with_meta=True)
    act_genes = set()
    for k, v in programs.items():
        if pmeta[k]["kind"] == "activation":
            act_genes |= set(v)
    csets = {k: [g for g in v if a.keep_activation_genes or g not in act_genes] for k, v in sets.items()}
    ad = load_dataset(a.dataset)
    rows = []
    for layer in [int(x) for x in a.layers.split(",")]:
        sdir = f"{a.root}/steer/{a.run}/L{layer}_token{a.tag}"
        R = np.load(f"{sdir}/steer_tier{a.tier}.npz", allow_pickle=True)
        info = json.load(open(f"{sdir}/directions_tier{a.tier}.json"))
        ev = pd.read_parquet(f"{a.root}/eval/{a.run}/L{layer}_token{a.tag}_tier{a.tier}_all.parquet")
        meta = pd.read_parquet(f"{a.root}/acts/{a.run}/meta.parquet")
        panel = list(R["panel_genes"])
        alphas = list(R["alphas"])
        X = ad[:, panel].X[meta["adata_idx"].values].tocsr().astype(np.float32)
        lib = np.asarray(ad.X[meta["adata_idx"].values].sum(1)).ravel()
        X = sp.diags(1e4 / np.maximum(lib, 1)) @ X
        X.data = np.log1p(X.data)
        tr = (meta["split"] == "train").values
        base = np.asarray(X[tr].mean(0)).ravel()
        pset = set(panel)
        if layer == int(a.layers.split(",")[0]):
            print("ChIP set genes on the panel after removing activation-program genes:",
                  {k: sum(g in pset for g in v) for k, v in csets.items()}, flush=True)
        for sel, rep, fold in (("val", "test", "A"), ("test", "val", "B")):
            real = np.asarray(X[R[f"rows_{rep}_tgt"]].mean(0)).ravel() - np.asarray(X[R[f"rows_{rep}_src"]].mean(0)).ravel()
            dec = R[f"pred_{rep}_tgt"] - R[f"pred_{rep}_src"]
            for nm, dl in (("measured", real), ("decoder_real", dec)):
                for tf in tfs:
                    md, z, n = geneset_z(dl, panel, csets[tf], base=base)
                    rows.append(dict(layer=layer, fold=fold, name=nm, method=nm, tf=tf, group=grp[tf], z=z, mean_delta=md, n_genes=n, alpha=np.nan))
            s = ev[ev["split"] == sel]
            best = s.loc[s.groupby("name")["composite"].idxmax()].set_index("name")["alpha"]
            for i, d in enumerate(info):
                al = float(best[d["name"]])
                j = int(np.argmin(np.abs(np.array(alphas, float) - al)))
                delta = R[f"preds_{rep}_src"][i, j] - R[f"pred_{rep}_src"]
                for tf in tfs:
                    md, z, n = geneset_z(delta, panel, csets[tf], base=base)
                    rows.append(dict(layer=layer, fold=fold, name=d["name"], method=label(d["name"]), tf=tf, group=grp[tf], z=z,
                                     mean_delta=md, n_genes=n, alpha=al))
        print("layer", layer, "done", flush=True)
    pd.DataFrame(rows).to_csv(f"{out}/steer_z_long{TS}.csv", index=False)

long = pd.read_csv(f"{out}/steer_z_long{TS}.csv")
# mean over folds per direction, then over directions (SAE seeds / random draws) per method
per_dir = long.groupby(["layer", "method", "name", "tf"])["z"].mean().reset_index()
tab = per_dir.groupby(["layer", "method", "tf"])["z"].mean().reset_index()
agree = []
for layer, g in tab.groupby("layer"):
    W = g.pivot(index="method", columns="tf", values="z").reindex(ORDER)[tfs]
    W.round(2).to_csv(f"{out}/steer_z{TS}_L{layer}.csv")
    meas = W.loc["measured"]
    for mth in ORDER[1:]:
        r, pv = stats.spearmanr(W.loc[mth], meas)
        pr = stats.pearsonr(W.loc[mth], meas)[0]
        act = [t for t in tfs if grp[t] == "activation"]
        ctl = [t for t in tfs if grp[t] == "control"]
        rst = [t for t in tfs if grp[t] == "resting"]
        agree.append(dict(layer=layer, method=mth, spearman_vs_measured=r, spearman_p=pv, pearson_vs_measured=pr, n_tf=len(tfs),
                          mean_z_activation=W.loc[mth, act].mean(), n_activation_z_gt2=int((W.loc[mth, act] > 2).sum()), n_activation=len(act),
                          mean_z_resting=W.loc[mth, rst].mean(), mean_z_control=W.loc[mth, ctl].mean(),
                          mean_abs_z_control=W.loc[mth, ctl].abs().mean(), n_control_absz_gt2=int((W.loc[mth, ctl].abs() > 2).sum()),
                          measured_mean_z_activation=meas[act].mean(), measured_mean_z_control=meas[ctl].mean()))
    pd.set_option("display.width", 300)
    print(f"\n=== layer {layer}: gene-set z of ChIP-seq targets (rows: method)")
    print(W.round(1).to_string())
ag = pd.DataFrame(agree)
ag.to_csv(f"{out}/steer_vs_measured{TS}.csv", index=False)
print(ag.round(2).to_string(index=False))

if SENS:  # sensitivity variants: tables only
    print("DONE (no figure for sensitivity variants)")
    raise SystemExit(0)
# ---- figure: method x TF heat map at the figure layer, measured row on top
W = pd.read_csv(f"{out}/steer_z{TS}_L{a.fig_layer}.csv", index_col=0).reindex(ORDER)[tfs]
vmax = 5.0
fig, ax = plt.subplots(figsize=(10.5, 4.4))
ax.grid(False)
im = ax.imshow(W.values, cmap=DIV, vmin=-vmax, vmax=vmax, aspect="auto")
for i in range(W.shape[0]):
    for j in range(W.shape[1]):
        v = W.values[i, j]
        ax.text(j, i, f"{v:.1f}", ha="center", va="center", fontsize=6.5, color="white" if abs(v) > 0.7 * vmax else INK)
ax.set_xticks(range(len(tfs)))
ax.set_xticklabels(tfs, rotation=45, ha="right")
ax.set_yticks(range(len(ORDER)))
ax.set_yticklabels([NICE[m] for m in ORDER])
for s in ("left", "bottom"):
    ax.spines[s].set_visible(False)
ax.tick_params(length=0)
ax.axhline(1.5, color=INK, lw=1.2)
bounds = np.cumsum([sum(grp[t] == g for t in tfs) for g in ("activation", "resting", "control")])
for b in bounds[:-1]:
    ax.axvline(b - 0.5, color=INK, lw=1.2)
for g, lo, hi in zip(("activation TFs", "resting TFs", "control TFs"), np.r_[0, bounds[:-1]], bounds):
    ax.text((lo + hi - 1) / 2, -0.75, g, ha="center", va="bottom", fontsize=8.5, color=MUTED)
cb = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.015)
cb.set_label(f"gene-set z (colour clipped at ±{vmax:.0f})")
cb.outline.set_visible(False)
MODEL = {"tcell_scgpt": "scGPT", "tcell_geneformer": "Geneformer", "tcell_transcriptformer": "TranscriptFormer", "tcell_uce": "UCE"}.get(a.run, a.run)
READOUT = {"tcell_geneformer": " Read-out: MLM logits at <cls>.", "tcell_transcriptformer": " Read-out: count-head log expression shares.",
           "tcell_uce": " Read-out: binary-decoder detection logits."}.get(a.run, "")
ax.set_title(f"ChIP-seq target sets: expression change under steering vs measured activation ({MODEL} layer {a.fig_layer}"
             + (f", tier {a.tier}" if a.tier != 1 else "") + ")", pad=22)
fig.text(0.01, -0.04, "ChIP-Atlas targets (top 300 genes by blood-cell binding score at TSS ± 1 kb; HNF4A: non-blood), activation/TCR-program genes removed. "
         "z vs expression-matched random gene sets;\nmean of two donor folds (SAE: 5 seeds, random: 6 draws). Rows above the line are references, not steering." + READOUT,
         fontsize=7, color=MUTED, ha="left", va="top")
if otag or TS:  # other runs / tiers: figure next to the tables, never over the scGPT report figure
    fstem = f"{out}/chipseq_steering_targets{TS}_L{a.fig_layer}"
else:
    fstem = f"{a.root}/report/figs/chipseq_steering_targets"
fig.savefig(f"{fstem}.png", dpi=200)
fig.savefig(f"{fstem}.pdf")
print("DONE")
