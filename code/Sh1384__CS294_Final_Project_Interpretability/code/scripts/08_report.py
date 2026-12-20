"""Final analysis: tables + figures for the report (results/report/).

Uncertainty: (i) SAE = mean +/- sd over 5 seeds; (ii) every direction is evaluated in two donor folds --
fold A: alpha chosen on the val donor, metrics on the test donor; fold B: the reverse. Tables give the
fold mean; figures show both folds where space allows.
"""
import glob
import json
import os
import re

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from scipy import stats

from scsteer import data as D
from scsteer.metrics import energy_distance, signature_agreement

ROOT, OUT = "results", "results/report"
os.makedirs(f"{OUT}/figs", exist_ok=True)
INK, MUTED, GRID = "#1f1f1f", "#6b6b6b", "#e4e4e4"
COL = dict(diffmeans="#257de0", pca="#f47230", ica="#00b894", sae="#f2a600", probe="#ee7fac", random="#8a8a8a",
           random_cov="#8a8a8a")
DIV = LinearSegmentedColormap.from_list("div", ["#257de0", "#f0f0f0", "#f47230"])
plt.rcParams.update({"font.size": 9, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "text.color": INK,
                     "xtick.color": MUTED, "ytick.color": MUTED, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "axes.axisbelow": True,
                     "legend.frameon": False, "figure.dpi": 150, "savefig.bbox": "tight", "lines.linewidth": 2,
                     "axes.titlesize": 10, "axes.titleweight": "bold", "axes.titlelocation": "left"})


def save(fig, name):
    fig.savefig(f"{OUT}/figs/{name}.png", dpi=200)
    fig.savefig(f"{OUT}/figs/{name}.pdf")
    plt.close(fig)


def label(name):
    if ":" not in name:
        return name
    d, k = name.split(":", 1)
    if d.startswith("random"):
        return "random"
    return f"{d.split('_s')[0]}:{k}"


def family(method):
    return method.split(":")[0]


def two_fold(df):
    """fold A: alpha by val -> test metrics; fold B: alpha by test -> val metrics."""
    out = []
    for sel, rep, fold in (("val", "test", "A"), ("test", "val", "B")):
        s = df[df["split"] == sel]
        if s.empty or df[df["split"] == rep].empty:
            continue
        keys = [k for k in ("layer", "name") if k in df]
        best = s.loc[s.groupby(keys)["composite"].idxmax(), keys + ["alpha"]]
        r = df[df["split"] == rep].merge(best, on=keys + ["alpha"])
        r["fold"] = fold
        out.append(r)
    return pd.concat(out) if out else pd.DataFrame()


def load_all(run, tier, level="token", tag=""):
    rows = []
    for f in sorted(glob.glob(f"{ROOT}/eval/{run}/L*_{level}{tag}_tier{tier}_all.parquet")):
        d = pd.read_parquet(f)
        d["layer"] = int(re.search(r"/L(\d+)_", f).group(1))
        rows.append(d)
    if not rows:
        return pd.DataFrame()
    d = pd.concat(rows, ignore_index=True)
    d["method"] = d["name"].map(label)
    return d


def summarise(df2, by=("layer", "method"), cols=("composite", "E", "S", "V")):
    """mean over folds per direction, then mean / sd over directions (seeds, random draws)."""
    cols = [c for c in cols if c in df2]
    per_dir = df2.groupby(list(by) + ["name"])[cols].mean().reset_index()
    g = per_dir.groupby(list(by))[cols]
    return g.mean().join(g.std().add_suffix("_sd")).join(g.size().rename("n_dir")).reset_index()


MET = ["composite", "E", "S", "V", "alpha", "probe_frac_target", "axis_shift", "off_axis", "selectivity", "nn_group_match",
       "fid_spearman", "fid_auroc_up", "fidm_spearman", "ind_spearman", "ind_auroc_up", "prog_spearman",
       "co_program_recall", "co_program_meanz", "off_program_absz", "cos_diffmeans"]
ORDER = ["diffmeans", "probe", "pca:top1", "ica:top1", "sae:top1", "pca:combo10", "ica:combo10", "sae:combo10", "random"]
NICE = {"diffmeans": "Diff-of-means", "probe": "Logistic probe", "pca:top1": "PCA top-1", "ica:top1": "ICA top-1",
        "sae:top1": "SAE top-1", "pca:combo10": "PCA top-10", "ica:combo10": "ICA top-10", "sae:combo10": "SAE top-10",
        "random": "Random dir.", "sae:top1pos": "SAE top-1 (fires in target)", "sae:clamp1": "SAE clamp 1",
        "sae:clamp10": "SAE clamp 10", "sae:clamp50": "SAE clamp 50"}
report = {}


# =============================================================================== per-dataset headline
def headline(run, title, tgt_word):
    df = load_all(run, 1)
    if df.empty:
        return None
    tf = two_fold(df)
    summ = summarise(tf, cols=MET)
    # between-donor spread: the composite in each fold separately (mean over seeds / draws within fold)
    fo = tf.groupby(["layer", "method", "fold"])["composite"].mean().unstack("fold").add_prefix("composite_fold")
    summ = summ.merge(fo.reset_index(), on=["layer", "method"], how="left")
    summ.to_csv(f"{OUT}/{run}_tier1_by_layer.csv", index=False)
    # main layer: best mean VAL composite over non-control methods (uses val only)
    # layer used for the detailed figures: highest two-fold held-out composite averaged over the non-control
    # methods (a post hoc display choice -- every layer is reported in the by-layer table / figure)
    main = int(summ[~summ["method"].eq("random")].groupby("layer")["composite"].mean().idxmax())
    report[f"{run}_main_layer"] = main
    layers = sorted(summ["layer"].unique())

    # ---- fig: composite by layer (two panels)
    fig, axs = plt.subplots(1, 2, figsize=(9, 3.2), sharey=True)
    for ax, ms, ttl in ((axs[0], ["diffmeans", "probe", "pca:top1", "ica:top1", "sae:top1", "random"], "Single directions"),
                        (axs[1], ["diffmeans", "pca:combo10", "ica:combo10", "sae:combo10"],
                         "Top-10 feature combinations (diff-of-means for reference)")):
        for mth in ms:
            s = summ[summ["method"] == mth].sort_values("layer")
            c = COL[family(mth)]
            ax.plot(s["layer"], s["composite"], color=c, marker="o", ms=5, ls="--" if mth == "random" else "-",
                    label=NICE[mth])
            if s["composite_sd"].notna().any() and mth.startswith("sae"):
                ax.fill_between(s["layer"], s["composite"] - s["composite_sd"], s["composite"] + s["composite_sd"],
                                color=c, alpha=0.18, lw=0)
        ax.set_title(ttl)
        ax.set_xlabel("steered layer (0-indexed block)")
        ax.set_xticks(layers)
        ax.legend(fontsize=7.5, ncol=2, loc="upper left", bbox_to_anchor=(0, -0.22))
    axs[0].set_ylabel("composite = hmean(E, S, V)")
    axs[0].set_ylim(0, None)
    fig.suptitle(f"{title}: steering score by layer and method\n(mean of two held-out-donor folds; band = SD over 5 SAE seeds)",
                 x=0.01, ha="left", fontsize=10, y=1.06)
    save(fig, f"{run}_composite_by_layer")

    # ---- fig: E/S/V at main layer
    s = summ[summ["layer"] == main].set_index("method").reindex(ORDER).dropna(subset=["composite"])
    fig, axs = plt.subplots(1, 4, figsize=(11, 3), sharey=True)
    for ax, (k, ttl) in zip(axs, (("composite", "Composite"), ("E", f"E: reaches {tgt_word} state"),
                                  ("S", "S: cell type preserved"), ("V", "V: matches measured logFC"))):
        y = np.arange(len(s))[::-1]
        ax.barh(y, s[k], xerr=s.get(f"{k}_sd"), color=[COL[family(mm)] for mm in s.index], height=0.62,
                error_kw=dict(ecolor=INK, lw=1, capsize=2))
        sdv_ = s.get(f"{k}_sd", pd.Series(0, index=s.index)).fillna(0)
        for yi, val, e_ in zip(y, s[k], sdv_):
            ax.text(max(val, 0) + e_ + 0.03, yi, f"{val:.2f}", va="center", fontsize=7.5)
        ax.set_yticks(y)
        ax.set_yticklabels([NICE[mm] for mm in s.index])
        ax.set_title(ttl, fontsize=9)
        ax.set_xlim(0, 1.25)
        ax.set_xticks([0, 0.5, 1])
        ax.grid(axis="y", visible=False)
    fig.suptitle(f"{title}, layer {main}: effectiveness, specificity, validity\n(mean of two held-out-donor folds; error bar = SD over SAE seeds / random draws)",
                 x=0.01, ha="left", fontsize=10, y=1.1)
    save(fig, f"{run}_ESV_main_layer")

    # ---- fig: dose response at main layer (test split)
    d = df[(df["layer"] == main) & (df["split"] == "test")]
    fig, axs = plt.subplots(1, 3, figsize=(10, 3))
    for ax, k, ttl in zip(axs, ("E_raw", "S", "V"), ("E: energy-distance reduction", "S: specificity", "V: validity")):
        d = d.assign(E_raw=d["ed_reduction"].clip(lower=-1))
        for mth in ["diffmeans", "probe", "pca:top1", "ica:top1", "sae:top1", "sae:combo10", "random"]:
            s2 = d[d["method"] == mth].groupby("alpha")[k].mean()
            ax.plot(s2.index, s2.values, color=COL[family(mth)], marker="o", ms=4,
                    ls={"sae:combo10": ":", "random": "--"}.get(mth, "-"), label=NICE[mth])
        ax.set_xscale("log", base=2)
        ax.set_xlabel("steering strength alpha (x resting->target gap)" if k == "S" else "alpha")
        ax.set_title(ttl, fontsize=9)
    axs[0].axhline(0, color=MUTED, lw=0.8)
    axs[2].legend(fontsize=7.5, loc="center left", bbox_to_anchor=(1.0, 0.5))
    fig.suptitle(f"{title}, layer {main}: dose-response on the test donor (E floored at -1 for display)", x=0.01, ha="left", fontsize=10, y=1.03)
    save(fig, f"{run}_dose_response")
    return df, tf, summ, main


res = {}
for run, title, w in (("tcell_scgpt", "scGPT, CD4 T-cell activation", "activated"),
                      ("pbmc_scgpt", "scGPT, PBMC IFN-beta", "stimulated"),
                      ("tcell_geneformer", "Geneformer, CD4 T-cell activation", "activated"),
                      ("tcell_transcriptformer", "TranscriptFormer, CD4 T-cell activation", "activated"),
                      ("tcell_uce", "UCE, CD4 T-cell activation", "activated")):
    try:
        r = headline(run, title, w)
        if r:
            res[run] = r
    except Exception as e:  # keep going: partial results are still reported
        print("headline failed", run, repr(e))

# =============================================================================== T-cell deep dives
if "tcell_scgpt" in res:
    df, tf, summ, main = res["tcell_scgpt"]
    run = "tcell_scgpt"

    # ---- tier 3: SAE-native interventions
    d3 = load_all(run, 3)
    if not d3.empty:
        s3 = summarise(two_fold(d3), cols=MET)
        s3.to_csv(f"{OUT}/{run}_tier3_by_layer.csv", index=False)
        both = pd.concat([summ[summ["method"].isin(["diffmeans", "sae:top1", "sae:combo10"])], s3])
        order = ["diffmeans", "sae:top1", "sae:top1pos", "sae:clamp1", "sae:combo10", "sae:clamp10", "sae:clamp50"]
        piv = both.pivot(index="method", columns="layer", values="composite").reindex(order)
        fig, ax = plt.subplots(figsize=(6.4, 3.2))
        im = ax.imshow(piv.values, cmap="Blues", vmin=0, vmax=0.7, aspect="auto")
        ax.set_xticks(range(piv.shape[1]), piv.columns)
        ax.set_yticks(range(len(order)), [NICE[o] for o in order])
        for i in range(piv.shape[0]):
            for j in range(piv.shape[1]):
                v = piv.values[i, j]
                if np.isfinite(v):
                    ax.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=8, color="white" if v > 0.4 else INK)
        ax.grid(False)
        ax.set_xlabel("steered layer")
        ax.set_title("SAE intervention variants vs diff-of-means: composite score\n(mean over 5 seeds and two donor folds)")
        fig.colorbar(im, ax=ax, shrink=0.8, label="composite")
        save(fig, f"{run}_sae_variants")

    # ---- tier 2: does association / interpretability predict control?
    d2 = load_all(run, 2)
    if not d2.empty:
        d2["method"] = d2["dict"].str.split("_").str[0]
        feats = []
        for f in glob.glob(f"{ROOT}/dicts/{run}/L*_token/*.features.parquet"):
            ft = pd.read_parquet(f)
            ft["layer"] = int(re.search(r"/L(\d+)_", f).group(1))
            ft["dict"] = os.path.basename(f).split(".")[0]
            feats.append(ft[["layer", "dict", "feature", "auroc_eff", "cohen_d", "mlog10p_enrich", "n_sets_sig",
                             "best_rho_within", "frac_active"]])
        feats = pd.concat(feats)
        t2 = two_fold(d2[d2["kind"].isin(["top", "random"])])
        per = t2.groupby(["layer", "name", "dict", "feature", "kind", "method"])[
            ["composite", "E", "S", "V", "axis_shift", "probe_frac_target"]].mean().reset_index()
        per = per.merge(feats, on=["layer", "dict", "feature"], how="left")
        per["abs_d"] = per["cohen_d"].abs()
        per.to_csv(f"{OUT}/{run}_tier2_features.csv", index=False)
        rows = []
        for (L, mth), g in per.groupby(["layer", "method"]):
            for x in ("auroc_eff", "abs_d", "mlog10p_enrich", "n_sets_sig"):
                for yv in ("E", "composite"):
                    if g[x].nunique() > 2:
                        rho, pv = stats.spearmanr(g[x], g[yv])
                        rows.append(dict(layer=L, method=mth, predictor=x, outcome=yv, rho=rho, p=pv, n=len(g)))
        assoc = pd.DataFrame(rows)
        assoc.to_csv(f"{OUT}/{run}_tier2_association_vs_control.csv", index=False)
        mainT = main if main in per["layer"].values else int(per["layer"].max())
        report["tier2_layer"] = mainT
        g = per[per["layer"] == mainT]
        fig, axs = plt.subplots(1, 3, figsize=(10, 3.2), sharey=True)
        for ax, mth in zip(axs, ("pca", "ica", "sae")):
            gg = g[g["method"] == mth]
            for kind, mk, fc in (("top", "o", COL[mth]), ("random", "o", "white")):
                q = gg[gg["kind"] == kind]
                ax.scatter(q["auroc_eff"], q["E"], s=34, marker=mk, facecolor=fc, edgecolor=COL[mth], lw=1.2,
                           label=f"{'top-10 by AUROC' if kind == 'top' else 'random features'}")
            a_ = assoc[(assoc.layer == mainT) & (assoc.method == mth) & (assoc.predictor == "auroc_eff") & (assoc.outcome == "E")]
            if len(a_):
                ax.set_title(f"{mth.upper()}  (Spearman rho={a_.rho.iloc[0]:.2f}, n={int(a_.n.iloc[0])})", fontsize=9)
            ax.set_xlabel("AUROC (train)" if mth != "ica" else "association: AUROC resting vs activated (train donors)")
            ax.legend(fontsize=7.5, loc="upper left")
        axs[0].set_ylabel("control: effectiveness E when steered")
        fig.suptitle(f"Does a feature's association with activation predict its steering effect? (scGPT layer {mainT}, held-out donors)",
                     x=0.01, ha="left", fontsize=10, y=1.03)
        save(fig, f"{run}_association_vs_control")
        report["tier2_assoc_main_layer"] = assoc[assoc.layer == mainT].round(3).to_dict("records")
        # among near-perfectly associated features, how variable is control?
        hi = per[per["auroc_eff"] > 0.99]
        report["tier2_high_auroc_E"] = hi.groupby("method")["E"].describe().round(3).reset_index().to_dict("records")

        # ---- program-linked features (aim 4)
        pp = two_fold(d2[d2["kind"] == "program"])
        if not pp.empty:
            rows = []
            for _, r in pp.iterrows():
                on = r.get(f"pz_{r['program']}", np.nan)
                others = [r[c] for c in pp.columns if c.startswith("pz_") and c != f"pz_{r['program']}" and np.isfinite(r[c])]
                rows.append(dict(layer=r["layer"], method=r["method"], program=r["program"], fold=r["fold"],
                                 rho_within=r["rho_within"], on_z=on, off_mean_z=np.mean(others),
                                 rank=1 + int(np.sum(np.array(others) > on)), S=r["S"], alpha=r["alpha"]))
            pr = pd.DataFrame(rows)
            pr.to_csv(f"{OUT}/{run}_program_features.csv", index=False)
            pm = pr[pr.layer == mainT].groupby(["method", "program"])[["on_z", "off_mean_z", "rank", "rho_within"]].mean().reset_index()
            report["program_feature_summary"] = pm.groupby("method").agg(
                frac_on_z_gt2=("on_z", lambda x: float((x > 2).mean())), median_rank=("rank", "median"),
                mean_on_z=("on_z", "mean"), mean_off_z=("off_mean_z", "mean")).round(2).reset_index().to_dict("records")
            piv = pm.pivot(index="program", columns="method", values="on_z")
            fig, ax = plt.subplots(figsize=(5.2, 6.2))
            lim = np.nanmax(np.abs(piv.values))
            im = ax.imshow(piv.values, cmap=DIV, vmin=-lim, vmax=lim, aspect="auto")
            ax.set_xticks(range(piv.shape[1]), [c.upper() for c in piv.columns])
            ax.set_yticks(range(piv.shape[0]), [p_.replace("_", " ").title()[:30] for p_ in piv.index], fontsize=7)
            for i in range(piv.shape[0]):
                for j in range(piv.shape[1]):
                    if np.isfinite(piv.values[i, j]):
                        ax.text(j, i, f"{piv.values[i, j]:.1f}", ha="center", va="center", fontsize=7)
            ax.grid(False)
            ax.set_title(f"Steering each program's best-linked feature:\non-target z of predicted expression (layer {mainT})")
            fig.colorbar(im, ax=ax, shrink=0.6, label="program z (vs matched random gene sets)")
            save(fig, f"{run}_program_features")

    # ---- non-circular validation: program-level response at the main layer
    sel = tf[(tf["layer"] == main)]
    pj = json.load(open(f"{ROOT}/eval/{run}/L{main}_token_tier1_programs.json"))
    progs = [k for k in pj["prog_real_train"] if np.isfinite(pj["prog_real_train"][k])]
    progs = sorted(progs, key=lambda k: -pj["prog_real_train"][k])
    M = sel.groupby("method")[[f"pz_{k}" for k in progs]].mean().reindex(ORDER).dropna(how="all")
    mat = np.vstack([[pj["prog_real_train"][k] for k in progs], M.values])
    fig, ax = plt.subplots(figsize=(11, 3.8))
    im = ax.imshow(np.clip(mat, -12, 12), cmap=DIV, vmin=-12, vmax=12, aspect="auto")
    ax.set_yticks(range(len(mat)), ["MEASURED (train donors)"] + [NICE[m_] for m_ in M.index])
    ax.set_xticks(range(len(progs)), [("* " if k in pj["co_up"] else "") + k.replace("_", " ").lower()[:26] for k in progs],
                  rotation=60, ha="right", fontsize=7)
    ax.axhline(0.5, color=INK, lw=1)
    ax.grid(False)
    ax.set_title(f"Program-level response to steering (layer {main}) vs the measured resting->activated change. "
                 "* = expected co-program not used to pick any feature")
    fig.colorbar(im, ax=ax, shrink=0.8, label="gene-set z (clipped at +/-12)")
    save(fig, f"{run}_program_heatmap")

    # ---- independent signatures (RNA from other labs; ATAC gene activity) at the selected alpha
    sigs = {}
    for nm in D.list_independent_signatures():
        try:
            s = D.load_independent_signature(nm)
            if {"gene", "logFC"} <= set(s.columns) and s["gene"].is_unique:
                sigs[nm.replace(".csv", "")] = dict(zip(s["gene"], s["logFC"]))
        except Exception:
            pass
    R = np.load(f"{ROOT}/steer/{run}/L{main}_token/steer_tier1.npz", allow_pickle=True)
    info = json.load(open(f"{ROOT}/steer/{run}/L{main}_token/directions_tier1.json"))
    panel, alphas = list(R["panel_genes"]), list(R["alphas"])
    rows = []
    for _, r in sel.iterrows():
        i = [k for k, d_ in enumerate(info) if d_["name"] == r["name"]][0]
        j = alphas.index(r["alpha"])
        sp_ = r["split"]
        delta = R[f"preds_{sp_}_src"][i, j] - R[f"pred_{sp_}_src"]
        for nm, sg in sigs.items():
            a_ = signature_agreement(delta, panel, sg)
            rows.append(dict(method=r["method"], name=r["name"], fold=r["fold"], signature=nm, **a_))
    ind = pd.DataFrame(rows)
    ind.to_csv(f"{OUT}/{run}_independent_signatures.csv", index=False)
    piv = ind.groupby(["method", "signature"])["spearman"].mean().unstack().reindex(ORDER)
    piv.round(3).to_csv(f"{OUT}/{run}_independent_signatures_pivot.csv")
    report["independent_signature_spearman"] = piv.round(3).reset_index().to_dict("records")
    keep = [c for c in piv.columns if any(s_ in c for s_ in ("szabo2019_blood_CD4", "katko2026_15h_vs_0h", "katko_atac_geneactivity_15h"))]
    if keep:
        fig, axs = plt.subplots(1, len(keep), figsize=(3.6 * len(keep), 3), sharey=True)
        axs = np.atleast_1d(axs)
        for ax, c in zip(axs, keep):
            s = piv[c].dropna()
            y = np.arange(len(s))[::-1]
            ax.barh(y, s.values, color=[COL[family(mm)] for mm in s.index], height=0.62)
            for yi, val in zip(y, s.values):
                ax.text(max(val, 0) + 0.01, yi, f"{val:.2f}", va="center", fontsize=7.5)
            ax.set_yticks(y)
            ax.set_yticklabels([NICE[mm] for mm in s.index])
            ax.set_title(c.replace("_", " ")[:38], fontsize=8.5)
            ax.set_xlabel("Spearman(steering delta, experimental logFC)")
            ax.axvline(0, color=MUTED, lw=0.8)
            ax.grid(axis="y", visible=False)
        fig.suptitle(f"Agreement of steering-induced expression change with independent experiments (layer {main})",
                     x=0.01, ha="left", fontsize=10, y=1.04)
        save(fig, f"{run}_independent_signatures")

    # ---- SAE seed stability of the selected feature
    rows = []
    for L in sorted(df["layer"].unique()):
        dd = f"{ROOT}/dicts/{run}/L{L}_token"
        import torch
        from scsteer.dictionaries import Dictionary
        sel_j = json.load(open(f"{dd}/selection.json"))
        tops = []
        for s_ in range(5):
            d_ = torch.load(f"{dd}/sae_s{s_}.pt", weights_only=False)
            t = sel_j[f"sae_s{s_}"]["top"][0]
            tops.append(t["sign"] * d_["directions"][t["feature"]])
        C = np.array(tops) @ np.array(tops).T
        rows.append(dict(layer=L, mean_pairwise_cos_top1=float(C[np.triu_indices(5, 1)].mean()),
                         min_cos=float(C[np.triu_indices(5, 1)].min())))
    pd.DataFrame(rows).to_csv(f"{OUT}/{run}_sae_seed_stability.csv", index=False)
    report["sae_seed_stability"] = rows

# =============================================================================== transfer (independent dataset)
rows = []
for f in sorted(glob.glob(f"{ROOT}/eval/tcell_indep_scgpt/L*_selected.parquet")):
    d = pd.read_parquet(f)
    mt = re.search(r"/L(\d+)_token_(\w+?)_tier(\d)_selected", f)
    d["layer"], d["subset"], d["tier"] = int(mt.group(1)), mt.group(2), int(mt.group(3))
    d["method"] = d["name"].map(label)
    rows.append(d)
if rows:
    tr_ = pd.concat(rows)
    cols = [c for c in ["E", "V", "S", "probe_frac_target", "axis_shift", "nn_group_match", "nn_group_match_base", "ind_spearman",
                        "fid_spearman", "co_program_recall", "alpha"] if c in tr_]
    ts = tr_.groupby(["layer", "subset", "method"])[cols].mean().reset_index()
    # oracle-dose variant: best alpha on the Szabo cells themselves (NOT zero-shot; shows whether the
    # direction transfers when the Cano-calibrated strength does not)
    orc = []
    for f in sorted(glob.glob(f"{ROOT}/eval/tcell_indep_scgpt/L*_all.parquet")):
        d = pd.read_parquet(f).reset_index(drop=True)
        mt = re.search(r"/L(\d+)_token_(\w+?)_tier(\d)_all", f)
        b = d.loc[d.groupby("name")["ed_reduction"].idxmax()]
        b = b.assign(layer=int(mt.group(1)), subset=mt.group(2), method=b["name"].map(label))
        orc.append(b)
    orc = pd.concat(orc).groupby(["layer", "subset", "method"])[["ed_reduction", "alpha", "fid_spearman", "probe_frac_target"]].mean()
    orc.columns = ["E_oracle", "alpha_oracle", "V_oracle", "probe_frac_oracle"]
    ts = ts.merge(orc.reset_index(), on=["layer", "subset", "method"], how="left")
    ts.to_csv(f"{OUT}/transfer_szabo.csv", index=False)
    L = report.get("tcell_scgpt_main_layer", 7)
    L = L if L in ts["layer"].values else int(ts["layer"].max())
    order = [o for o in ORDER + ["sae:top1pos", "sae:clamp10"] if o in ts["method"].values]
    fig, axs = plt.subplots(1, 2, figsize=(8.5, 3.2), sharey=True)
    for ax, k, ttl in zip(axs, ("E_oracle", "V"), ("E at the best strength on Szabo (oracle dose)",
                                                    "V at the Cano-calibrated strength (zero-shot)")):
        y = np.arange(len(order))[::-1]
        for off, sub, hatch in ((0.2, "blood", None), (-0.2, "tissue", "////")):
            s = ts[(ts.layer == L) & (ts.subset == sub)].set_index("method").reindex(order)
            ax.barh(y + off, s[k], height=0.36, color=[COL[family(mm)] for mm in order], hatch=hatch, edgecolor="white",
                    label=None)
        ax.set_yticks(y)
        ax.set_yticklabels([NICE[mm] for mm in order])
        ax.set_title(ttl, fontsize=9)
        ax.grid(axis="y", visible=False)
    from matplotlib.patches import Patch
    axs[0].legend(handles=[Patch(facecolor=MUTED, label="blood T cells"), Patch(facecolor=MUTED, hatch="////", edgecolor="white", label="tissue T cells")],
                  fontsize=7.5, loc="lower right")
    fig.suptitle(f"Transfer of Cano-Gamez directions to Szabo 2019 T cells (16 h stimulation; layer {L})",
                 x=0.01, ha="left", fontsize=10, y=1.03)
    save(fig, "transfer_szabo")

# =============================================================================== PBMC: per-cell-type steering
if "pbmc_scgpt" in res:
    df, tf, summ, main = res["pbmc_scgpt"]
    run = "pbmc_scgpt"
    import pickle
    meta = pd.read_parquet(f"{ROOT}/acts/{run}/meta.parquet")
    sd_dir = f"{ROOT}/steer/{run}/L{main}_token"
    R = np.load(f"{sd_dir}/steer_tier1.npz", allow_pickle=True)
    info = json.load(open(f"{sd_dir}/directions_tier1.json"))
    pca = pickle.load(open(f"{sd_dir}/pca.pkl", "rb"))
    sdv = np.sqrt(pca.explained_variance_).astype(np.float32)
    alphas = list(R["alphas"])
    ct = meta["cell_type"].values
    sel = tf[(tf.layer == main) & (tf.fold == "A")]
    rows = []
    for _, r in sel.iterrows():
        i = [k for k, d_ in enumerate(info) if d_["name"] == r["name"]][0]
        j = alphas.index(r["alpha"])
        cs, ctg = ct[R["rows_test_src"]], ct[R["rows_test_tgt"]]
        for c in np.unique(cs):
            ms_, mt_ = cs == c, ctg == c
            if ms_.sum() < 30 or mt_.sum() < 30:
                continue
            Zb, Zt = R["Z_test_src"][ms_] * sdv, R["Z_test_tgt"][mt_] * sdv
            Zs = R["Zs_test_src"][i, j][ms_].astype(np.float32) * sdv
            rows.append(dict(method=r["method"], name=r["name"], cell_type=c, n=int(ms_.sum()),
                             E=1 - energy_distance(Zs, Zt) / energy_distance(Zb, Zt)))
    pc = pd.DataFrame(rows)
    pc.to_csv(f"{OUT}/{run}_per_celltype.csv", index=False)
    piv = pc.groupby(["method", "cell_type"])["E"].mean().unstack().reindex(ORDER).dropna(how="all")
    fig, ax = plt.subplots(figsize=(7.5, 3.4))
    im = ax.imshow(np.clip(piv.values, -1, 1), cmap=DIV, vmin=-1, vmax=1, aspect="auto")
    ax.set_xticks(range(piv.shape[1]), piv.columns, rotation=30, ha="right", fontsize=8)
    ax.set_yticks(range(piv.shape[0]), [NICE[m_] for m_ in piv.index])
    for i in range(piv.shape[0]):
        for j in range(piv.shape[1]):
            ax.text(j, i, f"{piv.values[i, j]:.2f}", ha="center", va="center", fontsize=7.5)
    ax.grid(False)
    ax.set_title(f"One global IFN direction, seven cell types: per-cell-type energy-distance reduction\n(scGPT layer {main}, test donors; 1 = matches real stimulated cells of that type)")
    fig.colorbar(im, ax=ax, shrink=0.8, label="E (clipped at +/-1)")
    save(fig, f"{run}_per_celltype")
    report["pbmc_per_celltype"] = piv.round(2).reset_index().to_dict("records")

json.dump(report, open(f"{OUT}/report_numbers.json", "w"), indent=1, default=float)
print(json.dumps(report, indent=1, default=float)[:6000])
print("DONE")
