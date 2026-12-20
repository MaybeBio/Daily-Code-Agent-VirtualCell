"""Step 27. Does the published transcription factor biology explain which RGC types die?

Why this step
  Three papers define the transcription factor programmes of injured RGCs. This script takes their
  gene sets as given, scores every one of the 43 RGC types for each programme, and asks whether the
  score tracks survival across the types. That is the question the published work does not answer,
  because those studies treat the RGC population as a whole or compare cell states rather than
  types.

The programmes, taken from the papers and not re-derived here
  core_death_TF        Atf3, Atf4, Cebpg, Ddit3. The four factors that a genome-wide in vivo CRISPR
                       screen of 1,893 transcription factors and ATAC-seq both converged on as
                       drivers of RGC death (Tian et al., Neuron 2022).
  atf3_chop_arm        Atf3, Ddit3. The arm of that programme acting through cytokines and innate
                       immunity (Tian et al., Neuron 2022).
  atf4_cebpg_arm       Atf4, Cebpg. The arm acting through intrinsic stress, DNA damage and
                       metabolism (Tian et al., Neuron 2022).
  degeneration_SCM1    Ddit3, Cebpg, Atf4, Atf3, Trp53, Bax. The degeneration module of injured
                       RGCs (Jacobi et al., Neuron 2022).
  survival_SCM2        Pax6, Meis2, Pou4f1, Pou4f2, Pou4f3. The survival module, made of neuronal
                       differentiation factors (Jacobi et al., Neuron 2022).
  regeneration_SCM3    Sox11, Stat3, Jun, Klf6, Klf7, Atf3. Regeneration associated factors
                       (Jacobi et al., Neuron 2022).
  sox11_axis           Sox11 alone. Overexpression kills alpha RGCs while promoting regeneration of
                       non-alpha RGCs, so its effect is type dependent (Norsworthy et al., Neuron
                       2017). In this dataset the alpha type is 43_AlphaONS, which is the most
                       resilient type, and that is worth stating explicitly.

What is computed
  For every type, two scores per programme. The induction score is the mean log2 change of the
  programme genes early after crush against that type's own control. The baseline score is their
  mean level before injury. Each is then correlated with log2 survival across the types.

  A programme score is also tested against random gene sets of the same size, because a set of four
  genes can correlate with survival by chance and the number alone proves nothing.

Where the published hits land in our own rankings
  The script also reports the position of each published factor in the rankings this project
  produced, namely the induction association of step 23 and the NV-Rep combined score of step 24.
  Agreement is then a statement about ranks, not an impression.

Outputs (results/27_published_comparison/)
    programme_scores.csv        every type, every programme, induction and baseline score
    programme_vs_survival.csv   rho, P and the random set comparison for each programme
    published_hits_ranking.csv  where each published factor sits in our rankings
    c1_programmes               the correlations, as a figure
    c2_core_death_scatter       the core death programme against survival, one point per type
    c3_published_hits           the position of the published factors in our rankings

Usage
    conda activate nvrep
    cd NV-Rep/04_tf_analysis
    python 27_published_comparison.py
"""
import _paths as _P  # shared folders, see _paths.py
import argparse
import re
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import font_manager
from scipy.stats import spearmanr

ap = argparse.ArgumentParser()
ap.add_argument("--root", default=str(_P.ROOT))
ap.add_argument("--random-sets", type=int, default=2000,
                help="random gene sets of the same size, for the comparison")
ap.add_argument("--min-cells", type=int, default=8)
A = ap.parse_args()

ROOT = Path(A.root)
PROC = ROOT / "data" / "processed"
S23 = ROOT / "results" / "23_association_scan"
S24 = ROOT / "results" / "24_tf_ranking_nvrep"
OUT = ROOT / "results" / "27_published_comparison"
OUT.mkdir(parents=True, exist_ok=True)
EARLY = ["12h", "1d", "2d"]
EPS = 0.05
RED, BLUE, GREY, INK = "#C62828", "#1F5FA8", "#9E9E9E", "#222222"

PROGRAMMES = {
    "core_death_TF": (["Atf3", "Atf4", "Cebpg", "Ddit3"], "Tian 2022, four core pro-death TFs"),
    "atf3_chop_arm": (["Atf3", "Ddit3"], "Tian 2022, cytokine and innate immunity arm"),
    "atf4_cebpg_arm": (["Atf4", "Cebpg"], "Tian 2022, intrinsic stress arm"),
    "degeneration_SCM1": (["Ddit3", "Cebpg", "Atf4", "Atf3", "Trp53", "Bax"],
                          "Jacobi 2022, degeneration module"),
    "survival_SCM2": (["Pax6", "Meis2", "Pou4f1", "Pou4f2", "Pou4f3"],
                      "Jacobi 2022, survival module"),
    "regeneration_SCM3": (["Sox11", "Stat3", "Jun", "Klf6", "Klf7", "Atf3"],
                          "Jacobi 2022, regeneration associated"),
    "sox11_axis": (["Sox11"], "Norsworthy 2017, kills alpha RGCs, spares others"),
    # The integrated stress response. Pathway enrichment put cap dependent translation initiation
    # at the vulnerable end of the induction ranking, and these are the genes that axis runs
    # through. Atf4 is its effector, which is why this overlaps the Tian 2022 programme on purpose.
    "integrated_stress_response": (["Eif2ak2", "Eif2ak3", "Eif2ak4", "Eif2s1", "Atf4", "Ddit3",
                                    "Trib3", "Chac1", "Ppp1r15a", "Asns", "Sesn2", "Xbp1"],
                                   "integrated stress response, eIF2a to ATF4"),
    "translation_initiation": (["Eif4e", "Eif4g1", "Eif4a1", "Eif4a2", "Eif3a", "Eif3b", "Eif3e",
                                "Eif3f", "Eif2s2", "Eif2s3x", "Eef1a1", "Eef2"],
                               "cap dependent translation initiation and elongation"),
}
PUBLISHED = {"Atf3": "Tian 2022 core", "Atf4": "Tian 2022 core", "Cebpg": "Tian 2022 core",
             "Ddit3": "Tian 2022 core", "Jun": "classic injury TF", "Sox11": "Norsworthy 2017",
             "Stat3": "Jacobi 2022 regeneration", "Pax6": "Jacobi 2022 survival",
             "Meis2": "Jacobi 2022 survival", "Pou4f1": "Jacobi 2022 survival",
             "Pou4f2": "Jacobi 2022 survival", "Klf6": "Jacobi 2022 regeneration",
             "Klf7": "Jacobi 2022 regeneration", "Trp53": "apoptotic"}


def require_arial():
    have = {f.name for f in font_manager.fontManager.ttflist}
    if "Arial" not in have:
        for fn in ("arial.ttf", "arialbd.ttf", "ariali.ttf", "arialbi.ttf"):
            p = _P.FONT_DIR / fn
            if p.exists():
                font_manager.fontManager.addfont(str(p))
        have = {f.name for f in font_manager.fontManager.ttflist}
    if "Arial" not in have:
        raise RuntimeError("Arial font not found. Figures must use Arial; install Arial and re-run.")


require_arial()
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial"], "font.weight": "bold",
                     "axes.labelweight": "bold", "axes.titleweight": "bold", "pdf.fonttype": 42,
                     "ps.fonttype": 42})


def save(fig, stem):
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"{stem}.{ext}", dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    fonts = set(re.findall(rb"/BaseFont\s*/(?:[A-Z]{6}\+)?([A-Za-z0-9\-,]+)",
                           (OUT / f"{stem}.pdf").read_bytes()))
    bad = [f.decode() for f in fonts if not f.startswith(b"Arial")]
    if bad:
        raise RuntimeError(f"{stem}.pdf contains non-Arial fonts: {bad}")
    print(f"    saved {stem}")


# ---------------------------------------------------------------- 1. data
print("[1] reading the pseudobulk written by step 17")
mean_df = pd.read_csv(PROC / "pseudobulk_mean.csv.gz", index_col=0, header=[0, 1])
mean_df.columns = pd.MultiIndex.from_tuples([(str(a), str(b)) for a, b in mean_df.columns])
ncell = pd.read_csv(PROC / "pseudobulk_n_cells.csv", index_col=[0, 1]).iloc[:, 0]
lab = pd.read_csv(PROC / "cell_labels_all_timepoints.csv")
lab = lab[lab["type"].notna() & (lab["type"] != "Unassigned")]
cnt = pd.crosstab(lab["type"], lab["timepoint"])
share = cnt / cnt.sum(0)
surv = (share["2w"] / share["control"])[cnt["control"] >= 20]
y = np.log2(surv.clip(lower=0.02))
have_early = [t for t in EARLY if t in set(mean_df.columns.get_level_values(1))]
types = [t for t in y.index if (t, "control") in mean_df.columns]
use = [t for t in types
       if ncell.get((t, "control"), 0) >= A.min_cells
       and sum(ncell.get((t, p), 0) for p in have_early) >= A.min_cells]
yv = y.reindex(use).to_numpy()
print(f"    {len(use)} types used, early timepoints {', '.join(have_early)}")

ctrl = mean_df.loc[:, [(t, "control") for t in use]]
ctrl.columns = use
early = sum(mean_df.loc[:, [(t, p) for t in use]].set_axis(use, axis=1) for p in have_early) \
    / len(have_early)
ind = np.log2((early + EPS) / (ctrl + EPS))

# ---------------------------------------------------------------- 2. programme scores
print("[2] scoring the published programmes in every type")
rows, score_rows = [], []
rng = np.random.default_rng(0)
pool = [g for g in mean_df.index if ctrl.loc[g].max() > 0.05]
for name, (genes, source) in PROGRAMMES.items():
    present = [g for g in genes if g in ind.index]
    missing = [g for g in genes if g not in ind.index]
    if not present:
        print(f"    {name}: none of its genes is in the data, skipped")
        continue
    s_ind = ind.loc[present].mean(0)
    s_base = ctrl.loc[present].mean(0)
    ri = spearmanr(s_ind.to_numpy(), yv)
    rb = spearmanr(s_base.to_numpy(), yv)
    # Random sets of the same size, so a correlation can be read against what any set of this many
    # genes reaches.
    null_i, null_b = [], []
    for _ in range(A.random_sets):
        gg = rng.choice(pool, size=len(present), replace=False)
        null_i.append(spearmanr(ind.loc[gg].mean(0).to_numpy(), yv).statistic)
        null_b.append(spearmanr(ctrl.loc[gg].mean(0).to_numpy(), yv).statistic)
    null_i, null_b = np.array(null_i), np.array(null_b)
    pi = (1 + int((np.abs(null_i) >= abs(ri.statistic)).sum())) / (1 + len(null_i))
    pb = (1 + int((np.abs(null_b) >= abs(rb.statistic)).sum())) / (1 + len(null_b))
    rows.append({"programme": name, "source": source, "n_genes": len(present),
                 "genes_used": " ".join(present), "genes_missing": " ".join(missing),
                 "rho_induction": ri.statistic, "p_induction": ri.pvalue,
                 "p_vs_random_induction": pi,
                 "rho_baseline": rb.statistic, "p_baseline": rb.pvalue,
                 "p_vs_random_baseline": pb})
    for t in use:
        score_rows.append({"type": t, "programme": name, "induction_score": s_ind[t],
                           "baseline_score": s_base[t], "log2_survival": float(y[t])})
    print(f"    {name:20s} induction rho {ri.statistic:+.2f} (P {ri.pvalue:.3f}, "
          f"vs random {pi:.3f}),  baseline rho {rb.statistic:+.2f} (P {rb.pvalue:.3f}, "
          f"vs random {pb:.3f})")
res = pd.DataFrame(rows)
res.round(4).to_csv(OUT / "programme_vs_survival.csv", index=False)
pd.DataFrame(score_rows).round(4).to_csv(OUT / "programme_scores.csv", index=False)

# ---------------------------------------------------------------- 3. where the published hits land
print("[3] where the published factors sit in our own rankings")
hits = pd.DataFrame({"TF": list(PUBLISHED), "published_as": list(PUBLISHED.values())})
f23 = S23 / "association_all_TFs.csv"
if f23.exists():
    a = pd.read_csv(f23)
    a = a.dropna(subset=["rho_induction"])
    a["rank_induction"] = a["rho_induction"].rank()                      # 1 = most negative
    a["pct_induction"] = 100 * a["rank_induction"] / len(a)
    hits = hits.merge(a[["TF", "rho_induction", "p_induction", "fdr_induction", "pct_induction",
                         "rho_baseline", "fdr_baseline"]], on="TF", how="left")
    hits["n_tested_step23"] = len(a)
else:
    print("    step 23 output not found, that column is left empty")
f24 = S24 / "tf_ranking_combined.csv"
if f24.exists():
    b = pd.read_csv(f24).rename(columns={"gene": "TF"})
    b["pct_nvrep"] = 100 * b["combined_tf_score"].rank(ascending=False) / len(b)
    cols = [c for c in ("TF", "combined_tf_score", "combined_tf_rank_desc", "pct_nvrep")
            if c in b.columns]
    hits = hits.merge(b[cols], on="TF", how="left")
    hits["n_tested_step24"] = len(b)
else:
    print("    step 24 output not found, that column is left empty")
hits = hits.sort_values("pct_induction" if "pct_induction" in hits.columns else "TF")
hits.round(4).to_csv(OUT / "published_hits_ranking.csv", index=False)
print(hits.round(3).to_string(index=False))

# ---------------------------------------------------------------- 4. figures
d = res.sort_values("rho_induction")
fig, ax = plt.subplots(figsize=(6.4, 0.42 * len(d) + 1.6))
yy = np.arange(len(d))
ax.barh(yy - 0.19, d.rho_induction, height=0.36, color=RED, edgecolor=INK, lw=0.5,
        label="injury induction")
ax.barh(yy + 0.19, d.rho_baseline, height=0.36, color=BLUE, edgecolor=INK, lw=0.5,
        label="uninjured baseline")
for i, r in enumerate(d.itertuples()):
    for off, v, p in ((-0.19, r.rho_induction, r.p_vs_random_induction),
                      (0.19, r.rho_baseline, r.p_vs_random_baseline)):
        if p < 0.05:
            ax.text(v + (0.02 if v >= 0 else -0.02), i + off, "*", fontsize=11,
                    va="center", ha="left" if v >= 0 else "right", color=INK)
ax.set_yticks(yy, [f"{r.programme}\n({r.n_genes} genes)" for r in d.itertuples()], fontsize=8)
ax.axvline(0, color=INK, lw=0.8)
ax.set_xlabel("Spearman rho against 2-week survival across RGC types", fontsize=9)
ax.set_title("Do the published programmes explain which types die?", fontsize=11, pad=26)
ax.margins(x=0.12)
ax.legend(frameon=False, fontsize=8.5, ncol=2, loc="upper center", bbox_to_anchor=(0.5, 1.12))
ax.tick_params(axis="x", labelsize=8)
for s in ("top", "right", "left"):
    ax.spines[s].set_visible(False)
fig.text(0.02, -0.02, "* beyond what random gene sets of the same size reach (P < 0.05)",
         fontsize=7.5, color=GREY)
save(fig, "c1_programmes")

key = "core_death_TF" if "core_death_TF" in set(res.programme) else res.programme.iloc[0]
sc = pd.DataFrame(score_rows)
sc = sc[sc.programme == key].set_index("type").reindex(use)
fig, ax = plt.subplots(figsize=(4.2, 3.9))
ax.scatter(sc.induction_score, yv, s=28, color=GREY, edgecolor=INK, lw=0.5, zorder=3)
for t, lbl in (("28_FmidiOFF", "C28"), ("36_Novel", "C36"), ("33_M1", "C33"),
               ("43_AlphaONS", "C43")):
    if t in sc.index:
        c = RED if lbl in ("C28", "C36") else BLUE
        ax.scatter([sc.loc[t, "induction_score"]], [float(y[t])], s=48, color=c, edgecolor=INK,
                   lw=0.6, zorder=4)
        ax.annotate(lbl, (sc.loc[t, "induction_score"], float(y[t])), fontsize=7.5, color=c,
                    textcoords="offset points", xytext=(5, 3))
rr = res[res.programme == key].iloc[0]
ax.set_xlabel(f"induction of the {key} programme (log2)", fontsize=8.5)
ax.set_ylabel("survival (log2, 2 wk / control)", fontsize=8.5)
ax.set_title(f"rho {rr.rho_induction:+.2f}, P {rr.p_induction:.3f}", fontsize=10)
ax.tick_params(labelsize=8)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
save(fig, "c2_core_death_scatter")

if "pct_induction" in hits.columns and hits["pct_induction"].notna().any():
    h = hits.dropna(subset=["pct_induction"]).sort_values("pct_induction")
    fig, ax = plt.subplots(figsize=(5.0, 0.28 * len(h) + 1.4))
    ax.hlines(range(len(h)), 0, h.pct_induction, color=GREY, lw=1.2)
    ax.scatter(h.pct_induction, range(len(h)), s=42, color=RED, edgecolor=INK, lw=0.5, zorder=3)
    ax.axvline(50, color=INK, lw=0.8, ls="--")
    ax.set_yticks(range(len(h)), h.TF, fontsize=8.5, style="italic")
    ax.set_xlim(0, 100)
    ax.set_xlabel("percentile in our induction ranking\n(0 = most induced where cells die)",
                  fontsize=8.5)
    ax.set_title("Published factors in our own ranking", fontsize=10)
    ax.tick_params(axis="x", labelsize=8)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    save(fig, "c3_published_hits")

print(f"\n[4] done. {OUT}")
print("    read programme_vs_survival.csv. A programme explains type vulnerability only if its")
print("    correlation also beats random gene sets of the same size.")
