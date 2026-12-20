"""Step 11 (Windows, nvrep environment). Marker genes for any RGC type, computed from the
uninjured control cells, for choosing antibodies or in situ probes.

For each gene and each type it reports
    pct_in_type     fraction of cells of this type in which the gene is detected
    pct_other       the same fraction in all other RGC types
    pct_diff        pct_in_type minus pct_other (how specific the gene is)
    lfc             log2 fold change of mean expression, this type vs the rest
    auroc           how well the gene alone separates this type from the rest (0.5 = useless, 1 = perfect)
    is_tf, surface  flags for transcription factors and for likely cell-surface or secreted
                    proteins, which are the practical targets for live labelling

Genes are ranked by pct_diff, because a marker is only useful for staining if it is detected
in most cells of the target type and in few cells elsewhere. A large fold change on a gene
that is detected in 10% of cells is not a usable marker.

Output
    results/11_type_markers/markers_<type>.csv          full ranked table per requested type
    results/11_type_markers/known_markers_panel.csv     published RGC markers across all types
    results/11_type_markers/j1_markers_<type>.png/pdf   dot plot of the top markers

Usage
    conda activate nvrep
    cd NV-Rep/04_tf_analysis
    python 11_type_markers.py                        # the four Fig. 6 types
    python 11_type_markers.py 28_FmidiOFF 36_Novel   # or name the types yourself
"""
import _paths as _P  # shared folders, see _paths.py
import re
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from matplotlib import font_manager

ROOT = _P.ROOT
H5 = ROOT / "data" / "processed" / "control_all_types_counts.h5ad"
OUT = ROOT / "results" / "11_type_markers"
OUT.mkdir(parents=True, exist_ok=True)
TOP_N = 25
DEFAULT_TYPES = ["28_FmidiOFF", "36_Novel", "33_M1", "43_AlphaONS"]

# Published RGC markers, for orientation. F-RGC logic is from Rousso et al. 2016 Cell Reports,
# where Foxp2 marks all four F-RGC types and Foxp1 plus the Brn3 factors split them.
KNOWN = {
    "Foxp2": "F-RGC (all four types)", "Foxp1": "F-RGC, OFF types", "Pou4f2": "Brn3b",
    "Pou4f1": "Brn3a", "Pou4f3": "Brn3c", "Opn4": "ipRGC (melanopsin)", "Spp1": "alpha RGC (osteopontin)",
    "Kcnip2": "alpha RGC", "Tbr1": "OFF types / Tbr1+ RGC", "Satb2": "ooDS and others",
    "Cartpt": "ooDS", "Calb1": "calbindin", "Penk": "subset",
    "Mmp17": "subset", "Prkcq": "subset", "Coch": "subset", "Fes": "subset", "Il1rapl2": "subset",
    "Rbpms": "pan-RGC", "Slc17a6": "pan-RGC (Vglut2)", "Sncg": "pan-RGC", "Nefl": "pan-RGC",
    "Eomes": "ipRGC-related", "Tfap2d": "subset", "Meis2": "subset",
}
# crude surface/secreted flag by gene-name prefix, enough to shortlist live-labelling targets
SURFACE_RE = re.compile(r"^(Cd\d|Cdh|Pcdh|Itg|Slc|Kcn|Scn|Cacn|Gpr|Adgr|Lrrtm|Lrrc|Nrxn|Nlgn|Sema|Epha|Ephb|"
                        r"Robo|Dcc|Ntrk|Ret|Flt|Kit|Pdgfr|Igf1r|Tnfrsf|Il\d+r|Cntn|Negr|Opcml|Lsamp|Thy1|"
                        r"Ncam|L1cam|Mcam|Pecam|Spp1|Opn4|Chrn|Gab[rb]|Grik|Grin|Grm|P2r|Trp)", re.I)
TF_HINT = re.compile(r"^(Foxp?|Pou|Sox|Pax|Nr\d|Rxr|Rar|Stat|Irf|Klf|Sp\d|Egr|Jun|Fos|Atf|Creb|Mef2|Tbx|Tbr|"
                     r"Lhx|Isl|Dlx|Otx|Crx|Vsx|Six|Eya|Meis|Pbx|Hox|Gata|Runx|Ets|Elk|Elf|Etv|Zic|Zfp|Zbtb|"
                     r"Bcl11|Satb|Arid|Smarc|Hdac|Ezh|Ep300|Ncor|Rfx|Ahr|Hif1a|Srf|Prdm|Tfap|Insm|Neuro|Ascl)", re.I)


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
                     "axes.labelweight": "bold", "axes.titleweight": "bold", "pdf.fonttype": 42, "ps.fonttype": 42})


def save(fig, stem):
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"{stem}.{ext}", dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"    saved {stem}")


if not H5.exists():
    raise SystemExit(f"Missing {H5}. Run 02_build_and_match.py and 03_attach_labels.py first.")
a = sc.read_h5ad(H5)
if "counts" in a.layers:
    a.X = a.layers["counts"].copy()
sc.pp.normalize_total(a, target_sum=1e4)
sc.pp.log1p(a)
types = a.obs["type"].astype(str)
all_types = sorted(types.unique())
print(f"[1] {a.n_obs:,} control cells, {a.n_vars:,} genes, {len(all_types)} types")

want = sys.argv[1:] or DEFAULT_TYPES
bad = [t for t in want if t not in set(all_types)]
if bad:
    print(f"[!] not found: {', '.join(bad)}")
    print(f"    available types: {', '.join(all_types)}")
    want = [t for t in want if t not in bad]
if not want:
    raise SystemExit("No valid type requested.")

X = a.X.toarray() if hasattr(a.X, "toarray") else np.asarray(a.X)
det = X > 0
genes = np.asarray(a.var_names)


def markers_for(tname):
    m = (types == tname).to_numpy()
    pct_in = det[m].mean(0)
    pct_out = det[~m].mean(0)
    mu_in = X[m].mean(0)
    mu_out = X[~m].mean(0)
    keep = (pct_in >= 0.25) & (pct_in > pct_out)     # a usable marker must be in a quarter of the cells
    df = pd.DataFrame({"gene": genes, "pct_in_type": pct_in, "pct_other": pct_out,
                       "pct_diff": pct_in - pct_out,
                       "mean_in_type": mu_in, "mean_other": mu_out,
                       "lfc": np.log2((mu_in + 1e-9) / (mu_out + 1e-9))})
    df = df[keep].copy()
    # AUROC from the rank-sum statistic, on the kept genes only
    gidx = {g: i for i, g in enumerate(genes)}
    ranks = pd.DataFrame(X[:, [gidx[g] for g in df.gene]]).rank(axis=0).to_numpy()
    n1, n2 = m.sum(), (~m).sum()
    df["auroc"] = (ranks[m].sum(0) - n1 * (n1 + 1) / 2) / (n1 * n2)
    df["is_tf"] = [bool(TF_HINT.match(g)) for g in df.gene]
    df["surface_or_secreted"] = [bool(SURFACE_RE.match(g)) for g in df.gene]
    return df.sort_values("pct_diff", ascending=False).reset_index(drop=True)


tops = {}
for t in want:
    n = int((types == t).sum())
    df = markers_for(t)
    df.round(4).to_csv(OUT / f"markers_{t}.csv", index=False)
    tops[t] = df.head(TOP_N)
    print(f"\n[2] {t}  ({n} control cells).  Top {min(10, len(df))} by specificity:")
    print(df.head(10)[["gene", "pct_in_type", "pct_other", "pct_diff", "lfc", "auroc",
                       "is_tf", "surface_or_secreted"]].round(3).to_string(index=False))
    sf = df[df.surface_or_secreted].head(5)
    if len(sf):
        print(f"    best surface or secreted (easier for antibody work): {', '.join(sf.gene)}")

# ---------------------------------------------------------------- known marker panel across all types
pan = [g for g in KNOWN if g in set(genes)]
idx = [list(genes).index(g) for g in pan]
pct = pd.DataFrame({g: pd.Series(det[:, i]).groupby(types.to_numpy()).mean() for g, i in zip(pan, idx)})
pct.round(3).to_csv(OUT / "known_markers_panel.csv")
print(f"\n[3] published-marker panel written for {len(pan)} genes across {len(all_types)} types")
for t in want:
    row = pct.loc[t].sort_values(ascending=False)
    hits = row[row >= 0.25]
    print(f"    {t:14s} detected in >=25% of cells: "
          + (", ".join(f"{g} ({v:.0%}, {KNOWN[g]})" for g, v in hits.items()) if len(hits) else "none of the panel"))

# ---------------------------------------------------------------- dot plot
for t, df in tops.items():
    gl = list(df.gene)[::-1]
    sub = pct.reindex(columns=[g for g in gl if g in pct.columns])
    gi = [list(genes).index(g) for g in gl]
    mat = pd.DataFrame({g: pd.Series(det[:, i]).groupby(types.to_numpy()).mean() for g, i in zip(gl, gi)})
    order = [t] + [o for o in all_types if o != t]
    mat = mat.reindex(order)
    fig, ax = plt.subplots(figsize=(0.19 * len(order) + 2.6, 0.22 * len(gl) + 1.4))
    yy, xx = np.meshgrid(range(len(gl)), range(len(order)), indexing="ij")
    v = mat.T.to_numpy()
    sc_ = ax.scatter(xx.ravel(), yy.ravel(), s=(v.ravel() * 46).clip(0.4, None), c=v.ravel(),
                     cmap="Blues", vmin=0, vmax=1, edgecolors="#777777", linewidths=0.2)
    ax.set_yticks(range(len(gl)), gl, fontsize=6.5)
    ax.set_xticks(range(len(order)), ["C" + s.split("_")[0] for s in order], rotation=90, fontsize=5.5)
    ax.get_xticklabels()[0].set_color("#C62828")
    ax.get_xticklabels()[0].set_fontsize(7)
    ax.set_xlim(-0.6, len(order) - 0.4)
    ax.set_title(f"Candidate markers for {t}\n(first column is the target type)", fontsize=9)
    cb = fig.colorbar(sc_, ax=ax, fraction=0.025, pad=0.02)
    cb.set_label("fraction of cells with the gene detected", fontsize=6.5)
    cb.ax.tick_params(labelsize=6)
    ax.spines[["top", "right"]].set_visible(False)
    save(fig, f"j1_markers_{t}")

print(f"\n[4] tables and figures in {OUT}")
