"""Step 14 (Windows, nvrep environment). Same analysis as step 13, but restricted to genuine
transcription factors.

Step 13 used mm_tfs.txt, which is the pySCENIC mm_mgi_tfs.txt list. That list is deliberately
permissive, a list of candidate regulators rather than of transcription factors, and it contains
ribosomal proteins (Rpl35, Rps10), glycolytic enzymes (Tpi1, Pkm), Bax, Prnp, Ywhae and others.
Those genes rise after injury as a general stress and translation response, and they crowded out
the real transcription factors in the step 13 ranking.

Transcription factor list, in order of preference
  1. AnimalTFDB, if you download it yourself and place it in data/ (see below). This is the
     preferred source and the script will say so when it finds one.
  2. Otherwise a composite list built from three converging lines of evidence, namely the
     regulators curated in CollecTRI, the regulators curated in mouse TRRUST, and the genes in
     the broad list whose symbol matches a known DNA-binding-domain family. Every candidate
     carries a tf_evidence column saying which of these supported it, so nothing is hidden.

To use AnimalTFDB, download the mouse transcription factor table from
https://guolab.wchscu.cn/AnimalTFDB4 (Download, Mus musculus, TF) and save it as
data/animaltfdb_mouse_tf.txt. Plain text, tab-separated, csv and xlsx all work, and the script
takes the Symbol column if there is one and otherwise the first column. Download the TF table,
not the TF cofactor table.

Everything else matches step 13. Factors are ranked by induction after crush in the target type
minus induction in the resilient types, tested on single cells.

Outputs (results/14_injury_tfs_strict/)
    tf_list_used.csv              the transcription factor list actually used, with its evidence
    injury_tfs_<type>.csv         ranked candidates
    n1_induction_<type>           induction in the target type against the resilient types
    n2_timecourse_<type>          time course of the top candidates
    sgrna_panel_strict.csv        compact panel across the requested types

Usage
    conda activate nvrep
    cd NV-Rep/04_tf_analysis
    python 14_injury_tfs_strict.py                      # C28 and C36
    python 14_injury_tfs_strict.py 28_FmidiOFF
"""
import _paths as _P  # shared folders, see _paths.py
import re
import sys
from pathlib import Path

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from matplotlib import font_manager
from scipy import sparse
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests

try:                                    # labels are repositioned so they do not overlap
    from adjustText import adjust_text
except ImportError:                     # pip install adjustText
    adjust_text = None

ROOT = _P.ROOT
DATA = ROOT / "data"
PROC = DATA / "processed"
OUT = ROOT / "results" / "14_injury_tfs_strict"
OUT.mkdir(parents=True, exist_ok=True)
TF_LIST = ROOT / "mm_tfs.txt"
TIMEPOINTS = ["control", "12h", "1d", "2d", "4d", "1w", "2w"]
EARLY = ["12h", "1d", "2d"]
RES_TYPES = ["33_M1", "43_AlphaONS"]
DEFAULT_TARGETS = ["28_FmidiOFF", "36_Novel"]
MIN_PCT_EARLY = 0.20          # must be expressed after injury, otherwise there is nothing to knock down
FDR_MAX = 0.10
TOP_N = 15
RED, BLUE, GREY, INK = "#C62828", "#1F5FA8", "#9E9E9E", "#222222"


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
    fonts = set(re.findall(rb"/BaseFont\s*/(?:[A-Z]{6}\+)?([A-Za-z0-9\-,]+)", (OUT / f"{stem}.pdf").read_bytes()))
    bad = [f.decode() for f in fonts if not f.startswith(b"Arial")]
    if bad:
        raise RuntimeError(f"{stem}.pdf contains non-Arial fonts: {bad}")
    print(f"    saved {stem}")


# ---------------------------------------------------------------- setup
lab = pd.read_csv(PROC / "cell_labels_all_timepoints.csv")
lab = lab[lab["type"].notna() & (lab["type"] != "Unassigned")]
cell2type = lab.set_index("cell")["type"]
cnt = pd.crosstab(lab["type"], lab["timepoint"])
surv = (share := cnt / cnt.sum(0))["2w"] / share["control"]
surv = surv[cnt["control"] >= 20].sort_values()
order = list(surv.index)
third = len(order) // 3
low_types, high_types = order[:third], order[-third:]

# any of these filenames is picked up, in this order; .xlsx and .csv work as well as plain text
ANIMALTFDB = [DATA / f"{stem}{ext}"
              for stem in ("animaltfdb_mouse_tf", "Mus_musculus_TF", "Mus_musculus_TF_list", "mouse_tf")
              for ext in ("", ".txt", ".tsv", ".csv", ".xlsx", ".xls")]
TF_FAMILY_PATTERNS = {
    "bHLH": "^(Ascl|Atoh|Neurod|Neurog|Olig\\d|Ptf1a|Hes\\d|Hey|Id[1-4]$|Myc|Mycn|Mycl|Max$|Mxd|Mxi1|Mnt$|Mlx|Srebf|Tfe[3b]|Mitf|Usf[12]|Bhlhe|Ahr$|Arnt|Hif1a|Hif3a|Epas1|Npas|Sim[12]|Clock|Arntl|Twist|Hand[12]|Scx$|Figla|Msc$|Myod1|Myf[56]|Myog|Tcf[341][125]?$|Ferd3l|Mesp|Lyl1|Tal[12]|Tcf15|Sohlh)",
    "bZIP": "^(Jun|Junb|Jund|Fos|Fosb|Fosl|Atf[1-7]|Ddit3|Creb[1-5]|Creb3|Crem|Cebp|Nfe2|Nfe2l|Maf[abfgk]?$|Mafb|Bach[12]|Batf|Xbp1|Dbp$|Hlf$|Tef$|Nfil3|Jdp2|Cebpz)",
    "Homeobox": "^(Hox[a-d]|Pou\\d|Lhx|Isl[12]|Dlx|Msx|Nkx|Otx|Crx$|Vsx|Six\\d|Pitx|Prrx|Shox|Barhl|Barx|Emx|En[12]$|Gbx|Gsx|Hhex|Irx\\d|Lmx|Meis|Pbx|Pknox|Phox|Rax$|Uncx|Vax|Alx|Arx$|Cux[12]|Dmbx|Evx|Hesx|Hmx|Homez|Mnx1|Nanog|Noto$|Obox|Onecut|Pdx1|Prop1|Rhox|Sebox|Tgif|Zfhx|Zhx|Hmbox|Dlx|Nobox|Pitx|Esx1|Leutx|Dprx)",
    "Forkhead": "^Fox[a-r]",
    "HMG": "^(Sox\\d|Tcf7|Lef1|Hmga|Hbp1|Ssrp1|Ubtf|Sry$)",
    "NuclearReceptor": "^(Nr[0-6][a-f]|Ar$|Esr[12]|Pgr$|Rar[abg]$|Rxr[abg]$|Thr[ab]$|Vdr$|Ppar[adg]$|Esrr[abg]$|Ror[abc]$|Nr4a)",
    "ZincFinger": "^(Zfp|Znf|Zbtb|Zic\\d|Zkscan|Zscan|Zxd|Gli[123]?$|Klf\\d|Sp[1-9]$|Egr\\d|Wt1$|Ctcf|Prdm|Snai[123]|Scrt|Ovol|Insm[12]|Glis[123]|Plagl|Plag1|Rreb1|Trps1|Vezf1|Zeb[12]|Myt1|St18$|Bcl11[ab]|Zfx$|Zfy|Patz1|Hic[12]|Zbed|Hivep|Churc1|Zfand|Zmat|Zgpat|Zcchc12)",
    "ETS": "^(Ets[12]|Erg$|Fli1|Elk[1-4]|Elf[1-5]|Ehf$|Etv\\d|Spi[1bc]|Gabpa|Spdef|Erf$|Ets2)",
    "IRF": "^Irf\\d",
    "STAT": "^Stat\\d",
    "NFkB": "^(Nfkb[12]|Rel$|Rela|Relb)",
    "NFAT": "^Nfat",
    "Runt": "^(Runx\\d|Cbfb)",
    "Tbox": "^(Tbx\\d|Tbr1|Eomes|Mga$|Tbr2)",
    "MADS": "^(Mef2[a-d]|Srf$)",
    "ARID": "^Arid\\d",
    "TEA": "^Tead\\d",
    "CUT": "^(Satb[12]|Onecut)",
    "AP2": "^Tfap2",
    "Grainyhead": "^(Grhl\\d|Tfcp2)",
    "CSL": "^Rbpj",
    "SMAD": "^Smad\\d",
    "NFI": "^Nfi[abcx]",
    "NFY": "^Nfy[abc]",
    "HSF": "^Hsf\\d",
    "E2F": "^(E2f\\d|Tfdp\\d)",
    "RFX": "^Rfx",
    "GATA": "^(Gata\\d|Zglp1)",
    "MYB": "^(Myb$|Mybl[12])",
    "THAP": "^Thap\\d",
    "Paired": "^Pax\\d",
    "EBF": "^Ebf\\d",
    "YY": "^Yy[12]$",
    "Other": "^(Aire$|Gmeb|Sp100|Ctcfl|Tgif|Hsfy|Mier|Nrf1$|Gtf2i|Zbtb)"
}
FAM_RE = {k: re.compile(v) for k, v in TF_FAMILY_PATTERNS.items()}


def family_of(sym):
    for k, r in FAM_RE.items():
        if r.match(sym):
            return k
    return ""


def read_animaltfdb():
    """Read a downloaded AnimalTFDB table. Takes a Symbol column if present, else the first column."""
    for p in ANIMALTFDB:
        if not p.exists() or p.is_dir():
            continue
        try:
            if p.suffix.lower() in (".xlsx", ".xls"):
                df = pd.read_excel(p)
            else:
                df = pd.read_csv(p, sep=None, engine="python")
        except Exception:
            try:
                df = pd.read_csv(p, sep="\t", header=None, names=["Symbol"])
            except Exception as e:
                print(f"[!] could not read {p.name}: {e}")
                continue
        col = next((c for c in df.columns
                    if str(c).strip().lower() in ("symbol", "gene", "gene_symbol", "gene name", "tf", "tf_symbol")),
                   df.columns[0])
        syms = {str(s).strip() for s in df[col] if str(s).strip() and str(s).strip().lower() != "nan"}
        # A human table lists symbols in capitals (SOX11); convert only when the file is clearly human,
        # otherwise mouse symbols that happen to be capitalised (AW146154, T) would be corrupted.
        if syms and sum(x.isupper() for x in syms) > 0.8 * len(syms):
            syms = {x[0] + x[1:].lower() if len(x) > 1 else x for x in syms}
        return syms, p.name
    return None, None


broad = set()
if TF_LIST.exists():
    broad = {l.strip() for l in TF_LIST.read_text().split() if l.strip()}

adb, adb_name = read_animaltfdb()
evidence = {}
if adb:
    tf_all, tf_src = adb, f"AnimalTFDB ({adb_name})"
    for g in tf_all:
        evidence[g] = "animaltfdb"
else:
    collectri = trrust = set()
    f = DATA / "collectri_mouse.csv"
    if f.exists():
        collectri = set(pd.read_csv(f)["source"].astype(str).unique())
    f = DATA / "trrust_rawdata.mouse.tsv"
    if f.exists():
        t = pd.read_csv(f, sep="\t")
        trrust = set(t[t.columns[0]].astype(str).unique())
    byfam = {g: family_of(g) for g in broad}
    byfam = {g: k for g, k in byfam.items() if k}
    tf_all = collectri | trrust | set(byfam)
    for g in tf_all:
        ev = []
        if g in collectri:
            ev.append("collectri")
        if g in trrust:
            ev.append("trrust")
        if g in byfam:
            ev.append("family:" + byfam[g])
        evidence[g] = ";".join(ev)
    tf_src = (f"composite (CollecTRI {len(collectri)}, TRRUST {len(trrust)}, "
              f"DNA-binding-domain family {len(byfam)})")
    print("[0] AnimalTFDB not found in data/. Using the composite list instead.")
    print("    For the preferred list, download the mouse TF table from https://guolab.wchscu.cn/AnimalTFDB4")
    print("    and save it as data/animaltfdb_mouse_tf.txt, then re-run.")
if not tf_all:
    raise SystemExit("No transcription factor list could be built. Provide data/animaltfdb_mouse_tf.txt.")

a0 = ad.read_h5ad(PROC / "control_all_types_counts.h5ad")
tfs = [g for g in a0.var_names if g in tf_all]
dropped = sorted(broad - tf_all) if broad else []
del a0
pd.DataFrame({"TF": sorted(tf_all), "evidence": [evidence.get(g, "") for g in sorted(tf_all)]}).to_csv(
    OUT / "tf_list_used.csv", index=False)
print(f"[1] {len(order)} RGC types, {len(tfs)} transcription factors present (list: {tf_src})")
if dropped:
    ex = [g for g in ("Rpl35", "Rps10", "Rpl6", "Tpi1", "Pkm", "Ywhae", "Prnp", "Cfl2", "Srp9",
                      "Ccdc25", "Cyb5r1", "Pck2", "Gadd45a", "Bax", "Ppargc1a") if g in set(dropped)]
    print(f"    {len(dropped)} genes from the broad list were excluded as not transcription factors"
          + (f", for example {', '.join(ex[:8])}" if ex else ""))

targets = sys.argv[1:] or DEFAULT_TARGETS
bad = [t for t in targets if t not in set(order)]
if bad:
    print(f"[!] not found: {', '.join(bad)}.  Available: {', '.join(order)}")
    targets = [t for t in targets if t not in bad]
if not targets:
    raise SystemExit("No valid target type.")
keep_types = set(targets) | set(RES_TYPES)

# ---------------------------------------------------------------- read the time course
# Single cells are kept only for the target and resilient types, which is what the test needs.
# For every other type only per-type means are kept, so memory stays small.
cells = {t: {} for t in keep_types}          # type -> timepoint -> DataFrame(cells x TFs)
type_means = {}                              # timepoint -> DataFrame(types x TFs)
print("[2] reading the time course")
for f in sorted((DATA / "h5ad").glob("GSE137398_ONCRGCs_*.h5ad")):
    x = ad.read_h5ad(f)
    tp = str(x.obs["timepoint"].iloc[0])
    x.obs["type"] = cell2type.reindex(x.obs_names).values
    x = x[x.obs["type"].isin(order)].copy()
    if not sparse.issparse(x.X):
        x.X = sparse.csr_matrix(x.X)
    sc.pp.normalize_total(x, target_sum=1e4)
    sc.pp.log1p(x)
    cols = [g for g in tfs if g in x.var_names]
    M = x[:, cols].X
    M = M.toarray() if sparse.issparse(M) else np.asarray(M)
    ty = x.obs["type"].astype(str).to_numpy()
    df = pd.DataFrame(M, columns=cols)
    type_means[tp] = df.groupby(ty).mean().reindex(columns=tfs)
    for t in keep_types:
        m = ty == t
        if m.sum():
            cells[t][tp] = df.loc[m].reindex(columns=tfs)
    print(f"    {tp:8s} {x.n_obs:6,d} cells")
    del x, M, df

have_early = [t for t in EARLY if t in type_means]
if "control" not in type_means or not have_early:
    raise SystemExit("Need the control and at least one early timepoint (12h, 1d or 2d).")
EPS = 0.05


def lfc_cells(tname):
    """log2 induction in one type, computed from its own cells, early post-crush vs control."""
    if tname not in cells or "control" not in cells[tname]:
        return None, None, None
    c = cells[tname]["control"]
    e = pd.concat([cells[tname][t] for t in have_early if t in cells[tname]])
    if len(c) < 5 or len(e) < 5:
        return None, None, None
    lfc = np.log2((e.mean(0) + EPS) / (c.mean(0) + EPS))
    pv = []
    cv, ev = c.to_numpy(), e.to_numpy()
    for i in range(cv.shape[1]):
        x1, x2 = cv[:, i], ev[:, i]
        if np.all(x1 == x1[0]) and np.all(x2 == x2[0]) and x1[0] == x2[0]:
            pv.append(1.0)
        else:
            pv.append(mannwhitneyu(x2, x1, alternative="two-sided").pvalue)
    return lfc, pd.Series(pv, index=c.columns), (e > 0).mean(0)


def lfc_group(type_list):
    """log2 induction averaged over a group of types, from per-type means."""
    tl = [t for t in type_list if t in type_means["control"].index]
    if not tl:
        return pd.Series(np.nan, index=tfs)
    c = type_means["control"].reindex(tl).mean(0)
    e = pd.concat([type_means[t].reindex(tl) for t in have_early]).groupby(level=0).mean().reindex(tl).mean(0)
    return np.log2((e + EPS) / (c + EPS))


def pct_group_early(type_list):
    """fraction of cells expressing, after injury, pooled over a group of types."""
    out = {}
    for g in tfs:
        num = den = 0
        for tp in have_early:
            for t in type_list:
                if t in cells and tp in cells[t] and g in cells[t][tp]:
                    v = cells[t][tp][g].to_numpy()
                    num += int((v > 0).sum()); den += len(v)
        out[g] = num / den if den else np.nan
    return pd.Series(out)


lfc_res = lfc_group(RES_TYPES)
pct_res_early = pct_group_early(RES_TYPES)
lfc_high = lfc_group(high_types)
print(f"[3] induction computed from {len(have_early)} early timepoints ({', '.join(have_early)}) versus control")

# ---------------------------------------------------------------- per target
tables = {}
for t in targets:
    lfc_t, p_t, pct_e = lfc_cells(t)
    if lfc_t is None:
        print(f"[!] {t}: not enough cells at control or early timepoints, skipped")
        continue
    lfc_low_ex = lfc_group([x for x in low_types if x != t])
    df = pd.DataFrame({"TF": tfs, "pct_early_target": pct_e.reindex(tfs).to_numpy(),
                       "lfc_target": lfc_t.reindex(tfs).to_numpy(),
                       "lfc_resilient": lfc_res.reindex(tfs).to_numpy(),
                       "pct_early_resilient": pct_res_early.reindex(tfs).to_numpy(),
                       "lfc_high_third": lfc_high.reindex(tfs).to_numpy(),
                       "lfc_other_low_types": lfc_low_ex.reindex(tfs).to_numpy(),
                       "p_target": p_t.reindex(tfs).to_numpy()})
    df["tf_evidence"] = [evidence.get(g, "") for g in df.TF]
    df["induction_score"] = df.lfc_target - df.lfc_resilient
    ok = df.p_target.notna()
    df.loc[ok, "fdr_target"] = multipletests(df.loc[ok, "p_target"], method="fdr_bh")[1]
    df["also_in_resilient"] = df.lfc_resilient > 0.2
    # when a factor is barely expressed in the resilient types, lfc_resilient is dominated by the
    # pseudocount and the induction score is not a fair comparison; flag it rather than drop it
    df["resilient_too_low_to_compare"] = df.pct_early_resilient < 0.05
    # which early timepoint peaks, useful for timing the experiment
    peak = []
    for g in df.TF:
        vals = {tp: (cells[t][tp][g].mean() if tp in cells[t] and g in cells[t][tp] else np.nan) for tp in have_early}
        peak.append(max(vals, key=lambda k: (-np.inf if np.isnan(vals[k]) else vals[k])) if vals else "")
    df["peak_timepoint"] = peak
    df.round(4).to_csv(OUT / f"injury_tfs_{t}_all.csv", index=False)

    sel = df[(df.pct_early_target >= MIN_PCT_EARLY) & (df.fdr_target < FDR_MAX)
             & (df.lfc_target > 0) & (df.induction_score > 0)].sort_values("induction_score", ascending=False)
    sel.round(4).to_csv(OUT / f"injury_tfs_{t}.csv", index=False)
    tables[t] = sel
    n_ctrl = len(cells[t]["control"])
    print(f"\n[4] {t}  ({n_ctrl} control cells).  {int((df.fdr_target < FDR_MAX).sum())} TFs change significantly "
          f"after crush, {len(sel)} are induced here and less so in the resilient types.")
    show = ["TF", "tf_evidence", "pct_early_target", "lfc_target", "lfc_resilient",
            "induction_score", "lfc_other_low_types", "fdr_target", "peak_timepoint",
            "also_in_resilient", "resilient_too_low_to_compare"]
    print(sel.head(15)[show].round(3).to_string(index=False))
    spec = sel[~sel.also_in_resilient]
    if len(spec):
        print(f"    not induced in the resilient types at all: {', '.join(spec.head(8).TF)}")

# ---------------------------------------------------------------- shared and panel
if len(tables) >= 2:
    ks = list(tables)
    sh = tables[ks[0]][["TF", "induction_score", "lfc_target", "fdr_target"]].merge(
        tables[ks[1]][["TF", "induction_score", "lfc_target", "fdr_target"]], on="TF",
        suffixes=(f"_{ks[0]}", f"_{ks[1]}"))
    sh["min_score"] = sh[[f"induction_score_{ks[0]}", f"induction_score_{ks[1]}"]].min(1)
    sh = sh.sort_values("min_score", ascending=False)
    sh.round(4).to_csv(OUT / "shared_injury_induced_strict.csv", index=False)
    print(f"\n[5] induced in BOTH {ks[0]} and {ks[1]}: {len(sh)}")
    if len(sh):
        print(sh.head(12).round(3).to_string(index=False))

rows = []
for t, df in tables.items():
    for _, r in df.head(25).iterrows():
        reason = []
        if r.pct_early_target >= 0.40:
            reason.append("expressed in much of the target type after crush")
        if not r.also_in_resilient:
            reason.append("not induced in resilient types")
        if r.lfc_other_low_types > 0.2:
            reason.append("also induced in other vulnerable types")
        if r.induction_score >= 0.5:
            reason.append("strong differential induction")
        if len(reason) >= 2:
            rows.append({"TF": r.TF, "target_type": t, "pct_early_target": round(r.pct_early_target, 3),
                         "lfc_target": round(r.lfc_target, 3), "induction_score": round(r.induction_score, 3),
                         "fdr_target": float(f"{r.fdr_target:.3g}"), "peak_timepoint": r.peak_timepoint,
                         "tf_evidence": r.tf_evidence,
                         "reasons": "; ".join(reason)})
panel = pd.DataFrame(rows)
panel.to_csv(OUT / "sgrna_panel_strict.csv", index=False)
print(f"\n[6] candidate panel: {len(panel)} entries (see sgrna_panel_injury.csv)")
if len(panel):
    print(panel.sort_values("induction_score", ascending=False).to_string(index=False))

# ---------------------------------------------------------------- figures
for t, sel in tables.items():
    if not len(sel):
        continue
    # m1: induction in target against induction in resilient types
    full = pd.read_csv(OUT / f"injury_tfs_{t}_all.csv")
    full = full[full.pct_early_target >= MIN_PCT_EARLY]
    fig, ax = plt.subplots(figsize=(5.2, 5.0))
    top = sel.head(TOP_N)
    # the axis must contain the labelled points, not just the bulk, or their labels fall off the canvas
    lim = max(float(np.nanpercentile(np.abs(np.r_[full.lfc_target, full.lfc_resilient]), 99.5)),
              float(np.nanmax(np.abs(np.r_[top.lfc_target, top.lfc_resilient]))) if len(top) else 0.0) * 1.25
    ax.axhline(0, color="#BBBBBB", lw=0.7)
    ax.axvline(0, color="#BBBBBB", lw=0.7)
    ax.fill_between([-lim, lim], [-lim, lim], [-lim - 2 * lim, lim - 2 * lim], color="#FBEFEF", lw=0, zorder=0)
    ax.plot([-lim, lim], [-lim, lim], color="#CCCCCC", lw=0.9, ls="--", zorder=1,
            label="equal induction in both")
    ax.scatter(full.lfc_target, full.lfc_resilient, s=8, c="#CCCCCC", edgecolors="none")
    ax.scatter(top.lfc_target, top.lfc_resilient, s=36, c=RED, edgecolors="white", linewidths=0.6, zorder=3)
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    texts = [ax.text(r.lfc_target, r.lfc_resilient, r.TF, fontsize=7, color=INK, zorder=4)
             for _, r in top.iterrows()]
    if adjust_text is not None and texts:
        adjust_text(texts, x=top.lfc_target.to_numpy(), y=top.lfc_resilient.to_numpy(), ax=ax,
                    expand_points=(1.6, 1.8), expand_text=(1.3, 1.5), force_text=(0.4, 0.8),
                    force_points=(0.3, 0.5), lim=500, only_move={"text": "xy"},
                    arrowprops=dict(arrowstyle="-", color="#999999", lw=0.5, shrinkA=3, shrinkB=3))
    elif texts:
        for tx in texts:
            tx.set_position((tx.get_position()[0] + 0.05, tx.get_position()[1] + 0.05))
        print("    [!] adjustText is not installed, labels may overlap. Install it with:"
              " python -m pip install adjustText")
    ax.set_xlabel(f"Induction after crush in {t}\n(log2, 12 h to 2 d vs control)", fontsize=8)
    ax.set_ylabel("Induction in the resilient types\n(C33, C43)", fontsize=8)
    ax.set_title(f"Factors induced in {t} but not in resilient types", fontsize=9.5)
    ax.text(lim * 0.96, -lim * 0.96, "shaded: induced more here\nthan in the resilient types",
            fontsize=6.8, color=RED, ha="right", va="bottom")
    ax.tick_params(labelsize=7.5)
    ax.spines[["top", "right"]].set_visible(False)
    save(fig, f"n1_induction_{t}")

    # m2: time course of the top candidates
    gl = list(sel.head(6).TF)
    tps = [p for p in TIMEPOINTS if p in type_means]
    fig, axes = plt.subplots(1, len(gl), figsize=(1.6 * len(gl), 2.2), sharex=True)
    axes = np.atleast_1d(axes)
    for ax, g in zip(axes, gl):
        yt = [type_means[p].loc[t, g] if t in type_means[p].index else np.nan for p in tps]
        yr = [type_means[p].reindex(RES_TYPES)[g].mean() for p in tps]
        yl = [type_means[p].reindex([x for x in low_types if x != t])[g].mean() for p in tps]
        ax.plot(range(len(tps)), yt, color=RED, lw=1.9, marker="o", ms=3.2, label="C" + t.split("_")[0])
        ax.plot(range(len(tps)), yl, color=GREY, lw=1.0, ls="--", label="other vulnerable types")
        ax.plot(range(len(tps)), yr, color=BLUE, lw=1.2, ls=":", label="resilient (C33, C43)")
        ax.set_title(g, fontsize=8.5)
        ax.set_xticks(range(len(tps)), tps, rotation=90, fontsize=6)
        ax.tick_params(axis="y", labelsize=6)
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylabel("mean expression\n(log normalised)", fontsize=7.5)
    axes[-1].legend(fontsize=5.5, frameon=False, loc="best")
    fig.suptitle(f"Injury-induced candidates in {t}", fontsize=9.5, y=1.05)
    save(fig, f"n2_timecourse_{t}")

print(f"\n[7] tables and figures in {OUT}")
