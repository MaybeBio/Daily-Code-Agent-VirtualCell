"""Step 20 (Windows, nvrep environment). One table that decides which transcription factors go
into the knockdown experiment, and one figure that shows why.

The problem this solves
  The evidence for a candidate is now spread over four result folders. Step 14 says whether a
  factor is induced after crush, step 16 says whether it is induced most in the types that die,
  the bootstrap intervals say whether that difference is stable, and the literature says whether
  knocking it down would help or hurt. Choosing an sgRNA by reading four files at once is how
  mistakes happen, and it is how Arid5a nearly became the first candidate despite being protective.

Five criteria, applied to every factor step 14 tested

  1. induced       the factor goes up after crush in this type, FDR < 0.05
  2. selective     it goes up more here than in the resilient types C33 and C43, and the
                   bootstrap interval of that difference does not cross zero
  3. tracks death  across all 43 types, the more a type dies the more the factor is induced,
                   which is a negative Spearman rho against survival
  4. knockable     detected in at least 20% of the cells after crush, so there is something to
                   knock down
  5. direction     the published direction is not protective. This one cannot be computed and is
                   read from a small table you can edit

Why criterion 5 cannot be dropped
  A factor induced hardest in the types that die is just as likely to be the cell's own rescue
  programme as the thing that kills it. Creb5, Arid5a, Stat3 and Smad1 all score well on criteria
  1 to 4 and are all reported to protect neurons, so knocking them down would be expected to make
  survival worse. No statistic separates a killer from a rescuer; only the literature or the
  experiment does.

The literature table
  data/tf_literature_direction.csv is written on the first run with the entries below and is never
  overwritten afterwards, so your edits survive. Columns are TF, direction (pro_death, protective,
  subtype_dependent, unknown), confidence (validated_in_RGC, published_other_context, unknown) and
  note. Anything missing from the table counts as unknown, which does not disqualify a factor.

Outputs (results/20_candidate_table/)
    candidate_table_<type>.csv    every tested factor with the five criteria and a verdict
    shortlist.csv                 the factors to order sgRNAs for, both types together
    s1_scorecard_<type>           the same thing as a figure, one row per factor

Usage
    conda activate nvrep
    cd NV-Rep/04_tf_analysis
    python 20_candidate_table.py
    python 20_candidate_table.py 36_Novel --top 20
"""
import _paths as _P  # shared folders, see _paths.py
import argparse
import re
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import font_manager

ap = argparse.ArgumentParser()
ap.add_argument("types", nargs="*", default=["28_FmidiOFF", "36_Novel"])
ap.add_argument("--root", default=str(_P.ROOT))
ap.add_argument("--top", type=int, default=16, help="factors drawn on the scorecard figure")
ap.add_argument("--min-pct", type=float, default=0.20)
ap.add_argument("--rank", default="gat", choices=["gat", "data"],
                help="gat ranks by the graph model's virtual knockdown and uses everything else "
                     "as a filter. data ranks by the step 14 and 16 evidence instead")
ap.add_argument("--gat-z", type=float, default=2.0,
                help="how far above the other factors a virtual knockdown must stand, in units of "
                     "the robust spread, to count as a primary candidate")
A = ap.parse_args()

ROOT = Path(A.root)
DATA, PROC = ROOT / "data", ROOT / "data" / "processed"
S14 = ROOT / "results" / "14_injury_tfs_strict"
S16 = ROOT / "results" / "16_candidate_figures"
S18 = ROOT / "results" / "18_gat"
OUT = ROOT / "results" / "20_candidate_table"
OUT.mkdir(parents=True, exist_ok=True)
RES_TYPES = ["33_M1", "43_AlphaONS"]
RED, BLUE, GREY, INK, GREEN = "#C62828", "#1F5FA8", "#BDBDBD", "#222222", "#2E7D32"

# Written to data/tf_literature_direction.csv on the first run only. Edit that file, not this list.
LIT = [
    ("Ddit3", "pro_death", "validated_in_RGC",
     "CHOP. Deletion raises RGC survival after optic nerve crush; with Jun deletion survival is near complete"),
    ("Jun", "pro_death", "validated_in_RGC",
     "Deletion raises 14 d RGC survival from about 29% to about 93%"),
    ("Atf4", "pro_death", "validated_in_RGC",
     "Deletion in RGCs protects in models of optic nerve injury and glaucoma"),
    ("Trp53", "pro_death", "published_other_context",
     "p53 and Puma axis drives neuronal apoptosis after axotomy"),
    ("Sox11", "subtype_dependent", "validated_in_RGC",
     "Promotes axon regeneration in most RGCs but kills alpha RGCs, so its effect depends on the type"),
    ("Klf4", "pro_death", "published_other_context",
     "Suppresses axon regeneration; deletion improves regeneration"),
    ("Klf9", "pro_death", "published_other_context",
     "Suppresses axon regeneration; knockdown improves regeneration"),
    ("Stat3", "protective", "validated_in_RGC",
     "CNTF and Stat3 signalling supports RGC survival and regeneration"),
    ("Creb5", "protective", "published_other_context",
     "Inhibits neuronal ferroptosis after spinal cord injury"),
    ("Arid5a", "protective", "published_other_context", "Promotes axon regeneration"),
    ("Smad1", "protective", "published_other_context", "BMP and Smad1 signalling promotes axon growth"),
    ("Klf6", "protective", "published_other_context", "Promotes axon regeneration"),
    ("Klf7", "protective", "published_other_context", "Promotes axon regeneration"),
    ("Ezh2", "protective", "published_other_context", "Promotes axon regeneration"),
    ("Atf3", "protective", "published_other_context",
     "Injury induced, generally reported as supporting regeneration"),
    ("Tfap2d", "protective", "published_other_context",
     "Deletion reduces RGC numbers; also a C36 identity marker, so it is confounded with cell type"),
    ("Hif1a", "unknown", "unknown", "Reported both ways depending on the injury model"),
    ("Cebpg", "unknown", "unknown", "Partner of Atf4 in the integrated stress response"),
    ("Jund", "unknown", "unknown", "AP-1 family, direction after optic nerve crush not established"),
    ("Mbd3", "unknown", "unknown", "No established role in RGC injury"),
    ("Ebf3", "unknown", "unknown", "No established role in RGC injury"),
]
LIT_FILE = DATA / "tf_literature_direction.csv"
if not LIT_FILE.exists():
    pd.DataFrame(LIT, columns=["TF", "direction", "confidence", "note"]).to_csv(LIT_FILE, index=False)
    print(f"[0] wrote {LIT_FILE.name}, edit it to add or change a published direction")
lit = pd.read_csv(LIT_FILE).set_index("TF")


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


# ---------------------------------------------------------------- shared inputs
rho = pd.DataFrame()
if (S16 / "induction_vs_survival.csv").exists():
    rho = pd.read_csv(S16 / "induction_vs_survival.csv").set_index("TF")
else:
    print("[!] induction_vs_survival.csv not found; criterion 3 will be left unknown")

ctrl_mean = None
if (PROC / "pseudobulk_mean.csv.gz").exists():
    m = pd.read_csv(PROC / "pseudobulk_mean.csv.gz", index_col=0, header=[0, 1])
    m.columns = pd.MultiIndex.from_tuples([(str(a), str(b)) for a, b in m.columns])
    ctrl_mean = m.xs("control", axis=1, level=1)

shortlists = []
for tname in A.types:
    f = S14 / f"injury_tfs_{tname}_all.csv"
    if not f.exists():
        f = S14 / f"injury_tfs_{tname}.csv"
    if not f.exists():
        print(f"[!] no step 14 table for {tname}, skipped")
        continue
    d = pd.read_csv(f)
    gf = S18 / f"gat_tf_ranking_{tname}.csv"
    if A.rank == "gat":
        if not gf.exists():
            raise SystemExit(f"{gf} not found. Run 18_gat_tf_ranking.py first, or pass --rank data")
        g = pd.read_csv(gf).rename(columns={"symbol": "TF"})
        # The graph model is the ranking. Everything step 14 and step 16 know is joined onto it as
        # a filter, so a factor the model likes but that cannot be knocked down, or that the
        # literature says is protective, is still thrown out.
        d = g.merge(d, on="TF", how="left")
        print(f"[1] {tname}: {len(d):,} factors ranked by the graph model, "
              f"{d['induction_score'].notna().sum():,} of them also tested in step 14")
    else:
        print(f"[1] {tname}: {len(d):,} factors tested in step 14")

    # ------------------------------------------------ the five criteria
    d["c1_induced"] = (d.get("fdr_target", pd.Series(np.nan, index=d.index)) < 0.05) & \
                      (d.get("lfc_target", pd.Series(0.0, index=d.index)) > 0)
    iv = S16 / f"q2_intervals_{tname}.csv"
    if iv.exists():
        q = pd.read_csv(iv).set_index("TF")
        d["ci_lo"] = d.TF.map(q["lo"])
        d["ci_hi"] = d.TF.map(q["hi"])
        d["c2_selective"] = (d.induction_score.fillna(-1) > 0) & (d.ci_lo.fillna(-1) > 0)
        c2_note = "difference against the resilient types, bootstrap interval above zero"
    else:
        d["ci_lo"] = d["ci_hi"] = np.nan
        d["c2_selective"] = d.induction_score.fillna(-1) > 0
        c2_note = "difference against the resilient types (no interval available, run step 16)"
    if len(rho):
        d["rho_vs_survival"] = d.TF.map(rho["rho_induction_vs_survival"])
        d["rho_p"] = d.TF.map(rho["p"])
        d["c3_tracks_death"] = d["rho_vs_survival"].fillna(1) < 0
    else:
        d["rho_vs_survival"] = d["rho_p"] = np.nan
        d["c3_tracks_death"] = False
    pct = d.get("pct_early_target")
    d["pct_early_target"] = pct if pct is not None else np.nan
    if pct is not None and d["pct_early_target"].notna().any():
        d["c4_knockable"] = d["pct_early_target"].fillna(0) >= A.min_pct
    elif "mean_expression_early" in d.columns:
        # Step 18 reports the mean level rather than the detection rate, so it stands in when the
        # step 14 table does not cover this factor.
        d["c4_knockable"] = d["mean_expression_early"] >= 0.15
    else:
        d["c4_knockable"] = True

    d["direction"] = d.TF.map(lit["direction"]).fillna("unknown")
    d["lit_confidence"] = d.TF.map(lit["confidence"]).fillna("unknown")
    d["lit_note"] = d.TF.map(lit["note"]).fillna("")
    d["c5_direction_ok"] = d["direction"] != "protective"

    # A factor whose uninjured level in this type is far below the resilient types gains a large
    # fold change simply by catching up with them. That is the Mbd3 case, and it is not induction.
    if ctrl_mean is not None and tname in ctrl_mean.columns:
        res = [t for t in RES_TYPES if t in ctrl_mean.columns]
        ct = d.TF.map(ctrl_mean[tname])
        cr = d.TF.map(ctrl_mean[res].mean(axis=1)) if res else np.nan
        d["baseline_artefact"] = (ct < 0.6 * cr) & (ct.notna()) & (pd.notna(cr))
    else:
        d["baseline_artefact"] = False

    crit = ["c1_induced", "c2_selective", "c3_tracks_death", "c4_knockable"]
    d["criteria_passed"] = d[crit].sum(axis=1)
    if "delta_z" in d.columns:
        d["gat_delta_z"] = d["delta_z"]
    if "delta_pred_log2_survival" in d.columns:
        d["gat_delta_pred"] = d["delta_pred_log2_survival"]

    def verdict_data(r):
        if r["direction"] == "pro_death" and r["lit_confidence"] == "validated_in_RGC":
            return "positive control"
        if r["direction"] == "protective":
            return "exclude, published as protective"
        if not r["c4_knockable"]:
            return "exclude, too little expression to knock down"
        if r["baseline_artefact"]:
            return "exclude, fold change comes from a low baseline"
        if r["criteria_passed"] == 4:
            return "primary candidate"
        if r["criteria_passed"] == 3:
            return "secondary candidate"
        return "not supported"

    def verdict_gat(r):
        """The graph model proposes, the filters dispose. A factor it ranks highly is still
        dropped when it cannot be knocked down or when the literature says it protects."""
        if r["direction"] == "pro_death" and r["lit_confidence"] == "validated_in_RGC":
            return "positive control"
        if r["direction"] == "protective":
            return "exclude, published as protective"
        if not r["c4_knockable"]:
            return "exclude, too little expression to knock down"
        if r.get("baseline_artefact", False):
            return "exclude, fold change comes from a low baseline"
        z = r.get("gat_delta_z", np.nan)
        if pd.isna(z):
            return "not ranked by the graph model"
        # There is nothing to knock down in a factor that the injury does not switch on, so being
        # induced in this type is required rather than merely counted.
        induced = bool(r["c1_induced"]) or bool(r["c2_selective"])
        if z >= A.gat_z and induced and r["criteria_passed"] >= 2:
            return "primary candidate"
        if z >= A.gat_z and not induced:
            return "graph model only, not induced in this type"
        if z >= A.gat_z:
            return "graph model only, weak other evidence"
        if z >= 1.0 and induced:
            return "secondary candidate"
        return "not supported"

    d["verdict"] = d.apply(verdict_gat if A.rank == "gat" else verdict_data, axis=1)
    # How many of the four data criteria back up what the graph model says. This is the column to
    # look at first, because a factor supported by both lines of evidence is the safest bet.
    d["converging_evidence"] = d["criteria_passed"]
    # Does the graph model get the known answers right? Deleting Jun, Ddit3 or Atf4 is published
    # to raise RGC survival, so their virtual knockdown should come out positive. If it does not,
    # the sign of the whole ranking is unreliable and no candidate from it should be ordered.
    if "gat_delta_z" in d.columns:
        ctrl_tf = lit[(lit.direction == "pro_death") & (lit.confidence == "validated_in_RGC")].index
        chk = d[d.TF.isin(ctrl_tf)][["TF", "gat_delta_z"]].dropna()
        if len(chk):
            right = int((chk.gat_delta_z > 0).sum())
            print(f"    direction check, validated pro-death factors: {right} of {len(chk)} come "
                  f"out positive as they should "
                  + ", ".join(f"{r.TF} {r.gat_delta_z:+.1f}" for r in chk.itertuples()))
            if right < len(chk) - 0 and right <= len(chk) / 2:
                print("    the graph model has the published direction backwards for most of them,")
                print("    so its ranking should not be used to choose a knockdown target yet.")
            chk.assign(type=tname).to_csv(OUT / f"direction_check_{tname}.csv", index=False)

    sort_cols = (["gat_delta_z", "criteria_passed"] if A.rank == "gat"
                 else ["criteria_passed", "induction_score"])
    d = d.sort_values([c for c in sort_cols if c in d.columns], ascending=False)
    keep = ["TF", "verdict", "gat_delta_z", "gat_delta_pred", "converging_evidence"] + crit + \
           ["induction_score", "ci_lo", "ci_hi", "lfc_target", "fdr_target", "rho_vs_survival",
            "rho_p", "pct_early_target", "mean_expression_early", "n_targets_in_graph",
            "direction", "lit_confidence", "baseline_artefact", "lit_note"]
    keep = [c for c in keep if c in d.columns]
    d[keep].round(4).to_csv(OUT / f"candidate_table_{tname}.csv", index=False)

    prim = d[d.verdict.isin(["primary candidate", "positive control"])]
    print(f"    {len(prim)} to take forward, "
          f"{(d.verdict == 'secondary candidate').sum()} secondary, "
          f"{(d.verdict == 'exclude, published as protective').sum()} excluded as protective")
    for _, r in prim.iterrows():
        gz = r.get("gat_delta_z", np.nan)
        print(f"      {r.verdict:18s} {r.TF:10s} graph z {gz:+.1f}  "
              f"other evidence {int(r.criteria_passed)}/4  "
              f"induction {r.induction_score:+.2f}" if pd.notna(gz) else
              f"      {r.verdict:18s} {r.TF:10s} other evidence {int(r.criteria_passed)}/4")
        shortlists.append({"type": tname, "TF": r.TF, "verdict": r.verdict,
                           "gat_delta_z": round(float(gz), 2) if pd.notna(gz) else np.nan,
                           "criteria_passed": int(r.criteria_passed),
                           "induction_score": round(float(r.induction_score), 3),
                           "rho_vs_survival": round(float(r.rho_vs_survival), 3)
                           if pd.notna(r.rho_vs_survival) else np.nan,
                           "direction": r.direction, "note": r.lit_note})

    # ------------------------------------------------ the scorecard figure
    show = pd.concat([d[d.verdict.isin(["positive control", "primary candidate"])],
                      d[~d.verdict.isin(["positive control", "primary candidate"])]]).head(A.top)
    show = show.iloc[::-1]
    labels = ["induced\nafter crush", "more than in\nresilient types", "induced where\ncells die",
              "expressed\nenough", "direction\nnot protective"]
    cols = crit + ["c5_direction_ok"]
    STEP = 1.9 if A.rank == "gat" else 1.55
    gat_mode = A.rank == "gat" and "gat_delta_pred" in show.columns
    if gat_mode:
        fig, (axb, ax) = plt.subplots(
            1, 2, figsize=(11.6, 0.34 * len(show) + 2.2), width_ratios=[1.0, 2.6],
            gridspec_kw={"wspace": 0.04})
        v = show["gat_delta_pred"].fillna(0).to_numpy()
        axb.barh(range(len(show)), v, color=RED, edgecolor=INK, lw=0.5, height=0.62)
        axb.set_yticks(range(len(show)), show.TF, fontsize=9, style="italic")
        axb.set_xlabel("virtual knockdown\n(change in predicted log2 survival)", fontsize=8)
        axb.axvline(0, color=INK, lw=0.8)
        axb.tick_params(axis="x", labelsize=7.5)
        axb.set_ylim(-0.7, len(show) - 0.3)
        for sp in ("top", "right", "left"):
            axb.spines[sp].set_visible(False)
    else:
        fig, ax = plt.subplots(figsize=(9.4, 0.34 * len(show) + 2.1))
    for j, c in enumerate(cols):
        xj = j * STEP
        for i, (_, r) in enumerate(show.iterrows()):
            ok = bool(r[c])
            ax.scatter([xj], [i], s=150, marker="o", color=(GREEN if ok else "#FFFFFF"),
                       edgecolor=(GREEN if ok else GREY), lw=1.2, zorder=3)
            if not ok:
                ax.plot([xj - 0.16, xj + 0.16], [i - 0.12, i + 0.12], color=GREY, lw=1.1, zorder=4)
                ax.plot([xj - 0.16, xj + 0.16], [i + 0.12, i - 0.12], color=GREY, lw=1.1, zorder=4)
    ax.set_xticks([j * STEP for j in range(len(cols))], labels, fontsize=7.5)
    if gat_mode:
        ax.set_yticks([])
    else:
        ax.set_yticks(range(len(show)), show.TF, fontsize=9, style="italic")
    ax.set_xlim(-0.9, (len(cols) - 1) * STEP + 5.6)
    ax.set_ylim(-0.7, len(show) - 0.3)
    VC = {"positive control": BLUE, "primary candidate": GREEN, "secondary candidate": INK}
    for i, (_, r) in enumerate(show.iterrows()):
        ax.text((len(cols) - 1) * STEP + 0.5, i, r.verdict, fontsize=8.5, va="center",
                color=VC.get(r.verdict, GREY))
    for sp in ("top", "right", "left", "bottom"):
        ax.spines[sp].set_visible(False)
    ax.tick_params(length=0)
    head = (f"{tname}, ranked by the graph model, filtered by everything else"
            if gat_mode else f"{tname}, which factors to take to the bench")
    fig.suptitle(head, fontsize=11, y=0.995)
    save(fig, f"s1_scorecard_{tname}")

if shortlists:
    sl = pd.DataFrame(shortlists)
    sl.to_csv(OUT / "shortlist.csv", index=False)
    print("\n[2] shortlist")
    print(sl.to_string(index=False))
print(f"\n[3] done. {OUT}")
print("    candidate_table_<type>.csv has every factor and why it was kept or dropped.")
print("    data/tf_literature_direction.csv is yours to edit; the verdict follows it.")
