"""Local post-hoc analysis (CPU only). Run from repo root: python3 code/polish_artifacts.py"""
import json, math, collections
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import fisher_exact, ttest_ind
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
DATA, ASSETS = ROOT / "data", ROOT / "docs" / "assets"
ASSETS.mkdir(parents=True, exist_ok=True)

H = json.load(open(DATA / "hallmarks_2020.json"))
RIBO = ("RPL", "RPS", "MRPL", "MRPS", "EEF", "EIF")
S = lambda k: {g.upper() for g in H[k]}
PW = {"OXPHOS": S("Oxidative Phosphorylation"), "FAO": S("Fatty Acid Metabolism"), "ROS": S("Reactive Oxygen Species Pathway"),
      "Hypoxia": S("Hypoxia"), "EMT": S("Epithelial Mesenchymal Transition"), "E2F": S("E2F Targets"),
      "MYC_noRibo": {g for g in S("Myc Targets V1") if not g.startswith(RIBO)}, "UPR": S("Unfolded Protein Response")}

# Background gene universe (same source as the original run)
try:
    from huggingface_hub import hf_hub_download
    bg = {g.upper() for g in json.load(open(hf_hub_download("google/cellgemma-e4b", "controls_sample.json")))["tahoe"]["genes"]}
except Exception:
    bg = None
N_BG = len(bg) if bg else 19881

def score(up, dn):
    U, D = set(up), set(dn); out = {}
    for k, P in PW.items():
        P = P & bg if bg else P; n = len(P)
        hu, hd = len(U & P), len(D & P)
        pu = max(fisher_exact([[hu, max(0, len(U) - hu)], [max(0, n - hu), max(0, N_BG - len(U) - n + hu)]], alternative="greater")[1], 1e-300)
        pd_ = max(fisher_exact([[hd, max(0, len(D) - hd)], [max(0, n - hd), max(0, N_BG - len(D) - n + hd)]], alternative="greater")[1], 1e-300)
        out[k] = round(-math.log10(pu) if hu >= hd else math.log10(pd_), 3)
    ms = -(out["OXPHOS"] + out["FAO"] + out["ROS"] + out["Hypoxia"]) / 4
    pc = (out["E2F"] + out["MYC_noRibo"]) / 2
    out["Raw_Composite"] = round(ms + 0.35 * pc - 0.15 * max(0, out["UPR"]), 3)
    return out

# 1. merge + dedupe
merged = {}
for f in ["STAGE1", "STAGE2"]:
    for l in open(DATA / f"{f}_checkpoint.jsonl"):
        if l.strip():
            r = json.loads(l)
            blinded = r["compound"].endswith("_BLIND")
            merged[(r["compound"], r["dose"], r["cell_idx"], r["seed"], blinded)] = r
recs = list(merged.values())
for r in recs:
    r.update(score(r["raw_up"], r["raw_down"]))
s1keys = {json.loads(l)["compound"] + str((json.loads(l)["dose"], json.loads(l)["cell_idx"], json.loads(l)["seed"])) for l in open(DATA / "STAGE1_checkpoint.jsonl") if l.strip()}
# baseline defined on Stage 1 negative-control runs only (as pre-registered)
neg = [r["Raw_Composite"] for r in recs if r["compound"] + str((r["dose"], r["cell_idx"], r["seed"])) in s1keys and r["compound"] in ("Acetaminophen", "Aspirin") and r["dose"] == 5.0]
base, neg_sd = float(np.mean(neg)), float(np.std(neg, ddof=1))
for r in recs:
    r["Delta"] = r["Raw_Composite"] - base
with open(DATA / "merged_checkpoint.jsonl", "w") as f:
    for r in recs: f.write(json.dumps(r) + "\n")

sel = lambda c: [r for r in recs if r["compound"] == c and r["dose"] == 5.0]
tmz, blind, asp = sel("Trimetazidine"), sel("Trimetazidine_BLIND"), sel("Aspirin")
print("n named/blind/aspirin:", len(tmz), len(blind), len(asp))
# reproduction check against stage2_summary.csv
s2 = pd.read_csv(DATA / "stage2_summary.csv").set_index("Compound")
for c in ["Trimetazidine", "Aspirin", "Trimetazidine_BLIND"]:
    print("repro", c, round(np.mean([r["Delta"] for r in sel(c)]), 3), "vs saved", s2.loc[c, "Mean_Delta"])

a, b = np.array([r["Delta"] for r in tmz]), np.array([r["Delta"] for r in asp])
t, p = ttest_ind(a, b, equal_var=False)
sp = math.sqrt(((len(a) - 1) * a.var(ddof=1) + (len(b) - 1) * b.var(ddof=1)) / (len(a) + len(b) - 2))
d = (a.mean() - b.mean()) / sp

# gene audit
def cons(rs, key, thr):
    c = collections.Counter(g for r in rs for g in set(r[key])); return {g for g, n in c.items() if n >= thr}
GLY = ["GAPDH", "ALDOA", "IGFBP3"]; IEG = ["FOS", "JUN", "IER3", "ZFP36", "BTG1", "PNRC1"]
audit = {"welch_t": round(float(t), 3), "welch_p": float(p), "cohens_d": round(float(d), 3),
         "n_named": len(tmz), "n_blind": len(blind), "n_aspirin": len(asp),
         "named_mean": round(float(a.mean()), 3), "aspirin_mean": round(float(b.mean()), 3),
         "neg_baseline_raw": round(base, 3), "neg_sd_raw": round(neg_sd, 3), "genes": {}}
for key in ["raw_down", "raw_up"]:
    nm, bl = cons(tmz, key, 6), cons(blind, key, 3)
    for hk, hs in {"Hypoxia": PW["Hypoxia"], "Fatty Acid Metabolism": PW["FAO"], "ROS": PW["ROS"], "OXPHOS": PW["OXPHOS"]}.items():
        both, only = sorted(nm & bl & hs), sorted((nm & hs) - bl)
        audit["genes"].setdefault(hk, {})[key] = {"named_ge6of9_and_blind_3of3": both, "named_only": only,
            "glycolysis_hypoxia": [g for g in both + only if g in GLY],
            "immediate_early_stress": [g for g in both + only if g in IEG]}
json.dump(audit, open(DATA / "trimetazidine_gene_audit.json", "w"), indent=1)
print(json.dumps({k: v for k, v in audit.items() if k != "genes"}, indent=1))

# 3. figures
OI = {"blue": "#0072B2", "verm": "#D55E00", "green": "#009E73", "orange": "#E69F00", "sky": "#56B4E9", "pink": "#CC79A7", "yellow": "#F0E442", "grey": "#666666"}
plt.rcParams.update({"font.family": "sans-serif", "font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
order = [("Niclosamide", "Niclosamide"), ("Belinostat", "Belinostat"), ("Trimetazidine_BLIND", "Trimetazidine [Compound_X Blind]"),
         ("Trimetazidine", "Trimetazidine [Named]"), ("Tafenoquine", "Tafenoquine"), ("Pyrimethamine", "Pyrimethamine"),
         ("Aspirin", "Aspirin"), ("Trametinib", "Trametinib")]
fig, ax = plt.subplots(figsize=(8.2, 4.4))
asp_ci = [float(x) for x in s2.loc["Aspirin", "CI_95"].strip("[]").split(",")]
ax.axvspan(*asp_ci, color=OI["sky"], alpha=0.25, lw=0, label="Aspirin 95% CI")
ax.axvline(2 * neg_sd, ls="--", color=OI["verm"], lw=1, label="Neg + 2 SD")
for i, (k, lab) in enumerate(order):
    y = len(order) - 1 - i; lo, hi = [float(x) for x in s2.loc[k, "CI_95"].strip("[]").split(",")]
    col = OI["green"] if "BLIND" in k else OI["blue"] if k == "Trimetazidine" else OI["grey"]
    ax.errorbar(s2.loc[k, "Mean_Delta"], y, xerr=[[s2.loc[k, "Mean_Delta"] - lo], [hi - s2.loc[k, "Mean_Delta"]]], fmt="o", color=col, capsize=3, ms=6)
    ax.text(1.02, y, f"{s2.loc[k,'Consistency_gt_Neg2SD']}   UPR {s2.loc[k,'Mean_UPR']:+.1f}", transform=ax.get_yaxis_transform(), va="center", fontsize=8)
ax.set_yticks(range(len(order))); ax.set_yticklabels([l for _, l in order][::-1])
ax.text(1.02, len(order) - 0.35, "N/runs > Neg+2SD   UPR", transform=ax.get_yaxis_transform(), fontsize=7.5, color=OI["grey"])
ax.set_xlabel("Delta vs inert-negative baseline (mean, 95% bootstrap CI)"); ax.legend(frameon=False, loc="lower right", fontsize=8)
fig.tight_layout()
for e, kw in [("svg", {}), ("png", {"dpi": 300})]: fig.savefig(ASSETS / f"fig1_stage2_forest.{e}", facecolor="white", **kw)
plt.close(fig)

s1 = pd.read_csv(DATA / "stage1_summary.csv")
armc = {"Cross-Field": OI["blue"], "Positive Control": OI["green"], "Negative Control": OI["grey"], "Directional Control": OI["orange"]}
fig, ax = plt.subplots(figsize=(8.2, 5.6))
for arm, g in s1.groupby("Arm"):
    ax.scatter(g["UPR"], g["Delta_vs_Neg"], c=armc.get(arm, "k"), label=arm, s=42, edgecolor="white", lw=0.6, zorder=3)
def pt(c, dose): r = s1[(s1.Compound == c) & (s1.Dose_uM == dose)].iloc[0]; return r["UPR"], r["Delta_vs_Neg"], r["Delta_vs_Neg"]
calls = [("Belinostat", 5.0, "Belinostat +6.21\n(IN_TAHOE)", (-5.5, 7.8)), ("Vorinostat", 5.0, "Vorinostat +0.05\n(TRUE_UNSEEN)", (8.2, 2.5)),
         ("Trazodone", 5.0, "Trazodone -5.14", (4.0, -7.2)), ("Niclosamide", 0.5, "Niclosamide 0.5 \u00b5M", (6.3, -2.1)),
         ("Niclosamide", 5.0, "Niclosamide 5.0 \u00b5M", (4.5, 11.3)), ("Doxycycline", 5.0, "Doxycycline +3.01", (-5.0, 5.2)),
         ("Trimetazidine", 5.0, "Trimetazidine +2.67", (-5.7, 1.0))]
for c, dose, txt, xy in calls:
    x, y, _ = pt(c, dose)
    ax.annotate(txt, (x, y), xytext=xy, fontsize=8, arrowprops=dict(arrowstyle="->", color="#333", lw=0.8), zorder=4)
ax.axhline(0, color="#aaa", lw=0.8, zorder=1)
ax.set_xlabel("UPR signed log10 p (toxicity proxy)"); ax.set_ylabel("Delta vs Neg"); ax.legend(frameon=False, fontsize=8, loc="lower right")
fig.tight_layout()
for e, kw in [("svg", {}), ("png", {"dpi": 300})]: fig.savefig(ASSETS / f"fig2_stage1_quadrant.{e}", facecolor="white", **kw)
print("done")
