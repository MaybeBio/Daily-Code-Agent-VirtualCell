import os as _os; WORK = _os.environ.get("NVREP_WORK", _os.path.dirname(_os.path.abspath(__file__))); UPLOADS = _os.environ.get("NVREP_UPLOADS", _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "data"))  # configurable paths, see README
"""Replace NV-Rep's fixed-K (K = 20) results by the nested-K results (nested_k.py) everywhere downstream.
Keeps backups: res_fm_plus_nvrep_allmetrics_K20.csv, supp_K20/, res_loso_splits_K20.csv.
Writes res_fm_plus_nvrep_allmetrics.csv, supp/*_{metrics,pred}.csv (NV-Rep rows), res_loso_splits.csv, nested_K_summary.csv."""
import os, glob, shutil, numpy as np, pandas as pd
from sklearn.metrics import accuracy_score, balanced_accuracy_score, f1_score, cohen_kappa_score
NM = pd.concat([pd.read_csv(f"nested_metrics_{m}.csv") for m in ["MN", "RGC", "LOSO"]])
NP = pd.concat([pd.read_csv(f"nested_pred_{m}.csv") for m in ["MN", "RGC", "LOSO"]])
TASKS = ["binary", "4class", "subtype", "susceptibility_LOSO"]

# 1. main results table
if not os.path.exists("res_fm_plus_nvrep_allmetrics_K20.csv"): shutil.copy("res_fm_plus_nvrep_allmetrics.csv", "res_fm_plus_nvrep_allmetrics_K20.csv")
R = pd.read_csv("res_fm_plus_nvrep_allmetrics_K20.csv")
R = R[~((R.base == "NV-Rep input") & R.task.isin(TASKS))]
new = NM[NM.task.isin(TASKS)]
pd.concat([R, new], ignore_index=True).to_csv("res_fm_plus_nvrep_allmetrics.csv", index=False)

# 2. held-out-subtype per-split table (baselines from fmplus2, NV-Rep from nested)
L = pd.concat([pd.read_csv(f) for f in sorted(glob.glob("fmplus2/RGC_LOSO_*.csv"))])
L = L[L.task == "susceptibility_LOSO"]
if not os.path.exists("res_loso_splits_K20.csv"): L.to_csv("res_loso_splits_K20.csv", index=False)
L = L[L.base != "NV-Rep input"]
S = NM[NM.task == "susceptibility_LOSO_split"].assign(task="susceptibility_LOSO")
pd.concat([L, S], ignore_index=True).to_csv("res_loso_splits.csv", index=False)

# 3. supplementary per-seed metrics and predictions
if not os.path.exists("supp_K20"): shutil.copytree("supp", "supp_K20")
for f in sorted(glob.glob("supp_K20/*_pred.csv")):
    P = pd.read_csv(f); ds, rest = os.path.basename(f).split("_", 1); loso = rest.startswith("LOSO"); seed = int(rest.split("_")[-2])
    q = NP[(NP.dataset == ds) & (NP.seed == seed) & ((NP.task == "susceptibility_LOSO") if loso else (NP.task != "susceptibility_LOSO"))]
    P = pd.concat([P[P.method != "NV-Rep"], q[P.columns]], ignore_index=True); P.to_csv(f.replace("supp_K20", "supp"), index=False)
for f in sorted(glob.glob("supp_K20/*_metrics.csv")):
    M = pd.read_csv(f); ds, rest = os.path.basename(f).split("_", 1); loso = rest.startswith("LOSO"); seed = int(rest.split("_")[-2])
    q = NM[(NM.dataset == ds) & (NM.seed == seed) & (NM.variant == "+ NV-Rep") & NM.task.isin(["susceptibility_LOSO"] if loso else ["binary", "4class", "subtype"])]
    q = q.assign(method="NV-Rep", group="Main")[M.columns]
    pd.concat([M[M.method != "NV-Rep"], q], ignore_index=True).to_csv(f.replace("supp_K20", "supp"), index=False)

# 4. K summary
K = NM[(NM.variant == "+ NV-Rep") & NM.task.isin(["binary", "4class", "subtype", "susceptibility_LOSO_split"])]
Ks = K.groupby(["dataset", "task"]).K_selected.apply(lambda v: ", ".join(f"{int(k)} ({c})" for k, c in sorted(v.value_counts().items()))).reset_index()
Ks.columns = ["dataset", "task", "K chosen (times)"]; Ks.to_csv("nested_K_summary.csv", index=False); print(Ks.to_string())
print(new[new.variant == "+ NV-Rep"].groupby("task")[["Accuracy", "Macro_F1", "AUROC"]].agg(["mean", "std"]).round(3))
