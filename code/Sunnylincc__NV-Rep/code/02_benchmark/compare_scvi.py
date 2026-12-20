import os as _os; WORK = _os.environ.get("NVREP_WORK", _os.path.dirname(_os.path.abspath(__file__)))
"""Compare scVI fitted on all cells (published table) with scVI fitted on training cells only (scvi_trainonly.py),
next to NV-Rep (nested K), with paired per-seed differences. Writes scvi_trainonly_comparison.csv and
scvi_trainonly_per_seed.csv."""
import glob, numpy as np, pandas as pd
from scipy.stats import ttest_rel
OLD = pd.read_csv(_os.path.join(WORK, "res_fm_plus_nvrep_allmetrics.csv"))
NEW = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(_os.path.join(WORK, "scvi_trainonly", "*.csv")))])
NEW = NEW[NEW.task.isin(["binary", "4class", "subtype", "susceptibility_LOSO"])]
M = ["Accuracy", "Macro_F1", "AUROC"]
old_s = OLD[(OLD.base == "scVI")].assign(protocol="all cells (published)")
new_s = NEW.assign(protocol="training cells only")
nv = OLD[(OLD.base == "NV-Rep input")].assign(protocol="training cells only")
key = ["dataset", "task", "variant", "seed"]
per = pd.concat([old_s, new_s, nv])[["dataset", "task", "base", "variant", "protocol", "seed"] + M]
per.to_csv(_os.path.join(WORK, "scvi_trainonly_per_seed.csv"), index=False)
rows = []
for (d, t), g in NEW.groupby(["dataset", "task"]):
    for var in ["alone", "+ NV-Rep"]:
        o = old_s[(old_s.dataset == d) & (old_s.task == t) & (old_s.variant == var)].set_index("seed")
        w = new_s[(new_s.dataset == d) & (new_s.task == t) & (new_s.variant == var)].set_index("seed")
        n_ = nv[(nv.dataset == d) & (nv.task == t) & (nv.variant == "+ NV-Rep")].set_index("seed")
        s = sorted(set(o.index) & set(w.index) & set(n_.index))
        r = dict(dataset=d, task=t, scVI_variant=var, n_seeds=len(s))
        for m in M:
            r[f"{m} old"] = f"{o.loc[s, m].mean():.3f} ± {o.loc[s, m].std():.3f}"
            r[f"{m} new"] = f"{w.loc[s, m].mean():.3f} ± {w.loc[s, m].std():.3f}"
            r[f"{m} NV-Rep"] = f"{n_.loc[s, m].mean():.3f} ± {n_.loc[s, m].std():.3f}"
        dlt = n_.loc[s, "Accuracy"].values - w.loc[s, "Accuracy"].values
        r["NV-Rep minus new scVI (acc)"] = f"{dlt.mean():+.3f}"
        r["paired t P (acc)"] = f"{ttest_rel(n_.loc[s, 'Accuracy'], w.loc[s, 'Accuracy']).pvalue:.3g}" if len(s) > 1 and dlt.std() > 0 else "n/a"
        r["NV-Rep higher in seeds"] = f"{int((dlt > 0).sum())}/{len(s)}"
        rows.append(r)
C = pd.DataFrame(rows); C.to_csv(_os.path.join(WORK, "scvi_trainonly_comparison.csv"), index=False)
pd.set_option("display.width", 250); print(C[C.scVI_variant == "alone"][["dataset", "task", "n_seeds", "Accuracy old", "Accuracy new", "Accuracy NV-Rep", "AUROC old", "AUROC new", "AUROC NV-Rep", "NV-Rep minus new scVI (acc)", "paired t P (acc)", "NV-Rep higher in seeds"]].to_string(index=False))
print(C[C.scVI_variant == "+ NV-Rep"][["dataset", "task", "n_seeds", "Accuracy old", "Accuracy new", "AUROC old", "AUROC new"]].to_string(index=False))
