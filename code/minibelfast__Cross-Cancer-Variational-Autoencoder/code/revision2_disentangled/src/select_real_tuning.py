"""Apply the preregistered development selection rule without inspecting final folds."""
import json
from pathlib import Path

import numpy as np
import pandas as pd

BASE = Path("/mnt/data3/STrnaseq/script/SCbatch/revision2_disentangled")
ROOT = BASE / "real" / "validation" / "development"


def primary(frame):
    out = frame.copy()
    out["bio_primary"] = (out["ARI"] + out["NMI"]) / 2
    return out


def main():
    protocol = json.loads((BASE / "src" / "real_tuning_protocol.json").read_text())
    hd = primary(pd.read_csv(ROOT / "hd" / "metrics_grouped.csv"))
    scvi = primary(pd.read_csv(ROOT / "scvi" / "metrics_grouped.csv"))
    reference = scvi.loc[scvi["method"] == "matched_scvi_trial_0"].iloc[0]
    ilisi_min = reference["iLISI"] - 0.02
    rare_min = reference["rare_recall"] - 0.05

    def choose(frame):
        feasible = frame["iLISI"] >= ilisi_min
        if np.isfinite(rare_min):
            feasible &= frame["rare_recall"] >= rare_min
        candidates = frame.loc[feasible].copy()
        if candidates.empty:
            raise RuntimeError("No configuration met the preregistered non-inferiority constraints")
        probe_col = candidates["shared_sample_probe"].fillna(np.inf)
        candidates = candidates.assign(_probe=probe_col)
        return candidates.sort_values(["bio_primary", "iLISI", "_probe"],
                                      ascending=[False, False, True]).iloc[0]

    selected = {"development_protocol": protocol, "ilisi_minimum": float(ilisi_min),
                "rare_recall_minimum": float(rare_min) if np.isfinite(rare_min) else None}
    for family, frame, trials in [("hd", hd, protocol["hd_trials"]),
                                  ("scvi", scvi, protocol["scvi_trials"])]:
        row = choose(frame)
        name = row["method"]
        trial_name = name.split("_")[-2] + "_" + name.split("_")[-1]
        trial = next(x for x in trials if name.endswith(x["name"]))
        selected[family] = {"run": name, "method": trial["method"], "config": trial["config"],
                            "bio_primary": float(row["bio_primary"]), "iLISI": float(row["iLISI"]),
                            "rare_recall": float(row["rare_recall"]),
                            "shared_sample_probe": float(row["shared_sample_probe"])}
    (ROOT / "locked_models.json").write_text(json.dumps(selected, indent=2))
    print(json.dumps(selected, indent=2))


if __name__ == "__main__":
    main()
