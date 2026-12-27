#!/usr/bin/env python3
"""Fast GPU-only cell-level evaluation: Gated ABMIL + Regime A (cell-random 80/20 split).

Runs directly over the extracted .fp16.npy cell shards on the GPU machine before teardown,
saving compact JSON results so all donor-level LOCO, bootstrap, anchor-stacking, and
figure generation can run locally on Mac at zero GPU cost.
"""
from __future__ import annotations

import argparse
import json
import time
from pathlib import Path
from typing import Dict, List

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedShuffleSplit
from sklearn.preprocessing import StandardScaler

from eval_study5 import (
    DL9_IDS,
    DL10_IDS,
    PATH5_MAND_IDS,
    RECIST4_IDS,
    build_donor_bags,
    fast_auc,
    load_pseudobulk_and_cxcl13,
    sanitize_features,
    train_eval_abmil_loco,
)


def run_regime_a_for_model(
    emb_dir: Path, pb_dir: Path, model_name: str, cohort_ids: List[str], pb_data: dict
) -> dict:
    per_coh = {}
    cell_aucs, donor_aucs, ns = [], [], []
    for cid in cohort_ids:
        fp16 = emb_dir / model_name / f"{cid}_cell_emb.fp16.npy"
        obs_p = pb_dir / f"{cid}_cell_obs.npz"
        if not fp16.exists() or not obs_p.exists():
            continue
        E = np.load(fp16, mmap_mode="r")
        obs = np.load(obs_p, allow_pickle=True)
        cy = obs["y_bin"].astype(int)
        cp = obs["patient"].astype(str)
        rng = np.random.default_rng(42)
        if len(cy) > 15000:
            idx = rng.choice(len(cy), size=15000, replace=False)
            Ec = sanitize_features(np.asarray(E[idx], dtype=np.float32))
            yc = cy[idx]
            pc = cp[idx]
        else:
            Ec = sanitize_features(np.asarray(E, dtype=np.float32))
            yc = cy
            pc = cp
        sss = StratifiedShuffleSplit(n_splits=1, test_size=0.2, random_state=42)
        tr, te = next(sss.split(Ec, yc))
        sc = StandardScaler().fit(Ec[tr])
        clf = LogisticRegression(C=0.1, class_weight="balanced", max_iter=200)
        clf.fit(sc.transform(Ec[tr]), yc[tr])
        pr_te = clf.decision_function(sc.transform(Ec[te]))
        c_auc = fast_auc(yc[te], pr_te)
        d_scores, d_ys = [], []
        for d in np.unique(pc[te]):
            dm = pc[te] == d
            d_scores.append(float(np.mean(pr_te[dm])))
            d_ys.append(int(yc[te][dm][0]))
        da_auc = fast_auc(np.array(d_ys), np.array(d_scores))
        n_d = len(pb_data[cid]["donors"])
        cell_aucs.append(c_auc)
        donor_aucs.append(da_auc)
        ns.append(n_d)
        per_coh[cid] = {
            "n_donors": n_d,
            "cell_auroc": round(c_auc, 4),
            "donor_agg_leaked_auroc": round(da_auc, 4),
        }
    return {
        "model": model_name,
        "regime_A_cell_random_cell_wN": round(float(np.average(cell_aucs, weights=ns)), 4) if cell_aucs else None,
        "regime_A_cell_random_donor_wN": round(float(np.average(donor_aucs, weights=ns)), 4) if donor_aucs else None,
        "per_cohort": per_coh,
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--emb-dir", type=Path, required=True)
    ap.add_argument("--ref-dir", type=Path, required=True)
    ap.add_argument("--out-json", type=Path, required=True)
    ap.add_argument("--models", nargs="+", required=True)
    args = ap.parse_args()
    args.out_json.parent.mkdir(parents=True, exist_ok=True)

    pb_dir = args.emb_dir / "classical_pb"
    ref_df = pd.read_csv(args.ref_dir / "donor_qc_all.csv")
    base_cohorts = sorted([p.name.replace("_pseudobulk.npz", "") for p in pb_dir.glob("*_pseudobulk.npz")])
    pb_data = load_pseudobulk_and_cxcl13(pb_dir, ref_df, base_cohorts)

    results = {"abmil_scores": {}, "regime_A": {}}
    if args.out_json.exists():
        with open(args.out_json) as f:
            results = json.load(f)

    for m in args.models:
        print(f"\n=== GPU Cell-Level Eval: {m} ===", flush=True)
        t0 = time.time()
        results["regime_A"][m] = run_regime_a_for_model(args.emb_dir, pb_dir, m, DL9_IDS, pb_data)
        print(
            f"  [Regime A] cell_wN={results['regime_A'][m]['regime_A_cell_random_cell_wN']} "
            f"donor_wN={results['regime_A'][m]['regime_A_cell_random_donor_wN']} ({time.time()-t0:.1f}s)",
            flush=True,
        )
        if m == "classical_pca":
            continue
        results["abmil_scores"].setdefault(m, {})
        for pname, pids, comps in [
            ("DL9", DL9_IDS, ("all", "tnk", "myel")),
            ("RECIST4", RECIST4_IDS, ("all",)),
            ("Path5_Mandard12", PATH5_MAND_IDS, ("all",)),
            ("DL10_SmartSeq2", DL10_IDS, ("all",)),
        ]:
            for comp in comps:
                key = f"{pname}__{comp}"
                t1 = time.time()
                bags, ys = build_donor_bags(args.emb_dir, pb_dir, m, pb_data, pids, comp=comp)
                if len(bags) < 4:
                    continue
                scores = train_eval_abmil_loco(bags, ys, pids, seeds=[0, 1, 2], max_bag_train=1024, epochs=25)
                results["abmil_scores"][m][key] = {k: [float(x) for x in v] for k, v in scores.items()}
                aucs, ns = [], []
                for cid, sc in scores.items():
                    aucs.append(fast_auc(ys[cid], sc))
                    ns.append(len(ys[cid]))
                print(
                    f"  [ABMIL] {pname}/{comp}: wN={np.average(aucs, weights=ns):.4f} ({time.time()-t1:.1f}s)",
                    flush=True,
                )
        with open(args.out_json, "w") as f:
            json.dump(results, f, indent=2)
    print(f"\n[DONE] Saved GPU cell-level eval to {args.out_json}", flush=True)


if __name__ == "__main__":
    main()
