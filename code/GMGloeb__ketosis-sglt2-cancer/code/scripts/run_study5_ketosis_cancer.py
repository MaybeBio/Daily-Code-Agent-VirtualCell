"""Study 5 Step 3: Local CellGemma Inference for Ketosis Induction, SGLT2 Inhibition,
and Anti-Warburg Reprogramming Across Cancer Cell Lines & Healthy Control.

76 local `google/cellgemma-e4b` inferences (bfloat16 MPS):
  - Stage 5.1A (24 runs): 24-compound screen on built-in A549 (tahoe cell_idx=0)
  - Stage 5.1B (12 runs): n=3 extra single-cell A549 replicates (idx=1,2,3) for 4 comparators -> n=4 total
  - Stage 5.1C (12 runs): 12 metabolic/ketogenic CRISPR KDs on A549 (rpe1 context)
  - Stage 5.2A (24 runs): 6 core agents x 4 contexts (K562, PC3, C4-2, Healthy Fibroblast)
  - Stage 5.2B (4 runs) : 4 ketogenic drug combinations on A549 (tahoe cell_idx=0)
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from cache_utils import load_cache_npz
from cellgemma_oi_core import (
    CellGemmaLocalRunner,
    format_combo_perturbation,
    format_crispr_perturbation,
    format_drug_perturbation,
)

BASE = Path("/Users/garrettgloeb/.gemini/antigravity/scratch/cellgemma-studies")
DATA_DIR = BASE / "data"
S5_GEO = DATA_DIR / "geo_cancer_s5"
RES_DIR = BASE / "results"
S5_CACHE = RES_DIR / "study5_lfc_cache"
S5_CKPT = RES_DIR / "study5_predictions.jsonl"

TARGET_SUMS = {"tahoe": 2200.0, "rpe1": 12800.0, "k562": 12800.0}

METABOLIC_KDS = [
    "SLC5A2", "SLC5A1", "SLC2A1", "HK2", "LDHA", "PDK1",
    "HIF1A", "MTOR", "FASN", "PRKAA1", "HMGCS2", "BDH1",
]

KETO_MODULES = {
    "Ketogenesis_FAO_Up": [
        "HMGCS2", "BDH1", "OXCT1", "ACAT1", "CPT1A", "CPT1B", "PPARA",
        "PPARGC1A", "FGF21", "ACOX1", "HADHA", "HADHB", "ECHS1", "ACADVL", "SLC27A1", "CD36",
    ],
    "AMPK_Arrest_Autophagy_Up": [
        "CDKN1A", "CDKN1B", "TP53", "GADD45A", "BTG2", "SESN2", "DDIT4",
        "TXNIP", "FOXO3", "ULK1", "GABARAPL1", "SQSTM1", "PRKAA2", "ASNS",
    ],
    "Warburg_Glycolysis_Axis": [
        "SLC2A1", "HK2", "PFKP", "PFKFB3", "ALDOA", "GAPDH", "ENO1",
        "PKM", "LDHA", "SLC16A3", "PDK1", "HIF1A",
    ],
    "Anabolic_Lipid_mTOR_Axis": [
        "FASN", "ACACA", "ACLY", "SCD", "SREBF1", "HMGCR", "RPTOR",
        "EIF4E", "ODC1", "MYC", "CCND1", "MKI67",
    ],
    "Mito_OXPHOS_Axis": [
        "MT-CO1", "MT-CO2", "MT-CO3", "MT-ATP6", "MT-ND1", "MT-ND4",
        "CS", "SDHB", "UQCRC2", "NDUFS1",
    ],
}


def compute_keto_score(vec: np.ndarray, g2i: dict[str, int]) -> dict[str, float]:
    out = {}
    for mname, mgenes in KETO_MODULES.items():
        idxs = [g2i[g] for g in mgenes if g in g2i]
        out[mname] = float(vec[idxs].mean()) if idxs else 0.0
    mito_drop = max(0.0, -out["Mito_OXPHOS_Axis"])
    out["keto_reprog_score"] = (
        1.5 * out["Ketogenesis_FAO_Up"]
        + 1.0 * out["AMPK_Arrest_Autophagy_Up"]
        - 1.5 * out["Warburg_Glycolysis_Axis"]
        - 1.0 * out["Anabolic_Lipid_mTOR_Axis"]
        - 0.5 * mito_drop
    )
    return out


def load_done() -> dict[str, dict[str, Any]]:
    done: dict[str, dict[str, Any]] = {}
    if S5_CKPT.exists():
        with open(S5_CKPT, encoding="utf-8") as f:
            for line in f:
                if line.strip():
                    r = json.loads(line)
                    done[r["run_id"]] = r
    return done


def run_one(
    runner: CellGemmaLocalRunner,
    done: dict[str, dict[str, Any]],
    *,
    run_id: str,
    stage: str,
    kind: str,
    pert_name: str,
    context_id: str,
    dataset: str,
    pert_text: str,
    expr_map: dict[str, float] | None = None,
    builtin_idx: int | None = None,
    extra: dict[str, Any] | None = None,
) -> None:
    npz_path = S5_CACHE / f"{run_id}.npz"
    if run_id in done and npz_path.exists():
        print(f"  [SKIP] {run_id}")
        return

    if expr_map is not None:
        genes, ctrl_expr, baseline = runner.build_custom_control(dataset, expr_map, target_sum=TARGET_SUMS[dataset])
    else:
        assert builtin_idx is not None
        genes, ctrl_expr, baseline, _ = runner.get_builtin_control(dataset, builtin_idx)

    res = runner.predict(
        dataset=dataset,
        perturbation_text=pert_text,
        genes=genes,
        ctrl_expr=ctrl_expr,
        baseline=baseline,
        temperature=0.0,
        max_new_tokens=256,
        seed=42,
    )
    S5_CACHE.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        npz_path,
        pred_lfc=res["pred_lfc"].astype(np.float32),
        residual_vec=res["residual_vec"].astype(np.float32),
        dataset=np.array(dataset),
    )
    rec: dict[str, Any] = {
        "run_id": run_id,
        "stage": stage,
        "kind": kind,
        "pert_name": pert_name,
        "context_id": context_id,
        "dataset": dataset,
        "gen_meta": res["gen_meta"],
        "n_up": len(res["up_genes"]),
        "n_down": len(res["down_genes"]),
        "up_genes": res["up_genes"],
        "down_genes": res["down_genes"],
    }
    if extra:
        rec.update(extra)
    with open(S5_CKPT, "a", encoding="utf-8") as f:
        f.write(json.dumps(rec) + "\n")
    done[run_id] = rec
    gm = res["gen_meta"]
    print(
        f"  [DONE] {run_id:48s} | {gm['elapsed_s']:5.1f}s ({gm['tok_per_s']:.1f} tok/s) | "
        f"+{len(res['up_genes']):2d}/-{len(res['down_genes']):2d} | top+={res['up_genes'][:4]} top-={res['down_genes'][:4]}"
    )


def build_a549_linear_expr_map(runner: CellGemmaLocalRunner) -> dict[str, float]:
    # Average expm1 of first 25 built-in A549 cells so rpe1 mapping sees linear count scale
    t_genes = [g.upper() for g in runner.controls_all["tahoe"]["genes"]]
    cells = runner.controls_all["tahoe"]["cells"][:25]
    mat = np.vstack([np.expm1(np.array(c["expression"], dtype=np.float64)) for c in cells])
    mean_lin = mat.mean(axis=0)
    return dict(zip(t_genes, mean_lin.tolist()))


def run_all_stages(runner: CellGemmaLocalRunner, done: dict[str, dict[str, Any]]) -> None:
    lib = pd.read_csv(DATA_DIR / "study5_ketosis_cancer_library.csv")
    lib_idx = lib.set_index("compound_name")

    print("\n=== STAGE 5.1A: 24-Compound Ketosis & Anti-Warburg Screen on A549 ===")
    for _, r in lib.iterrows():
        nm = str(r["compound_name"])
        slug = "".join(c if c.isalnum() else "_" for c in nm)
        pert = format_drug_perturbation(nm, str(r["canonical_smiles"]), float(r["concentration_um"]))
        run_one(
            runner, done,
            run_id=f"S5_a549_{slug}",
            stage="S5_Screen",
            kind="drug_a549",
            pert_name=nm,
            context_id="A549_cell0",
            dataset="tahoe",
            builtin_idx=0,
            pert_text=pert,
            extra={"mech_class": str(r["mech_class"]), "sub_target": str(r["sub_target"])},
        )

    print("\n=== STAGE 5.1B: Single-Cell A549 Replicates (idx=1..3 -> n=4 total) ===")
    for nm in ["Canagliflozin", "Empagliflozin", "Beta-Hydroxybutyrate", "Dichloroacetate"]:
        r = lib_idx.loc[nm]
        slug = "".join(c if c.isalnum() else "_" for c in nm)
        pert = format_drug_perturbation(nm, str(r["canonical_smiles"]), float(r["concentration_um"]))
        for cidx in [1, 2, 3]:
            run_one(
                runner, done,
                run_id=f"S5_a549rep_cell{cidx}_{slug}",
                stage="S5_Replicates",
                kind="a549_replicate",
                pert_name=nm,
                context_id=f"A549_cell{cidx}",
                dataset="tahoe",
                builtin_idx=cidx,
                pert_text=pert,
                extra={"mech_class": str(r["mech_class"]), "sub_target": str(r["sub_target"])},
            )

    print("\n=== STAGE 5.1C: 12 Metabolic & Ketogenic CRISPR KDs on A549 (rpe1 context) ===")
    a549_lin = build_a549_linear_expr_map(runner)
    for g in METABOLIC_KDS:
        run_one(
            runner, done,
            run_id=f"S5_a549KD_{g}",
            stage="S5_Genetic",
            kind="crispr_a549",
            pert_name=g,
            context_id="A549_mean",
            dataset="rpe1",
            expr_map=a549_lin,
            pert_text=format_crispr_perturbation(g, runner.kg),
        )

    print("\n=== STAGE 5.2A: Cross-Lineage Cancer & Healthy Selectivity (K562, PC3, C4-2, Healthy Fibro) ===")
    pc3_df = pd.read_csv(S5_GEO / "GSE239688_PC3_baseline_profiles.csv")
    pc3_map = dict(zip(pc3_df["gene"], pc3_df["pc3_ctrl_mean"]))
    c42_df = pd.read_csv(S5_GEO / "GSE269208_C42_baseline_profiles.csv")
    c42_map = dict(zip(c42_df["gene"], c42_df["c42_ctrl_raw_mean"]))
    wt_df = pd.read_csv(DATA_DIR / "geo_oi" / "GSE163812_baseline_profiles.csv")
    wt_map = dict(zip(wt_df["gene"], wt_df["wt_fibroblast_raw_mean"]))

    core_drugs = ["Canagliflozin", "Empagliflozin", "Dapagliflozin", "Beta-Hydroxybutyrate", "Dichloroacetate", "Phenformin"]
    contexts = [
        ("K562", "k562", None, 0),
        ("PC3_Prostate", "tahoe", pc3_map, None),
        ("C42_Prostate", "tahoe", c42_map, None),
        ("WT_Fibro_Healthy", "tahoe", wt_map, None),
    ]
    for ctx_name, ds, emap, bidx in contexts:
        for nm in core_drugs:
            r = lib_idx.loc[nm]
            slug = "".join(c if c.isalnum() else "_" for c in nm)
            pert = format_drug_perturbation(nm, str(r["canonical_smiles"]), float(r["concentration_um"]))
            run_one(
                runner, done,
                run_id=f"S5_{ctx_name}_{slug}",
                stage="S5_CrossLineage",
                kind=f"ctx_{ctx_name}",
                pert_name=nm,
                context_id=ctx_name,
                dataset=ds,
                expr_map=emap,
                builtin_idx=bidx,
                pert_text=pert,
                extra={"mech_class": str(r["mech_class"]), "sub_target": str(r["sub_target"])},
            )

    print("\n=== STAGE 5.2B: 4 Ketogenic Combinations on A549 ===")
    combos = [
        ("Canagliflozin", "Beta-Hydroxybutyrate"),
        ("Canagliflozin", "Dichloroacetate"),
        ("Canagliflozin", "Rapamycin"),
        ("Beta-Hydroxybutyrate", "Dichloroacetate"),
    ]
    for a, b in combos:
        ra, rb = lib_idx.loc[a], lib_idx.loc[b]
        pa = format_drug_perturbation(a, str(ra["canonical_smiles"]), float(ra["concentration_um"]))
        pb = format_drug_perturbation(b, str(rb["canonical_smiles"]), float(rb["concentration_um"]))
        slug = "".join(c if c.isalnum() else "_" for c in f"{a}_{b}")
        run_one(
            runner, done,
            run_id=f"S5_combo_{slug}",
            stage="S5_Combos",
            kind="combo_a549",
            pert_name=f"{a} + {b}",
            context_id="A549_cell0",
            dataset="tahoe",
            builtin_idx=0,
            pert_text=format_combo_perturbation([pa, pb]),
        )


def summarize() -> None:
    if not S5_CKPT.exists():
        return
    recs, seen = [], set()
    with open(S5_CKPT, encoding="utf-8") as f:
        for l in f:
            if l.strip():
                r = json.loads(l)
                if r["run_id"] not in seen:
                    seen.add(r["run_id"])
                    recs.append(r)

    rows = []
    for r in recs:
        arr = load_cache_npz(S5_CACHE / f"{r['run_id']}.npz")
        genes = arr["genes"].tolist()
        res_vec = arr["residual_vec"].astype(np.float64)
        g2i = {g: i for i, g in enumerate(genes)}
        km = compute_keto_score(res_vec, g2i)
        rows.append({
            "run_id": r["run_id"],
            "stage": r["stage"],
            "kind": r["kind"],
            "pert_name": r["pert_name"],
            "context_id": r["context_id"],
            "dataset": r["dataset"],
            "mech_class": r.get("mech_class", ""),
            "sub_target": r.get("sub_target", ""),
            "n_up": r["n_up"],
            "n_down": r["n_down"],
            **{k: round(v, 5) for k, v in km.items()},
            "top_up": ", ".join(r["up_genes"][:6]),
            "top_dn": ", ".join(r["down_genes"][:6]),
        })
    df = pd.DataFrame(rows)
    df.to_csv(RES_DIR / "study5_all_runs.csv", index=False)
    print(f"\nSaved study5_all_runs.csv ({len(df)} runs).")
    print("\n=== STAGE 5.1A: A549 24-Compound Ketosis & Anti-Warburg Screen ===")
    print(df[df["kind"] == "drug_a549"][["pert_name", "mech_class", "keto_reprog_score", "Ketogenesis_FAO_Up", "AMPK_Arrest_Autophagy_Up", "Warburg_Glycolysis_Axis", "Anabolic_Lipid_mTOR_Axis"]].sort_values("keto_reprog_score", ascending=False).to_string(index=False))
    print("\n=== STAGE 5.1C: A549 Metabolic CRISPR Knockdowns ===")
    print(df[df["kind"] == "crispr_a549"][["pert_name", "keto_reprog_score", "Ketogenesis_FAO_Up", "AMPK_Arrest_Autophagy_Up", "Warburg_Glycolysis_Axis", "Anabolic_Lipid_mTOR_Axis"]].sort_values("keto_reprog_score", ascending=False).to_string(index=False))


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--stage", default="all", choices=["all", "summarize"])
    args = parser.parse_args()
    if args.stage == "summarize":
        summarize()
        return
    done = load_done()
    runner = CellGemmaLocalRunner()
    run_all_stages(runner, done)
    summarize()


if __name__ == "__main__":
    main()
