"""Step 3: Local CellGemma Inference for Human Myelin Regeneration, Sterol-8,9 Axis,
OPC Maturation, Healthy CNS Selectivity, and Clemastine Pyroptosis Deconvolution.

76 local `google/cellgemma-e4b` inferences (bfloat16 MPS):
  - Stage 1A (24 runs): 24-compound screen on Human RRMS Patient iPSC-OPC (GSE330029)
  - Stage 1B (12 runs): 4 anchor drugs across SPMS_OPC, Demyel_Organoid (GSE297672), Ctrl_OPC
  - Stage 1C (12 runs): 12 Remyelination / Sterol / Pyroptosis CRISPR KDs on RRMS_OPC (rpe1)
  - Stage 2A (18 runs): 6 core agents across ATP_Myeloid (GSE268150, k562), Reactive_Astrocyte
                        (GSE298674, tahoe), + completing 6-context matrix for Miconazole & JNJ-47965567
  - Stage 2B (10 runs): 6 remyelination combos on RRMS_OPC + 4 pyroptosis-rescue combos on ATP_Myeloid
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from cache_utils import load_cache_npz
from cellgemma_engine import (
    CellGemmaLocalRunner,
    format_combo_perturbation,
    format_crispr_perturbation,
    format_drug_perturbation,
)

BASE = Path("/Users/garrettgloeb/.gemini/antigravity/scratch/cellgemma-myelin-regeneration")
DATA_DIR = BASE / "data"
GEO_DIR = DATA_DIR / "geo_processed"
RES_DIR = BASE / "results"
CACHE_DIR = RES_DIR / "myelin_lfc_cache"
CKPT = RES_DIR / "myelin_predictions.jsonl"

TARGET_SUMS = {"tahoe": 2200.0, "rpe1": 12800.0, "k562": 12800.0}

MYELIN_KDS = [
    "EBP", "CYP51A1", "LSS", "SREBF2",
    "CHRM1", "GPR17", "LINGO1", "ID2",
    "BMAL1", "SIRT2", "MYRF", "P2RX7",
]

MYELIN_MODULES = {
    "Sterol_89_Axis": [
        "EBP", "CYP51A1", "LSS", "DHCR24", "DHCR7", "MSMO1", "TM7SF2", "HMGCR", "HMGCS1", "SQLE", "FDFT1", "SREBF2", "INSIG1",
    ],
    "Myelin_Maturation": [
        "MBP", "PLP1", "MOG", "MAG", "CNP", "MOBP", "OPALIN", "MYRF", "OLIG2", "OLIG1", "SOX10", "NKX2-2", "UGT8", "FA2H", "GAL3ST1", "ENPP2",
    ],
    "OPC_Arrest_Brakes": [
        "PDGFRA", "CSPG4", "SOX2", "ID2", "ID4", "HES5", "GPR17", "LINGO1", "CTNNB1", "TCF7L2",
    ],
    "Pyroptosis_Inflammasome": [
        "NLRP3", "PYCARD", "CASP1", "GSDMD", "IL1B", "IL18", "P2RX7", "TLR4", "NFKB1", "CXCL8", "CCL2", "TNFAIP3",
    ],
    "Glial_Scar_Stress": [
        "SPP1", "CD44", "GFAP", "C3", "SERPINA3", "VIM", "HSPA5", "DDIT3", "ATF4",
    ],
    "Circadian_Sirtuin_OXPHOS": [
        "SIRT2", "PPARGC1A", "CLOCK", "PER1", "PER2", "MT-CO1", "MT-ND1", "MT-ND5", "NFE2L2", "HMOX1",
    ],
}


def compute_myelin_metrics(vec: np.ndarray, g2i: dict[str, int]) -> dict[str, float]:
    out: dict[str, float] = {}
    for m, gs in MYELIN_MODULES.items():
        idxs = [g2i[g] for g in gs if g in g2i]
        out[m] = float(vec[idxs].mean()) if idxs else 0.0
    out["Net_Remyel_Safety_Index"] = (
        out["Sterol_89_Axis"] + out["Myelin_Maturation"] - out["OPC_Arrest_Brakes"] - out["Pyroptosis_Inflammasome"] - 0.5 * out["Glial_Scar_Stress"]
    )
    return out


def load_done() -> dict[str, dict[str, Any]]:
    done: dict[str, dict[str, Any]] = {}
    if CKPT.exists():
        with open(CKPT, encoding="utf-8") as f:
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
    expr_map: dict[str, float],
    extra: dict[str, Any] | None = None,
) -> None:
    npz_path = CACHE_DIR / f"{run_id}.npz"
    if run_id in done and npz_path.exists():
        print(f"  [SKIP] {run_id}")
        return

    genes, ctrl_expr, baseline = runner.build_custom_control(dataset, expr_map, target_sum=TARGET_SUMS[dataset])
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
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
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
    with open(CKPT, "a", encoding="utf-8") as f:
        f.write(json.dumps(rec) + "\n")
    done[run_id] = rec
    gm = res["gen_meta"]
    print(
        f"  [DONE] {run_id:48s} | {gm['elapsed_s']:5.1f}s ({gm['tok_per_s']:.1f} tok/s) | "
        f"+{len(res['up_genes']):2d}/-{len(res['down_genes']):2d} | top+={res['up_genes'][:4]} top-={res['down_genes'][:4]}"
    )


def load_baselines() -> dict[str, dict[str, float]]:
    opc = pd.read_csv(GEO_DIR / "GSE330029_opc_baselines.csv")
    org = pd.read_csv(GEO_DIR / "GSE297672_organoid_baselines.csv")
    mye = pd.read_csv(GEO_DIR / "GSE268150_myeloid_baselines.csv")
    ast = pd.read_csv(GEO_DIR / "GSE298674_astro_remyel_de.csv")
    return {
        "RRMS_OPC": dict(zip(opc["gene"], opc["rrms_opc_cpm"])),
        "SPMS_OPC": dict(zip(opc["gene"], opc["spms_opc_cpm"])),
        "Ctrl_OPC": dict(zip(opc["gene"], opc["ctrl_opc_cpm"])),
        "Demyel_Organoid": dict(zip(org["gene"], org["org_demyel_tpm"])),
        "ATP_Myeloid": dict(zip(mye["gene"], mye["myeloid_atp_lin"])),
        "Reactive_Astrocyte": dict(zip(ast["gene"], ast["astro_shctrl_mean"])),
    }


def slugify(s: str) -> str:
    return "".join(c if c.isalnum() else "_" for c in s)


def run_all_stages(runner: CellGemmaLocalRunner, done: dict[str, dict[str, Any]]) -> None:
    lib = pd.read_csv(DATA_DIR / "myelin_drug_library.csv")
    lib_idx = lib.set_index("compound_name")
    baselines = load_baselines()

    print("\n=== STAGE 1A: 24-Compound Myelin Regeneration Screen on Human RRMS Patient OPC ===")
    for _, r in lib.iterrows():
        nm = str(r["compound_name"])
        pert = format_drug_perturbation(nm, str(r["canonical_smiles"]), float(r["concentration_um"]))
        run_one(
            runner, done,
            run_id=f"MR_RRMS_{slugify(nm)}",
            stage="Stage1A_Screen",
            kind="drug_rrms_opc",
            pert_name=nm,
            context_id="RRMS_OPC",
            dataset="tahoe",
            expr_map=baselines["RRMS_OPC"],
            pert_text=pert,
            extra={"mech_class": str(r["mech_class"]), "sub_target": str(r["sub_target"])},
        )

    print("\n=== STAGE 1B: Multi-Cohort Biological Replicates (4 Anchors x SPMS_OPC, Demyel_Organoid, Ctrl_OPC) ===")
    anchors4 = ["Clemastine", "Bazedoxifene", "TASIN-1", "Sobetirome"]
    for ctx_id in ["SPMS_OPC", "Demyel_Organoid", "Ctrl_OPC"]:
        for nm in anchors4:
            r = lib_idx.loc[nm]
            pert = format_drug_perturbation(nm, str(r["canonical_smiles"]), float(r["concentration_um"]))
            run_one(
                runner, done,
                run_id=f"MR_{ctx_id}_{slugify(nm)}",
                stage="Stage1B_NeuralCtx",
                kind=f"ctx_{ctx_id}",
                pert_name=nm,
                context_id=ctx_id,
                dataset="tahoe",
                expr_map=baselines[ctx_id],
                pert_text=pert,
                extra={"mech_class": str(r["mech_class"]), "sub_target": str(r["sub_target"])},
            )

    print("\n=== STAGE 1C: 12 Remyelination & Sterol CRISPR KDs on RRMS_OPC (rpe1 context) ===")
    for g in MYELIN_KDS:
        run_one(
            runner, done,
            run_id=f"MR_RRMS_KD_{g}",
            stage="Stage1C_Genetic",
            kind="crispr_rrms_opc",
            pert_name=g,
            context_id="RRMS_OPC",
            dataset="rpe1",
            expr_map=baselines["RRMS_OPC"],
            pert_text=format_crispr_perturbation(g, runner.kg),
        )

    print("\n=== STAGE 2A: Cross-Lineage Innate Pyroptosis (ATP_Myeloid), Astrocytes, & 6-Core Matrix Completion ===")
    core6 = ["Clemastine", "Bazedoxifene", "TASIN-1", "Sobetirome", "Miconazole", "JNJ-47965567"]
    for nm in core6:
        r = lib_idx.loc[nm]
        pert = format_drug_perturbation(nm, str(r["canonical_smiles"]), float(r["concentration_um"]))
        for ctx_id, ds in [("ATP_Myeloid", "k562"), ("Reactive_Astrocyte", "tahoe")]:
            run_one(
                runner, done,
                run_id=f"MR_{ctx_id}_{slugify(nm)}",
                stage="Stage2A_SafetyCtx",
                kind=f"ctx_{ctx_id}",
                pert_name=nm,
                context_id=ctx_id,
                dataset=ds,
                expr_map=baselines[ctx_id],
                pert_text=pert,
                extra={"mech_class": str(r["mech_class"]), "sub_target": str(r["sub_target"])},
            )
    for nm in ["Miconazole", "JNJ-47965567"]:
        r = lib_idx.loc[nm]
        pert = format_drug_perturbation(nm, str(r["canonical_smiles"]), float(r["concentration_um"]))
        for ctx_id in ["SPMS_OPC", "Demyel_Organoid", "Ctrl_OPC"]:
            run_one(
                runner, done,
                run_id=f"MR_{ctx_id}_{slugify(nm)}",
                stage="Stage2A_NeuralComplete",
                kind=f"ctx_{ctx_id}",
                pert_name=nm,
                context_id=ctx_id,
                dataset="tahoe",
                expr_map=baselines[ctx_id],
                pert_text=pert,
                extra={"mech_class": str(r["mech_class"]), "sub_target": str(r["sub_target"])},
            )

    print("\n=== STAGE 2B: Remyelination Synergy (RRMS_OPC) & Pyroptosis Rescue (ATP_Myeloid) Combos ===")
    combos = [
        ("RRMS_OPC", "tahoe", "Clemastine", "JNJ-47965567"),
        ("RRMS_OPC", "tahoe", "Clemastine", "MCC950"),
        ("RRMS_OPC", "tahoe", "Clemastine", "Dimethyl fumarate"),
        ("RRMS_OPC", "tahoe", "Bazedoxifene", "Sobetirome"),
        ("RRMS_OPC", "tahoe", "TASIN-1", "Sobetirome"),
        ("RRMS_OPC", "tahoe", "Metformin", "Clemastine"),
        ("ATP_Myeloid", "k562", "Clemastine", "JNJ-47965567"),
        ("ATP_Myeloid", "k562", "Clemastine", "MCC950"),
        ("ATP_Myeloid", "k562", "Clemastine", "Dimethyl fumarate"),
        ("ATP_Myeloid", "k562", "Bazedoxifene", "JNJ-47965567"),
    ]
    for ctx_id, ds, a, b in combos:
        ra, rb = lib_idx.loc[a], lib_idx.loc[b]
        pa = format_drug_perturbation(a, str(ra["canonical_smiles"]), float(ra["concentration_um"]))
        pb = format_drug_perturbation(b, str(rb["canonical_smiles"]), float(rb["concentration_um"]))
        run_one(
            runner, done,
            run_id=f"MR_combo_{ctx_id}_{slugify(a)}_{slugify(b)}",
            stage="Stage2B_Combos",
            kind=f"combo_{ctx_id}",
            pert_name=f"{a} + {b}",
            context_id=ctx_id,
            dataset=ds,
            expr_map=baselines[ctx_id],
            pert_text=format_combo_perturbation([pa, pb]),
        )


def summarize() -> None:
    if not CKPT.exists():
        return
    recs, seen = [], set()
    with open(CKPT, encoding="utf-8") as f:
        for l in f:
            if l.strip():
                r = json.loads(l)
                if r["run_id"] not in seen:
                    seen.add(r["run_id"])
                    recs.append(r)

    rows = []
    for r in recs:
        arr = load_cache_npz(CACHE_DIR / f"{r['run_id']}.npz")
        genes = arr["genes"].tolist()
        res_vec = arr["residual_vec"].astype(np.float64)
        g2i = {g.upper(): i for i, g in enumerate(genes)}
        mm = compute_myelin_metrics(res_vec, g2i)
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
            **{k: round(v, 5) for k, v in mm.items()},
            "top_up": ", ".join(r["up_genes"][:6]),
            "top_dn": ", ".join(r["down_genes"][:6]),
        })
    df = pd.DataFrame(rows)
    df.to_csv(RES_DIR / "myelin_all_runs.csv", index=False)
    print(f"\nSaved myelin_all_runs.csv ({len(df)} runs).")
    print(df[df["kind"] == "drug_rrms_opc"][["pert_name", "mech_class", "Sterol_89_Axis", "Myelin_Maturation", "OPC_Arrest_Brakes", "Pyroptosis_Inflammasome", "Net_Remyel_Safety_Index"]].sort_values("Net_Remyel_Safety_Index", ascending=False).to_string(index=False))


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
