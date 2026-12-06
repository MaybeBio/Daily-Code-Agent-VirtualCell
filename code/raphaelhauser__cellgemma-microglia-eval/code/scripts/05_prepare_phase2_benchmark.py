"""Prepare Phase 2 wet-lab human microglia benchmarks (GSE255658 & GSE301269) and 72 inference tasks."""

from __future__ import annotations

import gzip
import json
import tarfile
from pathlib import Path
from typing import Dict, List

import numpy as np
import pandas as pd
from scipy import stats

from cellgemma_core import build_prompt, compute_mean_shift_baseline, wrap_gemma4_turn

ROOT = Path(__file__).resolve().parent.parent
RAW_WL = ROOT / "data" / "raw" / "wetlab"
ASSETS_DIR = ROOT / "data" / "cellgemma_assets"
PROC_DIR = ROOT / "data" / "processed"

DECODER_SCALES = {
    "tahoe": 1543.0,
    "k562": 12142.0,
    "parse": 10000.0,
}

CDDO_IM_SMILES = "CC1(CCC2(CCC3(C(C2C1)C(=O)C=C4C3(CCC5C4(C=C(C(=O)C5(C)C)C#N)C)C)C)C(=O)N6C=CN=C6)C"

EXP_A_PERTURBATIONS = [
    "STAT1_KD",
    "Baricitinib",
    "Minocycline",
    "Dexamethasone",
    "DMSO",
    "OR1A1_KD",
    "IFNA2",
    "CSF1R_KD",
]
AGED_STATES = ["Inflammatory_Microglia", "DAM_MHCII_Microglia", "Interferon_Microglia"]


def load_decoder_context() -> tuple[dict, dict]:
    """Load ordered gene lists and mean_delta_global dicts for tahoe, parse, k562."""
    with open(ASSETS_DIR / "controls_sample.json", encoding="utf-8") as f:
        controls_all = json.load(f)
    dec_genes = {}
    dec_md = {}
    for dec in DECODER_SCALES:
        with open(ASSETS_DIR / "decoders" / dec / "mean_delta_global.json", encoding="utf-8") as f:
            md = {k.upper(): float(v) for k, v in json.load(f).items()}
        dec_md[dec] = md
        if dec in controls_all:
            dec_genes[dec] = [g.upper() for g in controls_all[dec]["genes"]]
        else:
            dec_genes[dec] = list(md.keys())
    return dec_genes, dec_md


def normalize_to_decoder(expr_series: pd.Series, target_genes: List[str], target_sum: float) -> np.ndarray:
    """Library-size normalize counts/TPM series to target_sum and apply log1p."""
    vec = expr_series.reindex(target_genes, fill_value=0.0).to_numpy(dtype=np.float64)
    tot = vec.sum()
    if tot <= 0:
        raise ValueError("Zero total expression")
    return np.log1p(vec / tot * target_sum).astype(np.float32)


def process_gse255658() -> tuple[pd.Series, dict]:
    """Process GSE255658 iPSC-derived human microglia raw counts and ground-truth DE contrasts."""
    xlsx = RAW_WL / "GSE255658_processed_counts.xlsx"
    ann = pd.read_excel(xlsx, sheet_name="sample_annotations")
    raw = pd.read_excel(xlsx, sheet_name="raw_counts")

    raw["gene_upper"] = raw["gene_name"].astype(str).str.upper()
    sample_cols = ann["sample_id"].tolist()
    counts_df = raw.groupby("gene_upper")[sample_cols].sum()

    wt_veh = ann[(ann["genotype"] == "WT") & (ann["treatment"] == "vehicle")]["sample_id"].tolist()
    wt_ifn = ann[(ann["genotype"] == "WT") & (ann["treatment"] == "IFNy")]["sample_id"].tolist()
    ko_veh = ann[(ann["genotype"] == "PILRA knockout") & (ann["treatment"] == "vehicle")]["sample_id"].tolist()

    # Mean baseline raw counts for WT vehicle (n=5)
    wt_baseline_series = counts_df[wt_veh].mean(axis=1)

    # Log2(CPM + 1) for ground-truth DE contrasts
    mat = counts_df.to_numpy(dtype=np.float64)
    cpm = mat / np.maximum(mat.sum(axis=0, keepdims=True), 1.0) * 1e6
    log2cpm = np.log2(cpm + 1.0)
    log2_df = pd.DataFrame(log2cpm, index=counts_df.index, columns=counts_df.columns)

    def make_contrast(treat_cols: List[str], ctrl_cols: List[str], desc: str) -> dict:
        t_mat = log2_df[treat_cols].to_numpy()
        c_mat = log2_df[ctrl_cols].to_numpy()
        mean_expr = 0.5 * (t_mat.mean(axis=1) + c_mat.mean(axis=1))
        keep = mean_expr >= 2.0
        lfc = t_mat.mean(axis=1) - c_mat.mean(axis=1)
        t_stat, p_val = stats.ttest_rel(t_mat, c_mat, axis=1)  # paired across the 5 differentiation batches
        cdf = pd.DataFrame({
            "gene": log2_df.index,
            "log2fc": lfc,
            "t_stat": np.nan_to_num(t_stat, nan=0.0),
            "p_val": np.nan_to_num(p_val, nan=1.0),
            "mean_log2cpm": mean_expr,
        })
        cdf = cdf[keep].copy()
        up = cdf[cdf["log2fc"] > 0].sort_values(["t_stat", "log2fc"], ascending=False).head(100)
        dn = cdf[cdf["log2fc"] < 0].sort_values(["t_stat", "log2fc"], ascending=True).head(100)
        print(f"[GSE255658] {desc}: top up={up['gene'].tolist()[:6]}, top dn={dn['gene'].tolist()[:6]}")
        return {
            "description": desc,
            "n_treat": len(treat_cols),
            "n_ctrl": len(ctrl_cols),
            "top_up_100": up["gene"].tolist(),
            "top_down_100": dn["gene"].tolist(),
            "log2fc_map": {r["gene"]: round(float(r["log2fc"]), 4) for _, r in cdf.iterrows()},
        }

    gt = {
        "GSE255658_iMGL_IFNG": make_contrast(wt_ifn, wt_veh, "GSE255658 WT iPSC-Microglia + IFNg (1 ng/ml, 24h) vs Vehicle"),
        "GSE255658_iMGL_PILRA_KO": make_contrast(ko_veh, wt_veh, "GSE255658 PILRA-KO iPSC-Microglia vs WT Vehicle"),
    }
    return wt_baseline_series, gt


def process_gse301269() -> tuple[pd.Series, pd.Series, dict]:
    """Process GSE301269 HMC3 human microglia baselines (TPM) and DESeq2 ground truth."""
    ctrl_series_list = []
    ifn_series_list = []
    with tarfile.open(RAW_WL / "GSE301269_RAW.tar", "r") as tf:
        for m in tf.getmembers():
            if "IFNgroup_Gene_abundance_Control" in m.name or "IFNgroup_Gene_abundance_IFN" in m.name:
                if "IFNCD" in m.name:
                    continue
                with gzip.open(tf.extractfile(m), "rt") as gz:
                    df = pd.read_csv(gz, sep="\t")
                s = df.groupby(df["Gene Name"].astype(str).str.upper())["TPM"].sum()
                if "Control" in m.name:
                    ctrl_series_list.append(s)
                elif "IFN" in m.name:
                    ifn_series_list.append(s)

    ctrl_baseline = pd.concat(ctrl_series_list, axis=1).fillna(0.0).mean(axis=1)
    ifn_baseline = pd.concat(ifn_series_list, axis=1).fillna(0.0).mean(axis=1)

    def parse_deseq(fname: str, desc: str) -> dict:
        df = pd.read_csv(RAW_WL / fname, sep="\t")
        df["gene"] = df["GeneID"].astype(str).str.upper()
        lfc_col = "lof2(FC)" if "lof2(FC)" in df.columns else "log2(FC)"
        df = df.dropna(subset=["gene", lfc_col, "Wald-stats"]).drop_duplicates("gene")
        df = df[df["Base mean"] >= 20.0].copy()
        up = df[df[lfc_col] > 0].sort_values("Wald-stats", ascending=False).head(100)
        dn = df[df[lfc_col] < 0].sort_values("Wald-stats", ascending=True).head(100)
        print(f"[GSE301269] {desc}: top up={up['gene'].tolist()[:6]}, top dn={dn['gene'].tolist()[:6]}")
        return {
            "description": desc,
            "top_up_100": up["gene"].tolist(),
            "top_down_100": dn["gene"].tolist(),
            "log2fc_map": {r["gene"]: round(float(r[lfc_col]), 4) for _, r in df.iterrows()},
        }

    gt = {
        "GSE301269_HMC3_IFNG": parse_deseq("GSE301269_IFN_vs_Control.tabular.gz", "GSE301269 HMC3 Microglia + IFNg (0.3 ug/ml) vs DMSO Control"),
        "GSE301269_HMC3_CDDO_Im": parse_deseq("GSE301269_CDDO_vs_Control.tabular.gz", "GSE301269 HMC3 Microglia + CDDO-Im (30 nM) vs DMSO Control"),
        "GSE301269_HMC3_IFN_CDDO_Im": parse_deseq("GSE301269_IFNCDDO_vs_IFN.tabular.gz", "GSE301269 HMC3 Microglia + IFNg + CDDO-Im (30 nM) vs IFNg"),
    }
    return ctrl_baseline, ifn_baseline, gt


def main() -> None:
    dec_genes, dec_md = load_decoder_context()
    with open(PROC_DIR / "perturbations.json", encoding="utf-8") as f:
        perts = {p["id"]: p for p in json.load(f)}
    with open(ASSETS_DIR / "kg_sentences.json", encoding="utf-8") as f:
        kg_sentences = json.load(f)

    # 1. Process Wet-Lab Datasets
    wt_im_raw, gt_255 = process_gse255658()
    hmc3_ctrl_raw, hmc3_ifn_raw, gt_301 = process_gse301269()
    wetlab_gt = {**gt_255, **gt_301}
    with open(PROC_DIR / "wetlab_ground_truth.json", "w", encoding="utf-8") as f:
        json.dump(wetlab_gt, f)

    wetlab_baselines = {
        "GSE255658_WT_iMGL__parse": normalize_to_decoder(wt_im_raw, dec_genes["parse"], DECODER_SCALES["parse"]),
        "GSE255658_WT_iMGL__k562": normalize_to_decoder(wt_im_raw, dec_genes["k562"], DECODER_SCALES["k562"]),
        "GSE301269_HMC3_Ctrl__parse": normalize_to_decoder(hmc3_ctrl_raw, dec_genes["parse"], DECODER_SCALES["parse"]),
        "GSE301269_HMC3_Ctrl__tahoe": normalize_to_decoder(hmc3_ctrl_raw, dec_genes["tahoe"], DECODER_SCALES["tahoe"]),
        "GSE301269_HMC3_IFN__tahoe": normalize_to_decoder(hmc3_ifn_raw, dec_genes["tahoe"], DECODER_SCALES["tahoe"]),
    }
    np.savez_compressed(PROC_DIR / "wetlab_baselines.npz", **wetlab_baselines)

    # 2. Build 72 Phase 2 Prompts
    pb_npz = np.load(PROC_DIR / "microglia_pseudobulks.npz")
    tasks: List[dict] = []

    def add_task(
        run_id: str,
        experiment: str,
        pert_id: str,
        modality: str,
        decoder: str,
        cell_state: str,
        pert_text: str,
        ctrl_expr: np.ndarray,
        concentration: str,
        temperature: float,
        seed: int,
        contrast_key: str = "",
    ) -> None:
        genes = dec_genes[decoder]
        base = compute_mean_shift_baseline(genes, ctrl_expr, dec_md[decoder])
        prompt = build_prompt(pert_text, genes, ctrl_expr, base)
        wp = wrap_gemma4_turn(prompt)
        assert wp.startswith("<bos><|turn>user\n") and wp.endswith("<turn|>\n<|turn>model\n")
        assert wp.count("<bos>") == 1
        tasks.append(
            {
                "run_id": run_id,
                "experiment": experiment,
                "perturbation_id": pert_id,
                "modality": modality,
                "decoder": decoder,
                "cell_state": cell_state,
                "concentration": concentration,
                "masked_name": False,
                "temperature": temperature,
                "seed": seed,
                "contrast_key": contrast_key,
                "prompt": prompt,
                "wrapped_prompt": wp,
            }
        )

    # Experiment A1: Greedy (T=0.0) across 8 core perturbations x 3 Olah aged states = 24 tasks
    for state in AGED_STATES:
        for pid in EXP_A_PERTURBATIONS:
            p = perts[pid]
            dec = p["decoder"]
            ctrl_expr = pb_npz[f"{state}__{dec}"].astype(np.float32)
            conc = "1.0 uM" if p["modality"] == "small_molecule" else "NA"
            add_task(
                run_id=f"greedy__{state}__{pid}__T0",
                experiment="phase2_greedy",
                pert_id=pid,
                modality=p["modality"],
                decoder=dec,
                cell_state=state,
                pert_text=p["perturbation_text"],
                ctrl_expr=ctrl_expr,
                concentration=conc,
                temperature=0.0,
                seed=0,
            )

    # Experiment A2: Consensus extra replicates (T=0.7, seeds 102, 103, 104) on Inflammatory_Microglia = 24 tasks
    for pid in EXP_A_PERTURBATIONS:
        p = perts[pid]
        dec = p["decoder"]
        ctrl_expr = pb_npz[f"Inflammatory_Microglia__{dec}"].astype(np.float32)
        conc = "1.0 uM" if p["modality"] == "small_molecule" else "NA"
        for rep_idx in [2, 3, 4]:
            add_task(
                run_id=f"consensus__Inflammatory_Microglia__{pid}__rep{rep_idx}",
                experiment="phase2_consensus",
                pert_id=pid,
                modality=p["modality"],
                decoder=dec,
                cell_state="Inflammatory_Microglia",
                pert_text=p["perturbation_text"],
                ctrl_expr=ctrl_expr,
                concentration=conc,
                temperature=0.7,
                seed=100 + rep_idx,
            )

    # Experiment B: Wet-lab Ground-Truth Benchmark (5 real contrasts + 3 matched null controls) x 3 runs (1 greedy T=0 + 2 T=0.7) = 24 tasks
    pilra_text = f"Gene knockdown: {kg_sentences['PILRA'].strip()}"
    cddo_text = (
        "Drug name: CDDO-Im\n"
        f"Drug SMILES: {CDDO_IM_SMILES}\n"
        "Concentration: 0.03 uM"
    )
    wetlab_specs = [
        ("IFNG", "cytokine", "parse", "GSE255658_WT_iMGL", perts["IFNG"]["perturbation_text"], "NA", "GSE255658_iMGL_IFNG"),
        ("PILRA_KD", "crispri", "k562", "GSE255658_WT_iMGL", pilra_text, "NA", "GSE255658_iMGL_PILRA_KO"),
        ("OR1A1_KD", "crispri", "k562", "GSE255658_WT_iMGL", perts["OR1A1_KD"]["perturbation_text"], "NA", "NULL_GSE255658_PILRA_KO"),
        ("IFNG", "cytokine", "parse", "GSE301269_HMC3_Ctrl", perts["IFNG"]["perturbation_text"], "NA", "GSE301269_HMC3_IFNG"),
        ("CDDO-Im", "small_molecule", "tahoe", "GSE301269_HMC3_Ctrl", cddo_text, "0.03 uM", "GSE301269_HMC3_CDDO_Im"),
        ("DMSO", "small_molecule", "tahoe", "GSE301269_HMC3_Ctrl", perts["DMSO"]["perturbation_text"], "1.0 uM", "NULL_GSE301269_Ctrl"),
        ("CDDO-Im", "small_molecule", "tahoe", "GSE301269_HMC3_IFN", cddo_text, "0.03 uM", "GSE301269_HMC3_IFN_CDDO_Im"),
        ("DMSO", "small_molecule", "tahoe", "GSE301269_HMC3_IFN", perts["DMSO"]["perturbation_text"], "1.0 uM", "NULL_GSE301269_IFN"),
    ]
    for pid, mod, dec, state_key, ptext, conc, ckey in wetlab_specs:
        ctrl_expr = wetlab_baselines[f"{state_key}__{dec}"]
        for label, temp, seed in [("T0", 0.0, 0), ("rep0", 0.7, 500), ("rep1", 0.7, 501)]:
            add_task(
                run_id=f"wetlab__{ckey}__{pid}__{label}",
                experiment="phase2_wetlab",
                pert_id=pid,
                modality=mod,
                decoder=dec,
                cell_state=state_key,
                pert_text=ptext,
                ctrl_expr=ctrl_expr,
                concentration=conc,
                temperature=temp,
                seed=seed,
                contrast_key=ckey,
            )

    out_path = PROC_DIR / "phase2_tasks.jsonl"
    with open(out_path, "w", encoding="utf-8") as f:
        for t in tasks:
            f.write(json.dumps(t) + "\n")
    print(f"[done] Wrote {len(tasks)} Phase 2 tasks -> {out_path} ({out_path.stat().st_size / 1e6:.2f} MB)")


if __name__ == "__main__":
    main()
