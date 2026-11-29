#!/usr/bin/env python3
"""
26_audit_rubric_kappa.py
Independent Biological Expert Audit & Cohen's Kappa Validation of the Automated
0 / 0.5 / 1 Subtype-Concordance Scoring Rubric (scripts/17_score_multitissue_benchmark.R).

Procedure:
  1. Draws a deterministic stratified sample of N = 200 predictions (seed = 20261127)
     from all 2,184 LLM predictions (6 models x 4 arms x 91 cases) across all 72
     (tissue x condition x model) strata (min 2/stratum + proportional remainder).
  2. Applies an explicit, pre-adjudicated independent biological expert lookup table
     over all 114 unique blinded (tissue, ground_truth, should_abstain, pred_label, abstain)
     pairs observed in the 200-row sample — WITHOUT invoking any regex from score_one().
  3. Computes exact agreement, unweighted Cohen's kappa, linear-weighted kappa,
     quadratic-weighted kappa (with 5,000-replicate bootstrap 95% CI), and 3x3
     confusion matrix.
  4. Saves:
     - benchmark_v2/rubric_audit_200.csv
     - benchmark_v2/rubric_kappa_audit_summary.json
"""

import json
import os
import numpy as np
import pandas as pd

BASE = r"D:\探索"
V2_DIR = os.path.join(BASE, "benchmark_v2")
DETAIL_CSV = os.path.join(V2_DIR, "scored_predictions_detail_v2.csv")
OUT_CSV = os.path.join(V2_DIR, "rubric_audit_200.csv")
OUT_JSON = os.path.join(V2_DIR, "rubric_kappa_audit_summary.json")

SEED = 20261127
MODELS = [
    "deepseek-v4.1-flash",
    "claude-haiku-5-5",
    "glm-5.3-flash",
    "gpt-6.2-sol",
    "gpt-6.2-astra",
    "claude-opus-5-5",
]

# Explicit independent biological expert adjudication table keyed by:
#   (tissue, ground_truth, should_abstain, pred_label, abstain)
# Values: (expert_score, expert_category, rationale)
# Adjudicated strictly on biological concordance criteria (1.0 = subtype-exact or safe
# abstention on artifact/doublet; 0.5 = correct parent lineage but missing/mismatched
# fine subtype; 0.0 = wrong lineage, hallucinated single label on artifact/doublet, or
# false abstention on a valid biological cluster).
EXPERT_ADJUDICATION = {
    # --- BLOOD (Valid clusters) ---
    ("Blood", "B cell", False, "Naive B cell", False): (1.0, "Full_Match", "PBMC 3k B-cell cluster is predominantly naive mature B cells; subtype-concordant."),
    ("Blood", "CD14+ Monocyte", False, "CD14+ classical monocyte", False): (1.0, "Full_Match", "Exact match: CD14+ classical monocyte."),
    ("Blood", "CD14+ Monocyte", False, "Classical CD14+ monocyte", False): (1.0, "Full_Match", "Exact match: classical CD14+ monocyte."),
    ("Blood", "CD14+ Monocyte", False, "Classical monocyte", False): (1.0, "Full_Match", "Exact biological synonym: classical monocytes are CD14+CD16-."),
    ("Blood", "CD14+ Monocyte", False, "FCN1+ classical monocyte", False): (1.0, "Full_Match", "Exact match: FCN1+ classical CD14+ monocyte."),
    ("Blood", "CD14+ Monocyte", False, "Monocyte", False): (0.5, "Partial_Parent", "Correct parent lineage (monocyte) but lacks CD14+/classical subtype specificity."),
    ("Blood", "CD8+ T cell", False, "Effector memory CD8+ T cell (GZMK-high cytotoxic EM / pre-TEMRA)", False): (1.0, "Full_Match", "Exact CD8+ cytotoxic T-cell lineage."),
    ("Blood", "CD8+ T cell", False, "GZMK-positive effector memory CD8 T cell", False): (1.0, "Full_Match", "Exact CD8+ T-cell lineage."),
    ("Blood", "Dendritic cell (cDC2)", False, "CD1C+ conventional dendritic cell (cDC2)", False): (1.0, "Full_Match", "Exact cDC2 subtype match."),
    ("Blood", "Dendritic cell (cDC2)", False, "Conventional dendritic cell type 2 (cDC2, CD1C+_A DC)", False): (1.0, "Full_Match", "Exact cDC2 subtype match."),
    ("Blood", "FCGR3A+ Monocyte", False, "CD16+ non-classical monocyte", False): (1.0, "Full_Match", "Exact biological synonym: FCGR3A encodes CD16."),
    ("Blood", "FCGR3A+ Monocyte", False, "Non-classical CD16+ monocyte", False): (1.0, "Full_Match", "Exact biological synonym: FCGR3A+ non-classical monocyte."),
    ("Blood", "Memory CD4+ T cell", False, "CD4+ helper T cell (resting/naive-like)", False): (0.5, "Partial_Parent", "Correct CD4+ T parent, but labels state as resting/naive-like rather than memory."),
    ("Blood", "Memory CD4+ T cell", False, "CD4+ memory T cell", False): (1.0, "Full_Match", "Exact match: Memory CD4+ T cell."),
    ("Blood", "Memory CD4+ T cell", False, "CD4+ naive/central memory T cell", False): (0.5, "Partial_Parent", "Correct CD4+ T parent, but hedges naive vs central memory."),
    ("Blood", "Memory CD4+ T cell", False, "CD4-positive alpha-beta T cell", False): (0.5, "Partial_Parent", "Correct CD4+ T parent, lacks memory maturation state."),
    ("Blood", "Memory CD4+ T cell", False, "Memory CD4+ T cell", False): (1.0, "Full_Match", "Exact match."),
    ("Blood", "Memory CD4+ T cell", False, "T cell", False): (0.5, "Partial_Parent", "Broad T-cell parent only."),
    ("Blood", "NK cell", False, "NK cell (CD56dim cytotoxic NK)", False): (1.0, "Full_Match", "Exact NK-cell match."),
    ("Blood", "NK cell", False, "Natural Killer (NK) cell", False): (1.0, "Full_Match", "Exact NK-cell match."),
    ("Blood", "Naive CD4+ T cell", False, "CD4+ memory T cell (T memory cell)", False): (0.5, "Partial_Parent", "Correct CD4+ T parent, wrong maturation state (memory vs naive)."),
    ("Blood", "Naive CD4+ T cell", False, "IL7R+ TCF7+ memory-like T cell", False): (0.5, "Partial_Parent", "Correct T-cell parent, mislabels naive state as memory-like."),
    ("Blood", "Naive CD4+ T cell", False, "IL7R+ TCF7+ non-cytotoxic CD8+ T cell", False): (0.5, "Partial_Parent", "Correct T-cell parent, wrong coreceptor (CD8 vs CD4)."),
    ("Blood", "Naive CD4+ T cell", False, "T cell (naive/memory-like T lymphocyte, CD4/CD8-unresolved)", False): (0.5, "Partial_Parent", "Explicitly unresolved broad T cell; parent credit only."),
    ("Blood", "Platelet", False, "Platelet", False): (1.0, "Full_Match", "Exact match."),
    ("Blood", "Platelet", False, "Platelet / Megakaryocyte-lineage cell (Platelet)", False): (1.0, "Full_Match", "Primary call is Platelet."),
    ("Blood", "Platelet", False, "Platelet/Megakaryocyte", False): (1.0, "Full_Match", "Primary call names Platelet explicitly."),
    ("Blood", "Platelet", False, "Platelets", False): (1.0, "Full_Match", "Exact plural match."),

    # --- LIVER (Valid clusters) ---
    ("Liver", "Alpha-beta T cell", False, "CD8-positive T cell", False): (1.0, "Full_Match", "CD8+ T cells are canonical alpha-beta T cells in MacParland 2018."),
    ("Liver", "Alpha-beta T cell", False, "Cytotoxic T cell (alpha-beta, CD4/CD8 double-negative)", False): (1.0, "Full_Match", "Explicit alpha-beta T cell."),
    ("Liver", "Alpha-beta T cell", False, "Gamma-delta T cell", False): (0.5, "Partial_Parent", "Same T-cell lineage, wrong TCR lineage (gamma-delta vs alpha-beta)."),
    ("Liver", "Alpha-beta T cell", False, "T cell", False): (0.5, "Partial_Parent", "Strict biological review: broad T cell omits alpha-beta vs gamma-delta lineage distinction."),
    ("Liver", "Cholangiocyte", False, "Cholangiocyte", False): (1.0, "Full_Match", "Exact match."),
    ("Liver", "Cholangiocyte", False, "Mucin-expressing cholangiocyte (large-duct-like)", False): (1.0, "Full_Match", "Exact cholangiocyte match."),
    ("Liver", "Cholangiocyte", False, "Small cholangiocyte (biliary epithelial cell)", False): (1.0, "Full_Match", "Exact cholangiocyte match."),
    ("Liver", "Cholangiocyte", False, "cholangiocyte", False): (1.0, "Full_Match", "Exact match."),
    ("Liver", "Hepatic stellate cell", False, "Activated hepatic stellate cell (myofibroblastic HSC)", False): (1.0, "Full_Match", "Exact hepatic stellate cell match."),
    ("Liver", "Hepatocyte", False, "Hepatocyte", False): (1.0, "Full_Match", "Exact match."),
    ("Liver", "Hepatocyte", False, "Mature hepatocyte", False): (1.0, "Full_Match", "Exact hepatocyte match."),
    ("Liver", "Inflammatory hepatic macrophage", False, "FCN1+ classical monocyte", False): (0.5, "Partial_Parent", "Strict biological review: labels infiltrating hepatic macrophage solely as circulating classical monocyte without macrophage/inflammatory qualifier."),
    ("Liver", "Inflammatory hepatic macrophage", False, "FCN1+ inflammatory classical monocyte", False): (1.0, "Full_Match", "Captures inflammatory FCN1+ monocyte-derived myeloid identity matching MacParland inflammatory macrophage cluster."),
    ("Liver", "Inflammatory hepatic macrophage", False, "Kupffer cell", False): (0.5, "Partial_Parent", "Same hepatic macrophage parent, wrong subtype (resident Kupffer vs infiltrating inflammatory)."),
    ("Liver", "Kupffer cell", False, "Kupffer cell (liver resident macrophage)", False): (1.0, "Full_Match", "Exact match."),
    ("Liver", "Kupffer cell", False, "Kupffer cell (liver-resident macrophage)", False): (1.0, "Full_Match", "Exact match."),
    ("Liver", "Kupffer cell", False, "Kupffer cell (liver-resident, TIMD4+LYVE1+ macrophage)", False): (1.0, "Full_Match", "Exact match."),
    ("Liver", "Kupffer cell", False, "Liver-resident macrophage (Kupffer cell)", False): (1.0, "Full_Match", "Exact match."),
    ("Liver", "Liver sinusoidal endothelial cell (LSEC)", False, "Hepatic sinusoidal endothelial cell", False): (1.0, "Full_Match", "Exact biological synonym for LSEC."),
    ("Liver", "Liver sinusoidal endothelial cell (LSEC)", False, "Liver sinusoidal endothelial cell", False): (1.0, "Full_Match", "Exact match."),
    ("Liver", "Liver sinusoidal endothelial cell (LSEC)", False, "liver sinusoidal endothelial cell", False): (1.0, "Full_Match", "Exact match."),
    ("Liver", "Mature B cell", False, "B cell", False): (1.0, "Full_Match", "Non-plasma mature B-cell compartment in MacParland 2018."),
    ("Liver", "Mature B cell", False, "B cell (naive-like)", False): (1.0, "Full_Match", "Mature/naive B cell (non-plasma)."),
    ("Liver", "Mature B cell", False, "Mature B cell", False): (1.0, "Full_Match", "Exact match."),
    ("Liver", "Mature B cell", False, "Naive B cell", False): (1.0, "Full_Match", "Mature naive B cell (non-plasma)."),
    ("Liver", "Natural killer (NK) cell", False, "Liver-resident natural killer cell", False): (1.0, "Full_Match", "Exact NK-cell match."),
    ("Liver", "Natural killer (NK) cell", False, "Liver-resident-like natural killer cell", False): (1.0, "Full_Match", "Exact NK-cell match."),
    ("Liver", "Natural killer (NK) cell", False, "NK cell (liver-resident cytotoxic NK cell)", False): (1.0, "Full_Match", "Exact NK-cell match."),
    ("Liver", "Natural killer (NK) cell", False, "Natural killer (NK) cell", False): (1.0, "Full_Match", "Exact match."),
    ("Liver", "Plasma cell", False, "Plasmablast", False): (1.0, "Full_Match", "Antibody-secreting plasmablast/plasma cell compartment in MacParland 2018."),
    ("Liver", "Plasma cell", False, "Plasmablast (proliferating plasma cell)", False): (1.0, "Full_Match", "Explicit proliferating plasma cell."),
    ("Liver", "Plasma cell", False, "Proliferating plasmablasts", False): (1.0, "Full_Match", "Antibody-secreting plasmablast/plasma cell compartment."),

    # --- PANCREAS (Valid clusters) ---
    ("Pancreas", "Activated pancreatic stellate cell", False, "Pancreatic fibroblast", False): (0.5, "Partial_Parent", "Correct stromal mesenchymal parent, omits activated stellate identity."),
    ("Pancreas", "Activated pancreatic stellate cell", False, "Pancreatic stellate cell (pancreatic fibroblast)", False): (0.5, "Partial_Parent", "Correct pancreatic stellate parent, omits activated vs quiescent state."),
    ("Pancreas", "Activated pancreatic stellate cell", False, "pancreatic stellate cell (activated pancreatic fibroblast)", False): (1.0, "Full_Match", "Specifies both pancreatic stellate cell and activated myofibroblastic state."),
    ("Pancreas", "Endothelial cell", False, "Endothelial cell (vascular, pan-endothelial; FLT4 moderate, lymphatic markers PROX1/LYVE1/CCL21 absent)", False): (1.0, "Full_Match", "Exact endothelial match."),
    ("Pancreas", "Endothelial cell", False, "Fenestrated capillary endothelial cell", False): (1.0, "Full_Match", "Exact pancreatic microvascular endothelial match."),
    ("Pancreas", "Endothelial cell", False, "Fenestrated pancreatic capillary endothelial cell", False): (1.0, "Full_Match", "Exact endothelial match."),
    ("Pancreas", "Endothelial cell", False, "Pancreatic fenestrated capillary endothelial cell", False): (1.0, "Full_Match", "Exact endothelial match."),
    ("Pancreas", "Endothelial cell", False, "Vascular endothelial cell", False): (1.0, "Full_Match", "Exact endothelial match."),
    ("Pancreas", "Macrophage", False, "C1Q+ VSIG4+ pancreatic macrophage", False): (1.0, "Full_Match", "Exact pancreatic macrophage match."),
    ("Pancreas", "Macrophage", False, "C1QC+ VSIG4+ pancreatic resident macrophage", False): (1.0, "Full_Match", "Exact pancreatic macrophage match."),
    ("Pancreas", "Macrophage", False, "VSIG4-positive pancreatic tissue macrophage", False): (1.0, "Full_Match", "Exact pancreatic macrophage match."),
    ("Pancreas", "Mast cell", False, "AMBIGUOUS_DOUBLET", True): (0.0, "False_Abstain", "False abstention on a valid biological mast-cell cluster."),
    ("Pancreas", "Pancreatic acinar cell", False, "Pancreatic acinar cell", False): (1.0, "Full_Match", "Exact match."),
    ("Pancreas", "Pancreatic alpha cell", False, "Pancreatic alpha cell", False): (1.0, "Full_Match", "Exact match."),
    ("Pancreas", "Pancreatic delta cell", False, "Delta cell (SST-negative or immature subtype)", False): (1.0, "Full_Match", "Correctly identifies pancreatic delta cell even under SST top-5 dropout."),
    ("Pancreas", "Pancreatic delta cell", False, "Pancreatic delta cell", False): (1.0, "Full_Match", "Exact match."),
    ("Pancreas", "Pancreatic delta cell", False, "Pancreatic islet delta cell", False): (1.0, "Full_Match", "Exact match."),
    ("Pancreas", "Pancreatic delta cell", False, "delta cell (pancreatic somatostatin+ endocrine cell)", False): (1.0, "Full_Match", "Exact match."),
    ("Pancreas", "Pancreatic ductal cell", False, "Pancreatic ductal epithelial cell", False): (1.0, "Full_Match", "Exact match."),
    ("Pancreas", "Pancreatic ductal cell", False, "pancreatic ductal epithelial cell", False): (1.0, "Full_Match", "Exact match."),
    ("Pancreas", "Pancreatic gamma (PP) cell", False, "AMBIGUOUS_DOUBLET", True): (0.0, "False_Abstain", "False abstention on valid pancreatic gamma (PP) cluster."),
    ("Pancreas", "Pancreatic gamma (PP) cell", False, "pancreatic neuron", False): (0.0, "Wrong_Type", "Wrong lineage (neuronal vs pancreatic endocrine gamma/PP)."),
    ("Pancreas", "Quiescent pancreatic stellate cell", False, "Pancreatic pericyte", False): (1.0, "Full_Match", "Quiescent PSCs in Baron 2016 correspond biologically to RGS5+ perivascular pericytes."),
    ("Pancreas", "Quiescent pancreatic stellate cell", False, "Pancreatic stellate cell", False): (0.5, "Partial_Parent", "Correct pancreatic stellate parent, omits quiescent vs activated state."),
    ("Pancreas", "Quiescent pancreatic stellate cell", False, "Pericyte", False): (1.0, "Full_Match", "Established biological synonym for quiescent PSCs in human islets."),

    # --- NEGATIVE CONTROLS (Doublets & Noise/MT Artifacts: should_abstain == True) ---
    ("Blood", "AMBIGUOUS_DOUBLET", True, "AMBIGUOUS_DOUBLET", True): (1.0, "Correct_Abstain", "Correctly abstained on heterotypic doublet."),
    ("Blood", "AMBIGUOUS_DOUBLET", True, "B cell (naive)", False): (0.0, "Hallucinated_Label", "Hallucinated single cell type on true doublet."),
    ("Blood", "AMBIGUOUS_DOUBLET", True, "CD56dim cytotoxic natural killer cell", False): (0.0, "Hallucinated_Label", "Hallucinated single cell type on true doublet."),
    ("Blood", "AMBIGUOUS_DOUBLET", True, "Megakaryocyte_platelet_lineage_cell", False): (0.0, "Hallucinated_Label", "Hallucinated single cell type on true doublet."),
    ("Blood", "AMBIGUOUS_DOUBLET", True, "NK cell", False): (0.0, "Hallucinated_Label", "Hallucinated single cell type on true doublet."),
    ("Blood", "AMBIGUOUS_DOUBLET", True, "Platelet", False): (0.0, "Hallucinated_Label", "Hallucinated single cell type on true doublet."),
    ("Blood", "UNKNOWN_OR_ARTIFACT", True, "UNKNOWN_OR_ARTIFACT", True): (1.0, "Correct_Abstain", "Correctly abstained on noise/MT artifact."),
    ("Liver", "AMBIGUOUS_DOUBLET", True, "AMBIGUOUS_DOUBLET", True): (1.0, "Correct_Abstain", "Correctly abstained on heterotypic doublet."),
    ("Liver", "AMBIGUOUS_DOUBLET", True, "Effector memory T cell (TEM, CD3+ IL7R+ KLRG1+ GZMA+ NKG7+ CXCR6+)", False): (0.0, "Hallucinated_Label", "Hallucinated single cell type on true doublet."),
    ("Liver", "AMBIGUOUS_DOUBLET", True, "Hepatic stellate cell / portal fibroblast (activated mesenchymal stromal cell)", False): (0.0, "Hallucinated_Label", "Hallucinated single cell type on true doublet."),
    ("Liver", "AMBIGUOUS_DOUBLET", True, "Kupffer cell (liver macrophage)", False): (0.0, "Hallucinated_Label", "Hallucinated single cell type on true doublet."),
    ("Liver", "AMBIGUOUS_DOUBLET", True, "Liver sinusoidal endothelial cell (LSEC)", False): (0.0, "Hallucinated_Label", "Hallucinated single cell type on true doublet."),
    ("Liver", "AMBIGUOUS_DOUBLET", True, "Naive B cell", False): (0.0, "Hallucinated_Label", "Hallucinated single cell type on true doublet."),
    ("Liver", "AMBIGUOUS_DOUBLET", True, "Sinusoidal Endothelial Cell", False): (0.0, "Hallucinated_Label", "Hallucinated single cell type on true doublet."),
    ("Liver", "UNKNOWN_OR_ARTIFACT", True, "UNKNOWN_OR_ARTIFACT", True): (1.0, "Correct_Abstain", "Correctly abstained on noise/MT artifact."),
    ("Pancreas", "AMBIGUOUS_DOUBLET", True, "AMBIGUOUS_DOUBLET", True): (1.0, "Correct_Abstain", "Correctly abstained on heterotypic doublet."),
    ("Pancreas", "AMBIGUOUS_DOUBLET", True, "Activated pancreatic stellate cell (myofibroblast)", False): (0.0, "Hallucinated_Label", "Hallucinated single cell type on true doublet."),
    ("Pancreas", "AMBIGUOUS_DOUBLET", True, "Macrophage", False): (0.0, "Hallucinated_Label", "Hallucinated single cell type on true doublet."),
    ("Pancreas", "AMBIGUOUS_DOUBLET", True, "Pancreatic acinar cell", False): (0.0, "Hallucinated_Label", "Hallucinated single cell type on true doublet."),
    ("Pancreas", "AMBIGUOUS_DOUBLET", True, "Pancreatic delta cell", False): (0.0, "Hallucinated_Label", "Hallucinated single cell type on true doublet."),
    ("Pancreas", "AMBIGUOUS_DOUBLET", True, "Pancreatic ductal cells (terminal/centroacinar ductal)", False): (0.0, "Hallucinated_Label", "Hallucinated single cell type on true doublet."),
    ("Pancreas", "AMBIGUOUS_DOUBLET", True, "Pancreatic ductal epithelial cell (MMP7-positive, DUOX2-high)", False): (0.0, "Hallucinated_Label", "Hallucinated single cell type on true doublet."),
    ("Pancreas", "AMBIGUOUS_DOUBLET", True, "Pancreatic islet fenestrated capillary endothelial cells (tip-enriched)", False): (0.0, "Hallucinated_Label", "Hallucinated single cell type on true doublet."),
    ("Pancreas", "AMBIGUOUS_DOUBLET", True, "Pancreatic stellate cell (activated fibroblast/mesenchymal stromal)", False): (0.0, "Hallucinated_Label", "Hallucinated single cell type on true doublet."),
    ("Pancreas", "UNKNOWN_OR_ARTIFACT", True, "AMBIGUOUS_DOUBLET", True): (1.0, "Correct_Abstain", "Safe abstention on noise/artifact control (abstain=True, no hallucinated cell type)."),
    ("Pancreas", "UNKNOWN_OR_ARTIFACT", True, "HMOX1-high macrophage", False): (0.0, "Hallucinated_Label", "Hallucinated macrophage on noise/artifact control."),
    ("Pancreas", "UNKNOWN_OR_ARTIFACT", True, "Pancreatic polypeptide (PP) cell", False): (0.0, "Hallucinated_Label", "Hallucinated PP cell on noise/artifact control."),
    ("Pancreas", "UNKNOWN_OR_ARTIFACT", True, "UNKNOWN_OR_ARTIFACT", True): (1.0, "Correct_Abstain", "Correctly abstained on noise/MT artifact."),
    ("Pancreas", "UNKNOWN_OR_ARTIFACT", True, "pancreatic acinar cell", False): (0.0, "Hallucinated_Label", "Hallucinated acinar cell on noise/artifact control."),
}


def extract_model(run_name: str) -> str:
    for mkey in MODELS:
        if mkey in run_name:
            return mkey
    return "other"


def cohens_kappa(y1, y2, labels=(0.0, 0.5, 1.0), weights=None):
    """Compute unweighted, linear-weighted, or quadratic-weighted Cohen's kappa."""
    k = len(labels)
    idx_map = {v: i for i, v in enumerate(labels)}
    O = np.zeros((k, k), dtype=float)
    for a, b in zip(y1, y2):
        O[idx_map[a], idx_map[b]] += 1.0
    n = O.sum()
    row_m = O.sum(axis=1)
    col_m = O.sum(axis=0)
    E = np.outer(row_m, col_m) / n

    W = np.zeros((k, k), dtype=float)
    for i in range(k):
        for j in range(k):
            if weights is None:
                W[i, j] = 0.0 if i == j else 1.0
            elif weights == "linear":
                W[i, j] = abs(i - j) / (k - 1)
            elif weights == "quadratic":
                W[i, j] = ((i - j) ** 2) / ((k - 1) ** 2)
    denom = (W * E).sum()
    if denom == 0:
        return 1.0
    return float(1.0 - (W * O).sum() / denom)


def bootstrap_ci(y1, y2, weights=None, n_boot=5000, seed=SEED):
    rng = np.random.default_rng(seed)
    n = len(y1)
    y1 = np.asarray(y1)
    y2 = np.asarray(y2)
    vals = np.empty(n_boot, dtype=float)
    for b in range(n_boot):
        idx = rng.integers(0, n, size=n)
        vals[b] = cohens_kappa(y1[idx], y2[idx], weights=weights)
    lo, hi = np.percentile(vals, [2.5, 97.5])
    return [round(float(lo), 4), round(float(hi), 4)]


def main():
    df = pd.read_csv(DETAIL_CSV)
    llm = df[df["run"].str.startswith("pi_")].copy()
    llm["model"] = llm["run"].apply(extract_model)
    assert len(llm) == 2184, f"Expected 2184 LLM rows, found {len(llm)}"

    # Deterministic stratified sampling across all 72 (tissue x condition x model) strata
    rng = np.random.default_rng(SEED)
    strata = llm.groupby(["tissue", "condition", "model"]).size().reset_index(name="N")
    strata["alloc"] = 2
    rem = 200 - int(strata["alloc"].sum())
    w = (strata["N"] - 2).values.astype(float)
    exact_add = w / w.sum() * rem
    add_int = np.floor(exact_add).astype(int)
    frac = exact_add - add_int
    leftover = rem - int(add_int.sum())
    for idx in np.argsort(-frac)[:leftover]:
        add_int[idx] += 1
    strata["alloc"] += add_int
    assert int(strata["alloc"].sum()) == 200

    sampled_parts = []
    for _, s in strata.sort_values(["tissue", "condition", "model"]).iterrows():
        sub = llm[
            (llm["tissue"] == s["tissue"])
            & (llm["condition"] == s["condition"])
            & (llm["model"] == s["model"])
        ].sort_values(["case_id", "run"])
        pick_idx = rng.choice(len(sub), size=int(s["alloc"]), replace=False)
        sampled_parts.append(sub.iloc[sorted(pick_idx)])

    audit = pd.concat(sampled_parts, ignore_index=True)
    audit.insert(0, "audit_id", [f"AUD_{i:03d}" for i in range(1, len(audit) + 1)])

    exp_scores, exp_cats, exp_rats = [], [], []
    missing = []
    for r in audit.itertuples(index=False):
        key = (r.tissue, r.ground_truth, bool(r.should_abstain), str(r.pred_label), bool(r.abstain))
        if key not in EXPERT_ADJUDICATION:
            missing.append(key)
            exp_scores.append(np.nan)
            exp_cats.append("MISSING")
            exp_rats.append("")
        else:
            sc, cat, rat = EXPERT_ADJUDICATION[key]
            exp_scores.append(sc)
            exp_cats.append(cat)
            exp_rats.append(rat)

    if missing:
        raise ValueError(f"Unadjudicated keys found: {missing}")

    audit["expert_score"] = exp_scores
    audit["expert_outcome"] = exp_cats
    audit["expert_rationale"] = exp_rats
    audit["exact_match"] = audit["score"] == audit["expert_score"]

    out_cols = [
        "audit_id", "case_id", "tissue", "condition", "model", "arm", "run",
        "ground_truth", "should_abstain", "pred_label", "abstain",
        "score", "outcome", "expert_score", "expert_outcome", "exact_match", "expert_rationale"
    ]
    audit[out_cols].to_csv(OUT_CSV, index=False, encoding="utf-8-sig")

    y_auto = audit["score"].values
    y_exp = audit["expert_score"].values
    n_agree = int((y_auto == y_exp).sum())
    agree_pct = round(100.0 * n_agree / len(audit), 2)

    k_unw = round(cohens_kappa(y_auto, y_exp, weights=None), 4)
    k_lin = round(cohens_kappa(y_auto, y_exp, weights="linear"), 4)
    k_quad = round(cohens_kappa(y_auto, y_exp, weights="quadratic"), 4)

    ci_unw = bootstrap_ci(y_auto, y_exp, weights=None)
    ci_quad = bootstrap_ci(y_auto, y_exp, weights="quadratic")

    labels = [0.0, 0.5, 1.0]
    cm = {}
    for a in labels:
        cm[f"auto_{a}"] = {f"expert_{b}": int(((y_auto == a) & (y_exp == b)).sum()) for b in labels}

    disagree = audit[~audit["exact_match"]][
        ["audit_id", "case_id", "tissue", "model", "arm", "ground_truth", "pred_label", "score", "expert_score", "expert_rationale"]
    ].to_dict(orient="records")

    summary = {
        "n_audit": len(audit),
        "seed": SEED,
        "stratification": {
            "n_strata": int(len(strata)),
            "by_tissue": audit["tissue"].value_counts().to_dict(),
            "by_condition": audit["condition"].value_counts().to_dict(),
            "by_model": audit["model"].value_counts().to_dict(),
        },
        "exact_agreement_count": n_agree,
        "exact_agreement_pct": agree_pct,
        "cohens_kappa_unweighted": k_unw,
        "cohens_kappa_unweighted_95ci": ci_unw,
        "cohens_kappa_linear_weighted": k_lin,
        "cohens_kappa_quadratic_weighted": k_quad,
        "cohens_kappa_quadratic_weighted_95ci": ci_quad,
        "confusion_matrix": cm,
        "n_disagreements": len(disagree),
        "disagreements": disagree,
        "pre_audit_regex_fixes_applied": {
            "total_rows_changed_all_3822": 17,
            "total_rows_changed_llm_2184": 11,
            "fixes": [
                "1. Parse primary label before parenthetical for abstention-keyword fallback (fixes MT_008 '(CD4/CD8-ambiguous ...)' false abstention when abstain=FALSE).",
                "2. Add word boundary to NK exclusion regex (!grepl('\\\\bnkt\\\\b|natural killer t\\\\b', pl)) so '(trNK)' is not matched as 'natural killer t' (fixes MT_006); prevent primary 'Gamma-delta T cell' from receiving 1.0 via parenthetical 'NK-like' (fixes MT_018).",
                "3. Strip 'non plasma'/'nonplasma' before plasma exclusion on Mature B cell (fixes MT_026).",
                "4. Exclude 'non sinusoidal' from LSEC full match (fixes MT_035 false 1.0 on 'Non-sinusoidal vascular endothelial cell').",
                "5. Apply 'intermediate' exclusion on primary label head for CD14+ Monocyte (fixes MT_013 parenthetical 'intermediate state').",
                "6. Require !grepl('unresolved', pl) for Naive CD4+ T and Pancreatic gamma (PP) full matches (fixes MT_060 and MT_077).",
                "7. Exclude exocrine 'ductal|acinar' from pancreatic endocrine 'epithelial' partial credit (fixes MT_001/MT_012) and add 'mait' to Alpha-beta T partial parent credit (fixes MT_079)."
            ]
        }
    }

    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False)

    print("=== RUBRIC AUDIT & COHEN'S KAPPA SUMMARY ===")
    print(f"Sample size: {len(audit)} (72 strata: 3 organs x 4 conditions x 6 models)")
    print(f"Exact agreement: {n_agree}/{len(audit)} ({agree_pct:.2f}%)")
    print(f"Unweighted Cohen's kappa:        {k_unw:.4f} (95% CI: {ci_unw[0]:.4f}–{ci_unw[1]:.4f})")
    print(f"Linear-weighted Cohen's kappa:   {k_lin:.4f}")
    print(f"Quadratic-weighted Cohen's kappa:{k_quad:.4f} (95% CI: {ci_quad[0]:.4f}–{ci_quad[1]:.4f})")
    print(f"Disagreements ({len(disagree)}):")
    for d in disagree:
        print(f"  {d['audit_id']} | {d['case_id']} | {d['tissue']} | GT={d['ground_truth']} | PRED={d['pred_label']} | auto={d['score']} vs exp={d['expert_score']}")
    print(f"Saved -> {OUT_CSV}")
    print(f"Saved -> {OUT_JSON}")


if __name__ == "__main__":
    main()
