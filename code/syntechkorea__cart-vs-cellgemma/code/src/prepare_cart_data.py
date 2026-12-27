"""Step 3: Download & preprocess clinical CD19 CAR-T infusion product scRNA-seq (GSE151511).

Deng et al., Nature Medicine (2020): Single-cell transcriptomics of axi-cel CAR-T
infusion products in LBCL patients (3-month PET/CT: Complete Response [CR] vs
Progressive Disease [PD]).

Follows CellGemma's official preprocessing spec:
  raw counts -> QC -> pseudobulk per patient -> align to Jurkat protein-coding genes ->
  library-size normalize (target_sum=1e4) -> log1p.
"""

from __future__ import annotations

import json
import tarfile
import urllib.request
from pathlib import Path

import numpy as np
import scanpy as sc
from scipy import sparse

from cellgemma_engine import load_hf_json

DATA_DIR = Path("data/gse151511")
RESULTS_DIR = Path("results")

# 8 balanced clinical patients (4 CR responders, 4 PD non-responders)
PATIENTS = [
    {"id": "ac05", "gsm": "GSM4579895", "response": "CR", "histology": "tFL"},
    {"id": "ac08", "gsm": "GSM4579898", "response": "CR", "histology": "PMBCL"},
    {"id": "ac09", "gsm": "GSM4579899", "response": "CR", "histology": "DLBCL"},
    {"id": "ac12", "gsm": "GSM4579902", "response": "CR", "histology": "DLBCL"},
    {"id": "ac03", "gsm": "GSM4579893", "response": "PD", "histology": "DLBCL"},
    {"id": "ac04", "gsm": "GSM4579894", "response": "PD", "histology": "DLBCL"},
    {"id": "ac11", "gsm": "GSM4579901", "response": "PD", "histology": "tFL"},
    {"id": "ac22", "gsm": "GSM4579912", "response": "PD", "histology": "DLBCL"},
]

# Signatures anchored in Prof. In-Young Jung's publications
SIGNATURES = {
    "Stemness_Memory": ["TCF7", "LEF1", "CCR7", "SELL", "FOXO1", "IL7R", "BACH2", "MYB", "MAL"],
    "Exhaustion_Dysfunction": ["PDCD1", "HAVCR2", "LAG3", "TIGIT", "TOX", "PRDM1", "NR4A3", "EGR2", "ENTPD1", "CTLA4"],
    "TRM_Signature": ["ITGAE", "CD69", "ZNF683", "CXCR6", "ITGA1", "RGS1", "RUNX3"],
    "Effector_Cytotoxicity": ["GZMB", "PRF1", "IFNG", "TNF", "NKG7", "GNLY", "GZMA", "FASLG"],
}


def download_patient(p: dict) -> Path:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    fname = f"{p['gsm']}_{p['id']}_bc_matrix.tar.gz"
    tar_path = DATA_DIR / fname
    extract_dir = DATA_DIR / p["id"]
    if not tar_path.exists():
        url = (
            f"https://ftp.ncbi.nlm.nih.gov/geo/samples/"
            f"{p['gsm'][:-3]}nnn/{p['gsm']}/suppl/{fname}"
        )
        print(f"[Download] {p['id']} ({p['response']}) <- {url}")
        urllib.request.urlretrieve(url, tar_path)
    if not extract_dir.exists():
        extract_dir.mkdir(parents=True, exist_ok=True)
        with tarfile.open(tar_path, "r:gz") as tf:
            tf.extractall(extract_dir)
    return extract_dir


def find_10x_dir_and_prefix(root: Path) -> tuple[Path, str]:
    for mtx in root.rglob("*matrix.mtx*"):
        name = mtx.name
        prefix = name.split("matrix.mtx")[0]
        return mtx.parent, prefix
    raise FileNotFoundError(f"No matrix.mtx* found under {root}")


def load_patient_pseudobulk(extract_dir: Path, target_genes: list[str]) -> tuple[np.ndarray, int, int]:
    mtx_dir, prefix = find_10x_dir_and_prefix(extract_dir)
    adata = sc.read_10x_mtx(mtx_dir, var_names="gene_symbols", prefix=prefix, cache=False)
    adata.var_names_make_unique()
    n_raw = adata.n_obs

    # Basic QC
    adata.var["mt"] = adata.var_names.str.upper().str.startswith("MT-")
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)
    adata = adata[(adata.obs["n_genes_by_counts"] >= 200) & (adata.obs["pct_counts_mt"] < 15)].copy()
    n_qc = adata.n_obs

    # Pseudobulk raw counts across cells, align to target_genes, normalize + log1p
    X = adata.X
    if sparse.issparse(X):
        counts = np.asarray(X.sum(axis=0)).ravel().astype(np.float64)
    else:
        counts = np.asarray(X.sum(axis=0)).ravel().astype(np.float64)

    gene_map = {g.upper(): i for i, g in enumerate(adata.var_names)}
    aligned = np.zeros(len(target_genes), dtype=np.float64)
    for j, g in enumerate(target_genes):
        idx = gene_map.get(g)
        if idx is not None:
            aligned[j] = counts[idx]

    total = aligned.sum()
    if total > 0:
        norm = aligned / total * 1e4
    else:
        norm = aligned
    log_expr = np.log1p(norm).astype(np.float32)
    return log_expr, n_raw, n_qc


def score_signatures(expr: np.ndarray, gene_to_idx: dict[str, int]) -> dict[str, float]:
    scores = {}
    for name, glist in SIGNATURES.items():
        vals = [float(expr[gene_to_idx[g]]) for g in glist if g in gene_to_idx]
        scores[name] = float(np.mean(vals)) if vals else 0.0
    return scores


def main() -> None:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    # Use the official Jurkat (human T-cell) ExpressionDecoder gene universe
    jurkat_deltas = load_hf_json("decoders/jurkat/mean_delta_global.json")
    target_genes = sorted([g.upper() for g in jurkat_deltas.keys()])
    gene_to_idx = {g: i for i, g in enumerate(target_genes)}
    print(f"[Gene Space] Jurkat decoder protein-coding genes: {len(target_genes)}")

    patient_profiles = {}
    summary_rows = []
    cr_vecs, pd_vecs = [], []

    for p in PATIENTS:
        ext_dir = download_patient(p)
        log_expr, n_raw, n_qc = load_patient_pseudobulk(ext_dir, target_genes)
        patient_profiles[p["id"]] = log_expr
        if p["response"] == "CR":
            cr_vecs.append(log_expr)
        else:
            pd_vecs.append(log_expr)
        sigs = score_signatures(log_expr, gene_to_idx)
        row = {
            **p,
            "n_cells_raw": n_raw,
            "n_cells_qc": n_qc,
            "signatures": {k: round(v, 4) for k, v in sigs.items()},
        }
        summary_rows.append(row)
        print(
            f"  {p['id']} ({p['response']}): {n_qc:,}/{n_raw:,} cells | "
            f"Stem={sigs['Stemness_Memory']:.3f}, Exh={sigs['Exhaustion_Dysfunction']:.3f}, "
            f"TRM={sigs['TRM_Signature']:.3f}"
        )

    cr_mean = np.mean(cr_vecs, axis=0).astype(np.float32)
    pd_mean = np.mean(pd_vecs, axis=0).astype(np.float32)
    delta_clinical = (cr_mean - pd_mean).astype(np.float32)  # CR - PD (direction to rescue PD -> CR)

    cr_sigs = score_signatures(cr_mean, gene_to_idx)
    pd_sigs = score_signatures(pd_mean, gene_to_idx)
    print("\n=== Clinical Cohort Summary (CR vs PD) ===")
    for k in SIGNATURES:
        print(f"  {k:24s}: CR={cr_sigs[k]:.4f}  PD={pd_sigs[k]:.4f}  (CR-PD = {cr_sigs[k]-pd_sigs[k]:+.4f})")

    # Save processed data
    np.savez_compressed(
        "data/gse151511_processed.npz",
        genes=np.array(target_genes),
        cr_mean=cr_mean,
        pd_mean=pd_mean,
        delta_clinical=delta_clinical,
        **{f"patient_{pid}": vec for pid, vec in patient_profiles.items()},
    )
    (RESULTS_DIR / "clinical_cohort_summary.json").write_text(
        json.dumps(
            {
                "dataset": "GSE151511 (Deng et al., Nature Medicine 2020)",
                "n_genes": len(target_genes),
                "patients": summary_rows,
                "cohort_means": {"CR": cr_sigs, "PD": pd_sigs},
            },
            indent=2,
            ensure_ascii=False,
        ),
        encoding="utf-8",
    )
    print("\n[Saved] data/gse151511_processed.npz and results/clinical_cohort_summary.json")


if __name__ == "__main__":
    main()
