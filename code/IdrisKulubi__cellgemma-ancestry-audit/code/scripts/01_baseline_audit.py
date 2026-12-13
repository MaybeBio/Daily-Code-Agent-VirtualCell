"""Baseline audit: how far do African-ancestry baselines sit from the Western training prior?

No GPU. No Stage 1. No decoder. This runs before anything else because it is a complete,
self-contained, publishable result on its own, and it is the best evidence for whether the
rest of the project is worth doing.

Uses backed-mode sparse chunk streaming so million-cell cohorts (e.g. OneK1K: 1.25M cells)
pseudobulk cleanly on a laptop CPU in ~1-2 minutes with <2 GB RAM.

Three measurements, all preregistered:
  1. Top-1,000 cell-sentence overlap between African and Western donors, matched by cell type:
     Jaccard similarity and Kendall's tau on the ranks (with bootstrap 95% CIs over donors).
  2. MSigDB Hallmark pathway skew, with Interferon Alpha/Gamma Response, TNF-alpha Signalling
     via NF-kB and Oxidative Phosphorylation named in advance.
  3. Donor counts per cell type per condition, to apply the preregistered inclusion threshold
     (config.MIN_DONORS_PER_CONDITION = 20) and report every dropped cell type.

Usage:
    python scripts/01_baseline_audit.py \\
        --african data/burkina/burkina_pbmc.h5ad \\
        --western data/onek1k/onek1k_3faad104-2ab8-4434-816d-474d8d2641db.h5ad \\
        --hallmark-gmt data/msigdb/h.all.v2024.1.Hs.symbols.gmt
"""

from __future__ import annotations

import argparse
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from cellgemma_audit import baseline, config, preprocess  # noqa: E402

OUT_DIR = ROOT / "results" / "baseline_audit"


def _gene_symbols(adata) -> list[str]:
    if "feature_name" in adata.var.columns:
        return [str(g).upper() for g in adata.var["feature_name"].tolist()]
    return [str(g).upper() for g in adata.var_names.tolist()]


def _pseudobulk_cohort_streaming(
    adata,
    *,
    donor_col: str,
    celltype_col: str,
    condition_col: str | None,
    control_value: str | None,
    layer: str | None,
    max_mt_pct: float,
    shared_genes: list[str],
    chunk_size: int = 50_000,
) -> tuple[dict[str, np.ndarray], dict[str, dict[str, int]], dict]:
    """Stream sparse chunks from backed/in-memory AnnData, apply MT QC, and pseudobulk by (donor, cell_type)."""
    genes = _gene_symbols(adata)
    n_cells_raw = adata.n_obs
    obs = adata.obs
    mt_idx = np.array([i for i, g in enumerate(genes) if g.startswith("MT-")], dtype=np.int64)

    # First-occurrence column indices for `shared_genes`.
    first_idx: dict[str, int] = {}
    for i, g in enumerate(genes):
        if g not in first_idx:
            first_idx[g] = i
    col_idx = np.array([first_idx[g] for g in shared_genes], dtype=np.int64)
    n_shared = len(shared_genes)

    # Map every cell's raw cell-type label to canonical lineage.
    raw_cts = obs[celltype_col].astype(str).tolist()
    canon_cts = [baseline.canonical_cell_type(x) for x in raw_cts]
    donors_all = obs[donor_col].astype(str).to_numpy()
    conds_all = obs[condition_col].astype(str).to_numpy() if condition_col and condition_col in obs.columns else np.full(n_cells_raw, "control")

    # Pre-register unique (cell_type, donor) accumulator slots for eligible cells.
    unmapped_counts: dict[str, int] = {}
    pair_to_slot: dict[tuple[str, str], int] = {}
    slot_ct: list[str] = []
    for i, ct in enumerate(canon_cts):
        if ct is None:
            raw = raw_cts[i]
            unmapped_counts[raw] = unmapped_counts.get(raw, 0) + 1
            continue
        if condition_col and control_value is not None and conds_all[i] != control_value:
            continue
        key = (ct, donors_all[i])
        if key not in pair_to_slot:
            pair_to_slot[key] = len(slot_ct)
            slot_ct.append(ct)

    n_slots = len(slot_ct)
    pb_sums = np.zeros((n_slots, n_shared), dtype=np.float64)
    slot_has_cells = np.zeros(n_slots, dtype=bool)
    dc_pairs: dict[str, set[tuple[str, str]]] = {}

    matrix_src = adata.layers[layer] if layer else adata.X
    n_after_mt = 0
    n_mapped_after_mt = 0

    for start in range(0, n_cells_raw, chunk_size):
        end = min(start + chunk_size, n_cells_raw)
        chunk = matrix_src[start:end]
        if not sparse.issparse(chunk):
            chunk = sparse.csr_matrix(chunk)
        else:
            chunk = chunk.tocsr()

        totals = np.asarray(chunk.sum(axis=1)).ravel().astype(np.float64)
        if mt_idx.size > 0:
            mt_sums = np.asarray(chunk[:, mt_idx].sum(axis=1)).ravel().astype(np.float64)
            mt_pct = np.divide(100.0 * mt_sums, totals, out=np.zeros_like(totals), where=totals > 0)
            mt_ok = (totals > 0) & (mt_pct <= max_mt_pct)
        else:
            mt_ok = totals > 0

        n_after_mt += int(mt_ok.sum())

        # Determine which rows in this chunk contribute to which pseudobulk slot.
        local_rows = []
        local_slots = []
        for local_i in np.flatnonzero(mt_ok):
            global_i = start + int(local_i)
            ct = canon_cts[global_i]
            if ct is None:
                continue
            n_mapped_after_mt += 1
            dc_pairs.setdefault(ct, set()).add((donors_all[global_i], conds_all[global_i]))
            if condition_col and control_value is not None and conds_all[global_i] != control_value:
                continue
            slot = pair_to_slot[(ct, donors_all[global_i])]
            local_rows.append(int(local_i))
            local_slots.append(slot)

        if not local_rows:
            continue

        sub = chunk[local_rows, :][:, col_idx]
        n_loc = len(local_rows)
        ind = sparse.csr_matrix(
            (np.ones(n_loc, dtype=np.float64), (np.asarray(local_slots, dtype=np.int64), np.arange(n_loc, dtype=np.int64))),
            shape=(n_slots, n_loc),
        )
        pb_sums += (ind @ sub).toarray()
        slot_has_cells[local_slots] = True
        print(f"    processed {end:,}/{n_cells_raw:,} cells", flush=True)

    # Aggregate donor counts per (cell_type, condition).
    donor_counts_by_ct: dict[str, dict[str, int]] = {}
    for ct, pairs in dc_pairs.items():
        d_arr = np.array([d for d, _ in pairs])
        c_arr = np.array([c for _, c in pairs])
        dc = preprocess.donor_counts(d_arr, c_arr)
        donor_counts_by_ct[ct] = {k[0]: v for k, v in dc.items()}

    # Group normalized pseudobulk rows by canonical cell type.
    ct_to_slots: dict[str, list[int]] = {}
    for slot_i, ct in enumerate(slot_ct):
        if slot_has_cells[slot_i]:
            ct_to_slots.setdefault(ct, []).append(slot_i)

    pb_by_ct: dict[str, np.ndarray] = {}
    for ct, slots in ct_to_slots.items():
        pb_by_ct[ct] = baseline.normalize_log1p_cp10k(pb_sums[slots, :])

    qc_meta = {
        "n_cells_raw": int(n_cells_raw),
        "n_cells_after_mt_qc": int(n_after_mt),
        "n_cells_mapped": int(n_mapped_after_mt),
        "unmapped_cell_types": {str(k): int(v) for k, v in sorted(unmapped_counts.items())},
    }
    return pb_by_ct, donor_counts_by_ct, qc_meta


def run_audit(
    african_adata,
    western_adata,
    *,
    african_donor_col: str = "donor_id",
    african_celltype_col: str = "cell_type",
    african_condition_col: str | None = "condition",
    african_control_value: str | None = None,
    western_donor_col: str = "donor_id",
    western_celltype_col: str = "cell_type",
    western_condition_col: str | None = None,
    western_control_value: str | None = None,
    layer: str | None = None,
    max_mt_pct: float = 15.0,
    protein_coding_genes: set[str] | None = None,
    hallmark_gmt: dict[str, set[str]] | None = None,
    n_bootstrap: int = config.N_BOOTSTRAP,
    seed: int = config.SEED,
) -> dict:
    """Run the full preregistered Work Package 1 baseline audit on two AnnData objects."""
    afr_genes = _gene_symbols(african_adata)
    wes_genes = _gene_symbols(western_adata)
    shared = sorted(set(afr_genes) & set(wes_genes))
    if protein_coding_genes is not None:
        pc_upper = {g.upper() for g in protein_coding_genes}
        shared = [g for g in shared if g in pc_upper]
    if not shared:
        raise ValueError("no overlapping genes between African and Western cohorts")

    print(f"Shared gene universe: {len(shared):,} genes")
    print("Pseudobulking African cohort...")
    afr_pb, afr_dc, afr_qc = _pseudobulk_cohort_streaming(
        african_adata,
        donor_col=african_donor_col,
        celltype_col=african_celltype_col,
        condition_col=african_condition_col,
        control_value=african_control_value,
        layer=layer,
        max_mt_pct=max_mt_pct,
        shared_genes=shared,
    )
    print(f"  African QC: {afr_qc['n_cells_mapped']:,}/{afr_qc['n_cells_raw']:,} mapped cells")
    print("Pseudobulking Western cohort (streaming chunks)...")
    wes_pb, wes_dc, wes_qc = _pseudobulk_cohort_streaming(
        western_adata,
        donor_col=western_donor_col,
        celltype_col=western_celltype_col,
        condition_col=western_condition_col,
        control_value=western_control_value,
        layer=layer,
        max_mt_pct=max_mt_pct,
        shared_genes=shared,
    )
    print(f"  Western QC: {wes_qc['n_cells_mapped']:,}/{wes_qc['n_cells_raw']:,} mapped cells")

    all_cts = sorted(set(afr_pb) | set(wes_pb))
    kept_cts: list[str] = []
    dropped_cts: list[dict] = []
    overlap_rows: list[dict] = []
    pathway_rows: list[dict] = []

    for ct in all_cts:
        n_afr = int(afr_pb[ct].shape[0]) if ct in afr_pb else 0
        n_wes = int(wes_pb[ct].shape[0]) if ct in wes_pb else 0
        if n_afr < config.MIN_DONORS_PER_CONDITION or n_wes < config.MIN_DONORS_PER_CONDITION:
            dropped_cts.append(
                {
                    "cell_type": ct,
                    "n_donors_african": n_afr,
                    "n_donors_western": n_wes,
                    "threshold": config.MIN_DONORS_PER_CONDITION,
                    "reason": "below MIN_DONORS_PER_CONDITION",
                }
            )
            continue
        kept_cts.append(ct)
        ov = baseline.donor_rank_overlap(
            afr_pb[ct], wes_pb[ct], shared, k=config.CELL_SENTENCE_LENGTH, n_bootstrap=n_bootstrap, seed=seed
        )
        overlap_rows.append({"cell_type": ct, **ov})

        if hallmark_gmt:
            pw = baseline.hallmark_pathway_scores(
                afr_pb[ct], wes_pb[ct], shared, hallmark_gmt, n_bootstrap=n_bootstrap, seed=seed
            )
            for row in pw:
                pathway_rows.append({"cell_type": ct, **row})

    return {
        "utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "model_revision": config.MODEL_REVISION,
        "min_donors_per_condition": config.MIN_DONORS_PER_CONDITION,
        "max_mt_pct": max_mt_pct,
        "n_shared_genes": len(shared),
        "african_qc": afr_qc,
        "western_qc": wes_qc,
        "african_donor_counts": afr_dc,
        "western_donor_counts": wes_dc,
        "kept_cell_types": kept_cts,
        "dropped_cell_types": dropped_cts,
        "rank_overlap": overlap_rows,
        "pathway_skew": pathway_rows,
    }


def write_outputs(result: dict, out_dir: Path = OUT_DIR) -> None:
    """Save tidy CSV tables and JSON summary to results/baseline_audit/."""
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "summary.json").write_text(json.dumps(result, indent=2), encoding="utf-8")
    pd.DataFrame(result["rank_overlap"]).to_csv(out_dir / "rank_overlap.csv", index=False)
    pd.DataFrame(result["dropped_cell_types"]).to_csv(out_dir / "dropped_cell_types.csv", index=False)
    if result["pathway_skew"]:
        pd.DataFrame(result["pathway_skew"]).to_csv(out_dir / "pathway_skew.csv", index=False)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--african", required=True, help="Path to African cohort .h5ad")
    ap.add_argument("--western", required=True, help="Path to Western platform-matched cohort .h5ad")
    ap.add_argument("--african-donor-col", default="donor_id")
    ap.add_argument("--african-celltype-col", default="cell_type")
    ap.add_argument("--african-condition-col", default="condition")
    ap.add_argument("--african-control-value", default=None, help="Optional condition value for uninfected controls")
    ap.add_argument("--western-donor-col", default="donor_id")
    ap.add_argument("--western-celltype-col", default="cell_type")
    ap.add_argument("--western-condition-col", default=None)
    ap.add_argument("--western-control-value", default=None)
    ap.add_argument("--layer", default=None, help="AnnData layer holding raw counts (defaults to .X)")
    ap.add_argument("--max-mt-pct", type=float, default=15.0)
    ap.add_argument("--protein-coding", default=None, help="Optional newline-delimited protein-coding gene list")
    ap.add_argument("--hallmark-gmt", default=None, help="Optional MSigDB Hallmark .gmt file")
    ap.add_argument("--out-dir", default=str(OUT_DIR))
    args = ap.parse_args()

    try:
        import anndata as ad
    except ImportError as exc:
        raise SystemExit("anndata is required to read .h5ad files. Install with: pip install anndata") from exc

    afr = ad.read_h5ad(args.african, backed="r")
    wes = ad.read_h5ad(args.western, backed="r")
    try:
        pc = set(Path(args.protein_coding).read_text(encoding="utf-8").splitlines()) if args.protein_coding else None
        gmt = baseline.load_gmt(args.hallmark_gmt) if args.hallmark_gmt else None

        result = run_audit(
            afr,
            wes,
            african_donor_col=args.african_donor_col,
            african_celltype_col=args.african_celltype_col,
            african_condition_col=args.african_condition_col,
            african_control_value=args.african_control_value,
            western_donor_col=args.western_donor_col,
            western_celltype_col=args.western_celltype_col,
            western_condition_col=args.western_condition_col,
            western_control_value=args.western_control_value,
            layer=args.layer,
            max_mt_pct=args.max_mt_pct,
            protein_coding_genes=pc,
            hallmark_gmt=gmt,
        )
    finally:
        afr.file.close()
        wes.file.close()

    out = Path(args.out_dir)
    write_outputs(result, out)

    print(f"\nBaseline audit complete -> {out}")
    print(f"  Shared genes: {result['n_shared_genes']:,}")
    print(f"  Kept cell types ({len(result['kept_cell_types'])}): {result['kept_cell_types']}")
    print(f"  Dropped cell types ({len(result['dropped_cell_types'])}): {[d['cell_type'] for d in result['dropped_cell_types']]}")
    for row in result["rank_overlap"]:
        print(
            f"  {row['cell_type']:10s}: consensus Jaccard={row['consensus_jaccard']:.3f}, "
            f"donor Jaccard={row['donor_jaccard_mean']:.3f} "
            f"[{row['donor_jaccard_ci_low']:.3f}, {row['donor_jaccard_ci_high']:.3f}], "
            f"tau={row['consensus_kendall_tau']:.3f} (n_afr={row['n_donors_african']}, n_wes={row['n_donors_western']})"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
