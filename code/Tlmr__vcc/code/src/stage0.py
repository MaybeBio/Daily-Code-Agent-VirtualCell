"""
Stage 0 — data acquisition and pseudobulk logFC construction (PLAN.md
"analytic causal track").

Source: Replogle et al. 2022 pre-pseudobulked bulk h5ad files (one row per
guide/target, already averaged across cells; NOT per-gem_group — Figshare
only exposes gem_group-resolved data in the 10-65GB single-cell files, which
we deliberately did not download for this stage, see reports/gates.md Stage 0
notes). The "batch-matched NTC" requirement is therefore approximated by
pooling many independent non-targeting pseudobulk rows (each itself an
aggregate over some gem_group's NTC cells) rather than matching gem_group ids
exactly. NOTE: Stage 0b (cell-state stratification) needs per-cell cycle-phase
fractions and does need the single-cell files -- not acquired here, see
reports/gates.md.

Two data-hygiene rules specific to the Jacobian/MRA track (both folded into
`expressed_mask` / a new `target_silent` flag, not a separate filter step):
genes with no raw-expression variation are dropped entirely (undefined row in
J), and perturbations whose target gene isn't expressed in the line are kept
and flagged (`target_silent`) as an empirical noise-floor sample for Stage 1's
analytic ridge-lambda choice, not excluded.

Run: python -m src.stage0
"""
import json
import re
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

RAW = Path("data/raw")
PROC = Path("data/proc")
REPORTS = Path("reports")
SEED = 0
NTC_HELDOUT_FRAC = 0.2
PSEUDOCOUNT = 1.0
NO_VARIATION_EPS = 1e-6   # raw-expression variance floor; see reports/gates.md Stage 0
SILENT_TARGET_THRESHOLD = 0.05   # control_expr below this = target not expressed in this line

LINES = {
    "K562": RAW / "replogle2022" / "K562_gwps_raw_bulk_01.h5ad",
    "RPE1": RAW / "replogle2022" / "rpe1_raw_bulk_01.h5ad",
}


def parse_row_label(label: str) -> tuple[str, str]:
    """'<idx>_<GENE>_<guide_id>_<ENSGorNaN>' -> (target_gene, guide_id).
    Non-targeting rows: '<idx>_non-targeting_non-targeting_non-targeting'."""
    parts = label.split("_")
    if len(parts) < 4:
        raise ValueError(f"unexpected row label format: {label!r}")
    target_gene = "_".join(parts[1:-2])
    guide_id = parts[-2]
    return target_gene, guide_id


def canonical_gene_order() -> list[str]:
    challenge = ad.read_h5ad(RAW / "context_A.h5ad")
    return list(challenge.var_names)


def load_and_process(line: str, h5ad_path: Path, canon_genes: list[str],
                      id_map_log: list[str]) -> dict:
    a = ad.read_h5ad(h5ad_path)
    labels = a.obs.index.to_series()
    parsed = labels.apply(parse_row_label)
    target_gene = parsed.apply(lambda t: t[0])
    is_ntc = target_gene == "non-targeting"

    # --- gene-symbol canonicalisation, dedupe on symbol (keep first) ------
    var = a.var.copy()
    seen: dict[str, str] = {}
    keep_cols = []
    for ensg, row in var.iterrows():
        sym = row["gene_name"]
        if sym in seen:
            id_map_log.append(
                f"- [{line}] duplicate symbol `{sym}`: ENSG `{ensg}` dropped, "
                f"kept `{seen[sym]}` (first occurrence)"
            )
            continue
        seen[sym] = ensg
        keep_cols.append(ensg)
    a = a[:, keep_cols].copy()
    var = a.var
    symbols = var["gene_name"].astype(str).values

    canon_index = {g: i for i, g in enumerate(canon_genes)}
    col_to_canon = np.full(len(symbols), -1, dtype=int)
    unmatched = []
    for j, sym in enumerate(symbols):
        ci = canon_index.get(sym)
        if ci is None:
            unmatched.append(sym)
        else:
            col_to_canon[j] = ci
    if unmatched:
        id_map_log.append(
            f"- [{line}] {len(unmatched)}/{len(symbols)} measured genes have no match "
            f"in the challenge's 18,533-gene var_names (kept out of canonical matrix): "
            + ", ".join(unmatched[:30]) + (" ..." if len(unmatched) > 30 else "")
        )
    matched_mask = col_to_canon >= 0

    n_canon = len(canon_genes)
    X = np.asarray(a.X)

    def to_canon(mat_rows: np.ndarray) -> np.ndarray:
        out = np.full((mat_rows.shape[0], n_canon), np.nan, dtype=np.float32)
        out[:, col_to_canon[matched_mask]] = mat_rows[:, matched_mask]
        return out

    X_canon = to_canon(X)

    # --- NTC pool: split disjoint train/held-out ----------------------
    rng = np.random.default_rng(SEED)
    ntc_idx = np.where(is_ntc.values)[0]
    rng.shuffle(ntc_idx)
    n_heldout = max(1, int(round(len(ntc_idx) * NTC_HELDOUT_FRAC)))
    ntc_heldout_idx = ntc_idx[:n_heldout]
    ntc_train_idx = ntc_idx[n_heldout:]

    w_train = a.obs["num_cells_filtered"].values[ntc_train_idx].astype(float)
    w_train = np.clip(w_train, 1.0, None)
    baseline = np.nansum(X_canon[ntc_train_idx] * w_train[:, None], axis=0) / np.nansum(
        (~np.isnan(X_canon[ntc_train_idx])) * w_train[:, None], axis=0
    )
    ntc_var = np.nanvar(X_canon[ntc_train_idx], axis=0)

    def logfc(mat_rows: np.ndarray) -> np.ndarray:
        return np.log2((mat_rows + PSEUDOCOUNT) / (baseline[None, :] + PSEUDOCOUNT))

    # --- real perturbations --------------------------------------------
    pert_idx = np.where(~is_ntc.values)[0]
    Y_pert = logfc(X_canon[pert_idx])
    n_cells = a.obs["num_cells_filtered"].values[pert_idx].astype(float)
    residual_fraction = a.obs["fold_expr"].values[pert_idx].astype(float)
    kd_efficiency = np.clip(1.0 - residual_fraction, 0.0, 1.0)
    n_undefined_kd = int(np.isnan(kd_efficiency).sum())
    if n_undefined_kd:
        id_map_log.append(
            f"- [{line}] {n_undefined_kd}/{len(kd_efficiency)} perturbations have an "
            f"undefined `fold_expr` (target gene's own on-target readout, usually because "
            f"it wasn't measurably expressed in controls) -> `kd_efficiency` set to 0.0 "
            f"(lowest reliability weight), not left as NaN"
        )
        kd_efficiency = np.nan_to_num(kd_efficiency, nan=0.0)
    pert_target = target_gene.values[pert_idx]

    Y_ntc_heldout = logfc(X_canon[ntc_heldout_idx])

    expressed_mask = np.zeros(n_canon, dtype=bool)
    in_matrix = var["in_matrix"].values.astype(bool)
    expressed_cols = col_to_canon[matched_mask & in_matrix]
    expressed_mask[expressed_cols] = True

    # --- data-hygiene rule 1: drop genes with no variation from the system.
    # A gene that never moves has an undefined row in J (Stage 1) -- keeping
    # it as zeros adds empty equations and wrecks conditioning. Measured on
    # RAW expression across every row (perturbations + NTC), not on logFC,
    # since near-zero logFC variance for a weakly-responding gene is
    # expected and not the same failure mode as a flatline probe.
    raw_var_all = np.nanvar(X_canon, axis=0)
    varies_mask = raw_var_all > NO_VARIATION_EPS
    n_dropped_no_variation = int((expressed_mask & ~varies_mask).sum())
    if n_dropped_no_variation:
        id_map_log.append(
            f"- [{line}] {n_dropped_no_variation} expressed genes have raw-expression "
            f"variance <= {NO_VARIATION_EPS:g} across every row (perturbations + NTC) -- "
            f"dropped from `expressed_mask` (undefined row in J otherwise)"
        )
    expressed_mask = expressed_mask & varies_mask

    # --- data-hygiene rule 2: knockdowns of genes NOT expressed in this line.
    # True response is zero, so these give an empirical noise level for this
    # exact experiment with no assumptions -- flagged here, consumed by
    # Stage 1 to set ridge lambda analytically instead of by CV.
    control_expr = a.obs["control_expr"].values[pert_idx].astype(float)
    target_silent = np.zeros(len(pert_idx), dtype=bool)
    has_ce = ~np.isnan(control_expr)
    target_silent[has_ce] = control_expr[has_ce] < SILENT_TARGET_THRESHOLD
    id_map_log.append(
        f"- [{line}] {int(target_silent.sum())}/{len(pert_idx)} perturbations target a gene "
        f"not expressed in this line (`control_expr` < {SILENT_TARGET_THRESHOLD}, "
        f"{int((~has_ce).sum())} with unknown `control_expr` treated as not-silent) -- "
        f"flagged as `target_silent`, kept in `Y_pert` as the Stage 1 noise-floor sample, "
        f"not excluded"
    )

    return {
        "gene_ids": np.array(canon_genes),
        "Y_pert": Y_pert.astype(np.float32),
        "pert_target_gene": pert_target,
        "n_cells": n_cells.astype(np.float32),
        "kd_efficiency": kd_efficiency.astype(np.float32),
        "residual_fraction": residual_fraction.astype(np.float32),
        "target_silent": target_silent,
        "ntc_var": ntc_var.astype(np.float32),
        "expressed_mask": expressed_mask,
        "Y_ntc_heldout": Y_ntc_heldout.astype(np.float32),
        "n_ntc_train": len(ntc_train_idx),
        "n_ntc_heldout": len(ntc_heldout_idx),
        "n_pert": len(pert_idx),
    }


def gate0_check(Y_ntc_heldout: np.ndarray, seed: int = SEED, n_splits: int = 25) -> float:
    """perturbation_discrimination is a mathematical identity (not an
    empirical measurement) whenever P is constant across rows (always
    exactly 0.5) or P==Y (always exactly 0.0) -- neither tells us anything.
    A genuinely informative null test needs P varying row-by-row against an
    ARBITRARILY, non-biologically paired Y: split held-out NTC rows into two
    random disjoint halves and pair row k of half A with row k of half B --
    that pairing carries no true correspondence. Under pure IID noise the
    discrimination metric should land at chance (~0.5). Landing well below
    0.5 means some NTC rows are more self-similar than others for reasons
    that aren't noise (batch clustering, duplicated pseudobulk groups) --
    exactly the control-matching leakage this gate is meant to catch."""
    import sys
    sys.path.insert(0, str(Path(__file__).parent))
    from rrr_perturb import perturbation_discrimination

    Y = Y_ntc_heldout.copy()
    col_ok = ~np.isnan(Y).any(axis=0)
    Y = Y[:, col_ok]
    n = Y.shape[0]
    if n < 6:
        return float("nan")
    rng = np.random.default_rng(seed)
    m = n // 2
    scores = []
    for _ in range(n_splits):
        order = rng.permutation(n)
        A, B = Y[order[:m]], Y[order[m:2 * m]]
        scores.append(perturbation_discrimination(A, B))
    return float(np.mean(scores))


def main():
    PROC.mkdir(parents=True, exist_ok=True)
    REPORTS.mkdir(parents=True, exist_ok=True)
    id_map_log: list[str] = [f"# Gene-ID mapping report — Stage 0\n"]

    canon_genes = canonical_gene_order()
    gate_lines = []
    for line, path in LINES.items():
        print(f"=== {line} ===")
        result = load_and_process(line, path, canon_genes, id_map_log)
        out_path = PROC / f"{line}_replogle2022.npz"
        np.savez_compressed(
            out_path,
            gene_ids=result["gene_ids"],
            Y_pert=result["Y_pert"],
            pert_target_gene=result["pert_target_gene"],
            n_cells=result["n_cells"],
            kd_efficiency=result["kd_efficiency"],
            residual_fraction=result["residual_fraction"],
            target_silent=result["target_silent"],
            ntc_var=result["ntc_var"],
            expressed_mask=result["expressed_mask"],
            Y_ntc_heldout=result["Y_ntc_heldout"],
        )
        n_expr = int(result["expressed_mask"].sum())
        print(f"  perturbations: {result['n_pert']}  "
              f"NTC train/heldout: {result['n_ntc_train']}/{result['n_ntc_heldout']}  "
              f"expressed genes: {n_expr}/{len(canon_genes)}")

        pdisc = gate0_check(result["Y_ntc_heldout"])
        print(f"  GATE 0 (NTC self-discrimination, expect ~0.5): {pdisc:.4f}")
        passed = abs(pdisc - 0.5) < 0.10
        gate_lines.append(
            f"| Stage 0 | {line} | NTC held-out self-discrimination ~0.5 "
            f"(no leakage in control matching) | {pdisc:.4f} | "
            f"{'PASS' if passed else 'FAIL'} | "
            f"{'proceed to Stage 1' if passed else 'STOP — investigate control-matching leakage before Stage 1'} |"
        )

    id_map_path = REPORTS / "id_mapping.md"
    id_map_path.write_text("\n".join(id_map_log) + "\n")

    gates_path = REPORTS / "gates.md"
    header = "# Gate log\n\n| Stage | Line | Gate criterion | Measured | Result | Decision |\n|---|---|---|---|---|---|\n"
    existing = gates_path.read_text() if gates_path.exists() else header
    if not existing.startswith("# Gate log"):
        existing = header
    with gates_path.open("w") as f:
        f.write(existing.rstrip("\n") + "\n" + "\n".join(gate_lines) + "\n")

    print(f"\nWrote {id_map_path} and updated {gates_path}")


if __name__ == "__main__":
    main()
