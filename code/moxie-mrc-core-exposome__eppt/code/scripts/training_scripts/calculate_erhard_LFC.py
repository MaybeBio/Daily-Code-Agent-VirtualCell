"""One-shot calibration of the LFC tail-compression constants.

Statistical core follows Erhard (2018, Bioinformatics 34:4054-4063),
mirroring the reference R package (erhard-lab/lfc, Apache-2.0):

* prior fit = ``EmpiricalBayesPrior`` (eqs. 17-20): all-zero genes removed,
  mu = median of ln ratios (eq. 17), sigma^2 = max squared deviation of the
  +/-1 SD quantiles q(S, Phi(1)), q(S, Phi(-1)) (eq. 18), solved against
  psi(alpha) - psi(beta) = mu, psi1(alpha) + psi1(beta) = sigma^2
  (eqs. 19-20) — fitted PER (drug x cell line) count matrix, as in the paper.
* posterior mean = the PsiLFC estimator (eq. 21), median-centered per count
  matrix (section 3.5; R ``CenterMedian``); variance (eq. 16).
* credible intervals = exact quantiles of the log-f distribution via the
  beta quantile function (eqs. 6-8; the package's ``qlfc``), NOT a Gaussian
  approximation.  The package's optional ``min.sd`` prior inflation is
  omitted (its default is 0 = off).

Deviations from the reference implementation:

* solver: least squares over log-parameters (same equations, same start
  alpha = beta = 1) instead of R's Nelder-Mead over raw parameters.
* credible-interval level is 95% (the package default is 90%).
* inputs are exact only with raw counts (``--counts-layer``); on normalized
  ``.X`` the intervals are approximate (Erhard section 4.2).

These feed the two knobs of ``compress_lfc_tail`` (src/eppt/utils.py) — an
application layer NOT from the paper:

* ``floor`` — expression level (small side of the ratio, per-cell pseudobulk
  mean of ``.X``) where the posterior
  95% CI becomes unbelievable; genes below it are treated as censored
  (sign measurable, magnitude not).
* ``cap``  — quantile of |posterior mean| among believable genes, i.e. the
  largest fold change that still has a believable interval.

Run ONCE per dataset, BEFORE training; writes JSON for the target builders.
Uses train-split control plates only by default.  Erhard sums/intervals use
``--counts-layer``; the floor axis always uses ``.X`` per-cell means (the scale
compress_lfc_tail sees), so ``.X`` is never overwritten.

Usage::

    .venv/bin/python scripts/training_scripts/calculate_erhard_LFC.py \\
        --h5ad datasets/scrna-seq/sciplex-3/sciplex3_processed.h5ad \\
        --counts-layer counts
"""

import argparse
import json
from pathlib import Path
import sys
import os
from scipy import stats
from scipy.optimize import least_squares
from scipy.special import digamma, polygamma
import numpy as np
import scanpy as sc
import decoupler as dc

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "src"))
LN2 = np.log(2.0)
# scripts/training_scripts/ -> repo root is two levels up
REPO_ROOT = Path(__file__).resolve().parents[2]


def lfc_posterior(c_a, c_b, alpha, beta):
    """Posterior mean and SD of log2FC — Erhard 2018 (eqs. 16, 21).

    Mean is the PsiLFC estimator (eq. 21, identical to the R package);
    variance is eq. 16.  Pseudobulk aggregates c_a/c_b with Beta(alpha, beta)
    prior (= pseudocounts sA = alpha-1, sB = beta-1).
    """
    a, b = c_a + alpha, c_b + beta
    mean = (digamma(a) - digamma(b)) / LN2  # eq. 21
    var = (polygamma(1, a) + polygamma(1, b)) / LN2**2  # eq. 16
    return mean, np.sqrt(var)


def lfc_credible_interval(c_a, c_b, alpha, beta, level=0.95):
    """Exact credible interval of the log2FC distribution (eqs. 6-8).

    Quantile function of the log-f distribution, exactly as ``qlfc`` in the
    reference R package: logit-transformed Beta quantile.
    """
    tail = (1.0 - level) / 2.0
    lo = stats.beta.ppf(tail, c_a + alpha, c_b + beta)
    hi = stats.beta.ppf(1.0 - tail, c_a + alpha, c_b + beta)
    with np.errstate(divide="ignore", invalid="ignore"):
        lo = np.log2(lo / (1.0 - lo))
        hi = np.log2(hi / (1.0 - hi))
    return lo, hi


def _quantile_r7(s, p):
    """R type-7 quantile (interpolated), inf-preserving like R's quantile()."""
    x = np.sort(np.asarray(s, dtype=np.float64))
    n = x.size
    if n == 1:
        return float(x[0])
    h = (n - 1) * p
    j = int(np.floor(h))
    g = h - j
    if g == 0.0:
        return float(x[j])
    return float((1.0 - g) * x[j] + g * x[j + 1])


def fit_pseudocounts(a_counts, b_counts):
    """Empirical-Bayes prior (alpha, beta) — exact port of the R package's
    ``EmpiricalBayesPrior`` (Erhard 2018, eqs. 17-20).

    All-zero genes are removed; mu = median of ln ratios (eq. 17); sigma^2 =
    max squared deviation of the +/-1 SD quantiles from mu (eq. 18); the
    system (eqs. 19-20) is solved by least squares over log-parameters
    (positivity safeguard; the R code optimises raw parameters).
    """
    a = np.asarray(a_counts, dtype=np.float64)
    b = np.asarray(b_counts, dtype=np.float64)
    keep = (a > 0) | (b > 0)  # paper section 3.4: all-zero lines are removed
    a, b = a[keep], b[keep]
    if a.size < 2:
        raise ValueError("Need at least 2 non-zero genes to fit the prior")

    s = np.log(a) - np.log(b)  # no pseudocounts, natural log (eqs. 17-18)
    mu = float(np.median(s))
    q_hi = _quantile_r7(s, stats.norm.cdf(1.0))  # q(S, Phi(1))  = q(S, 0.8413)
    q_lo = _quantile_r7(s, stats.norm.cdf(-1.0))  # q(S, Phi(-1)) = q(S, 0.1587)
    sigma2 = float(max((q_hi - mu) ** 2, (mu - q_lo) ** 2))  # eq. 18

    if not (np.isfinite(mu) and np.isfinite(sigma2)):
        # Reference package fallback for infinite ratios.
        s1 = np.log(a + 1.0) - np.log(b + 1.0)
        mu = float(np.mean(s1))
        sigma2 = float(np.var(s1, ddof=1))  # R's var() is the sample variance

    def residuals(log_params):
        alpha, beta = np.exp(log_params)
        return [
            digamma(alpha) - digamma(beta) - mu,  # eq. 19
            polygamma(1, alpha) + polygamma(1, beta) - sigma2,  # eq. 20
        ]

    sol = least_squares(residuals, np.log([1.0, 1.0]))
    return np.exp(sol.x)  # (alpha, beta)


def _to_dense(X) -> np.ndarray:
    """Standardise to dense to enable aggregation."""
    if hasattr(X, "toarray"):
        return X.toarray()
    if hasattr(X, "to_memory"):
        return np.array(X.to_memory())
    return np.asarray(X)


def pseudobulk_sum(adata, mask, sample_col, group_key, layer=None):
    """Aggregate the masked cells: one profile per sample, summed over samples
    (Erhard: replicate experiments are summed before estimating effect size).

    ``layer`` selects the counts matrix (None = ``.X``).
    Returns a flat ``[n_genes]`` vector, or None when the mask is empty.
    """
    if not np.any(mask):
        return None
    sub = adata[mask].copy()
    sub.obs["_grp"] = group_key
    pdata = dc.pp.pseudobulk(
        sub,
        sample_col=sample_col,
        groups_col="_grp",
        layer=layer,
        mode="sum",
        skip_checks=layer is None,  # an explicit counts layer must be integer
    )
    return _to_dense(pdata.X).sum(axis=0).flatten()


def pseudobulk_mean(adata, mask, sample_col, group_key):
    """Mirror of utils._pseudobulk_mean: the units compress_lfc_tail tests ``floor`` in."""
    if not np.any(mask):
        return None
    sub = adata[mask].copy()
    sub.obs["_grp"] = group_key
    pdata = dc.pp.pseudobulk(
        sub, sample_col=sample_col, groups_col="_grp", mode="mean", skip_checks=True
    )
    return _to_dense(pdata.X).mean(axis=0).flatten()


def derive_floor(small, half_width, believability, n_bins, min_genes):
    """Expression level where posterior intervals stop being believable.

    Bins genes by the small side of the ratio (log-spaced) and returns the
    left edge of the first bin whose median 95% CI half-width is within
    ``believability`` — everything below is treated as censored.
    """
    pos = small[np.isfinite(small) & (small > 0)]
    if pos.size == 0:
        return 0.0
    edges = np.geomspace(pos.min(), pos.max() * 1.01, n_bins + 1)
    idx = np.clip(np.searchsorted(edges, small, side="right") - 1, 0, n_bins - 1)
    for b in range(n_bins):
        m = (idx == b) & np.isfinite(half_width)
        if m.sum() >= min_genes and float(np.median(half_width[m])) <= believability:
            return float(edges[b])
    return float(edges[-1])


def derive_cap(mean, half_width, believability, quantile, min_cap):
    """Largest believable fold change: quantile of |posterior mean| among
    genes whose interval passes the believability threshold."""
    m = np.abs(mean[np.isfinite(mean) & (half_width <= believability)])
    if m.size == 0:
        return float(min_cap)
    return float(max(np.quantile(m, quantile), min_cap))


def parse_args():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--h5ad", required=True, help="Processed scRNA-seq h5ad")
    parser.add_argument(
        "--counts-layer",
        default=None,
        help="AnnData layer with raw counts for the Erhard sums/intervals "
        "(default: .X, approximate). The floor axis always uses .X means.",
    )
    parser.add_argument("--condition-col", default="perturbation")
    parser.add_argument("--control-value", default="control")
    parser.add_argument("--sample-col", default="plate")
    parser.add_argument("--celltype-col", default="cell_line")
    parser.add_argument(
        "--out",
        default=str(REPO_ROOT / "model_output" / "lfc_compression_params.json"),
        help="Output JSON with floor/cap for compress_lfc_tail",
    )
    parser.add_argument(
        "--believability",
        type=float,
        default=1.0,
        help="Max 95% CI half-width (log2 units) for a believable fold change",
    )
    parser.add_argument(
        "--cap-quantile",
        type=float,
        default=0.995,
        help="Quantile of |posterior mean| (believable genes) used for cap",
    )
    parser.add_argument(
        "--min-cap",
        type=float,
        default=2.0,
        help="Safety lower bound for cap so real biology is never compressed",
    )
    parser.add_argument("--n-bins", type=int, default=24)
    parser.add_argument("--min-genes-per-bin", type=int, default=200)
    parser.add_argument(
        "--all-control-plates",
        action="store_true",
        help="Use all plates for the control aggregate (default: train plates only)",
    )
    parser.add_argument(
        "--drugs-json",
        default=None,
        help="JSON with a 'drugs' list (e.g. d-spin_drug_split.json) restricting "
        "calibration to those drugs only (default: all non-control conditions)",
    )
    return parser.parse_args()


def main():
    args = parse_args()
    adata = sc.read_h5ad(args.h5ad)
    for col in (args.condition_col, args.sample_col, args.celltype_col):
        if col not in adata.obs:
            raise ValueError(f"{args.h5ad}: missing obs column {col!r}")

    if args.counts_layer is not None and args.counts_layer not in adata.layers:
        raise ValueError(
            f"{args.h5ad}: no layer {args.counts_layer!r}; "
            f"available: {list(adata.layers)}"
        )

    # Erhard's framework assumes raw counts; on normalized values the
    # posterior intervals are approximate (section 4.2).
    if args.counts_layer is None and adata.X is not None:
        x_sample = _to_dense(adata.X[: min(200, adata.n_obs)])
        if x_sample.size and not np.all(x_sample == np.floor(x_sample)):
            print(
                "WARNING: expression matrix has non-integer values — summed as-is; "
                "posterior intervals are approximate (Erhard 2018, section 4.2). "
                "Pass --counts-layer with raw counts for exact calibration."
            )

    obs = adata.obs
    cond = obs[args.condition_col].astype(str).to_numpy()
    celltypes = sorted(obs[args.celltype_col].astype(str).unique())
    drugs = sorted(set(cond) - {args.control_value})
    if args.drugs_json is not None:
        with open(args.drugs_json) as handle:
            keep = set(json.load(handle)["drugs"])
        missing = keep - set(drugs)
        if missing:
            print(
                f"WARNING: {len(missing)} drugs in {args.drugs_json} absent from "
                f"the h5ad: {sorted(missing)[:5]} ..."
            )
        drugs = sorted(set(drugs) & keep)
        print(
            f"Restricted to {len(drugs)} drugs from {args.drugs_json} "
            f"(of {len(set(cond) - {args.control_value})} conditions)"
        )
        if not drugs:
            raise ValueError(f"No drugs from {args.drugs_json} found in the h5ad")
    print(f"Dataset: {adata.n_obs:,} cells x {adata.n_vars:,} genes")
    print(f"{len(drugs)} drugs x {len(celltypes)} cell lines")

    # Control aggregate: train plates only by default
    ctrl_plates = None
    if not args.all_control_plates:
        try:
            from eppt.splits import SCIPLEX3_PLATE_SPLITS

            ctrl_plates = {p for p, s in SCIPLEX3_PLATE_SPLITS.items() if s == "train"}
            print(f"Control aggregate: {len(ctrl_plates)} train plates only")
        except Exception as exc:  # noqa: BLE001 — fall back to all plates, loudly
            print(
                f"WARNING: SCIPLEX3_PLATE_SPLITS unavailable ({exc}); using all plates"
            )

    ctrl_all, pert_all, small_all = [], [], []
    for celltype in celltypes:
        ct_mask = (obs[args.celltype_col].astype(str) == celltype).to_numpy()
        ctrl_mask = ct_mask & (cond == args.control_value)
        if ctrl_plates is not None:
            ctrl_mask &= obs[args.sample_col].astype(str).isin(ctrl_plates).to_numpy()
        ctrl_key = f"{args.control_value}__{celltype}"
        ctrl_agg = pseudobulk_sum(
            adata, ctrl_mask, args.sample_col, ctrl_key, layer=args.counts_layer
        )
        ctrl_mean = pseudobulk_mean(adata, ctrl_mask, args.sample_col, ctrl_key)
        if ctrl_agg is None or ctrl_mean is None:
            print(f"    WARNING: {celltype}: no control cells — skipped")
            continue
        for drug in drugs:
            pert_mask = ct_mask & (cond == drug)
            pert_key = f"{drug}__{celltype}"
            pert_agg = pseudobulk_sum(
                adata, pert_mask, args.sample_col, pert_key, layer=args.counts_layer
            )
            pert_mean = pseudobulk_mean(adata, pert_mask, args.sample_col, pert_key)
            if pert_agg is None or pert_mean is None:
                continue
            ctrl_all.append(ctrl_agg)
            pert_all.append(pert_agg)
            small_all.append(np.minimum(ctrl_mean, pert_mean))
        print(f"    {celltype}: aggregated control + {len(drugs)} drugs")

    if not ctrl_all:
        raise ValueError(
            "No (drug x cell line) groups aggregated — check the obs columns"
        )

    # Per-group prior (the paper fits per N x 2 count matrix) and exact
    # credible intervals (eqs. 6-8) for believability.
    means, half_widths, prior_rows = [], [], []
    for ctrl_agg, pert_agg in zip(ctrl_all, pert_all):
        alpha, beta = fit_pseudocounts(ctrl_agg, pert_agg)
        prior_rows.append((alpha, beta))
        # R PsiLFC(A, B) with (A, B) = (ctrl, pert) => m is log2(ctrl/pert) = -label
        # orientation; sign-invariant downstream (derive_cap uses |m|, CI widths mirror).
        m, _ = lfc_posterior(ctrl_agg, pert_agg, alpha, beta)
        m = m - np.nanmedian(m)  # Erhard section 3.5 (R CenterMedian)
        lo, hi = lfc_credible_interval(ctrl_agg, pert_agg, alpha, beta, level=0.95)
        means.append(m)
        half_widths.append((hi - lo) / 2.0)
    mean = np.concatenate(means)
    half_width = np.concatenate(half_widths)
    # Floor axis is per-cell means (compress_lfc_tail's scale); intervals above use summed counts.
    small = np.concatenate(small_all)

    alpha = float(np.median([p[0] for p in prior_rows]))
    beta = float(np.median([p[1] for p in prior_rows]))
    print(f"\nEmpirical-Bayes prior (median over {len(prior_rows)} groups):")
    print(f"  alpha = {alpha:.4f}, beta = {beta:.4f}")
    print(f"  (pseudocounts sA = {alpha - 1:.4f}, sB = {beta - 1:.4f})")

    floor = derive_floor(
        small, half_width, args.believability, args.n_bins, args.min_genes_per_bin
    )
    believable = half_width <= args.believability
    cap = derive_cap(
        mean, half_width, args.believability, args.cap_quantile, args.min_cap
    )

    print(f"\nDerived constants (believability = {args.believability} log2 units):")
    print(
        f"  floor = {floor:.6g}   ({float((small < floor).mean()):.1%} of genes censored)"
    )
    print(
        f"  cap   = {cap:.4f}     ({float(believable.mean()):.1%} of genes believable)"
    )
    if floor <= 0:
        print("  NOTE: intervals believable everywhere — compression effectively off")
    if small.max() > 0 and floor >= small.max() * 0.99:
        print("  WARNING: floor covers all genes — check --counts-layer / calibration")

    result = {
        "floor": float(floor),
        "floor_scale": "per-cell pseudobulk mean (utils._pseudobulk_mean)",
        "cap": float(cap),
        "alpha": float(alpha),
        "beta": float(beta),
        "believability_halfwidth": float(args.believability),
        "cap_quantile": float(args.cap_quantile),
        "min_cap": float(args.min_cap),
        "n_groups": len(ctrl_all),
        "n_genes": int(mean.size),
        "frac_censored_at_floor": float((small < floor).mean()),
        "frac_believable": float(believable.mean()),
        "counts_layer": args.counts_layer or "X",
        "control_plates": "all" if ctrl_plates is None else "train",
        "h5ad": str(args.h5ad),
    }
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w") as handle:
        json.dump(result, handle, indent=2)
    print(f"\nWrote {out_path}")
    print(json.dumps(result, indent=2))
    print(
        "\nFeed into compute_split_lfc_targets via compress_lfc_tail "
        "(floor=..., cap=...) from this JSON."
    )


if __name__ == "__main__":
    main()
