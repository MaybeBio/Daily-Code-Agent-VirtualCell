"""
Stage 0b.3 — stratified targets and GATE 0b (PLAN.md, Stage 0b, step 0b.3).

Builds, for every perturbation k and stratum s:

    Y_s    per-stratum pseudobulk log2FC vs NTC cells OF THE SAME STRATUM,
           gem_group-matched inside the stratum
    w_s    stratum fractions in the matched control
    dw_s   stratum fractions in the perturbed population minus the control's

and keeps the unstratified Y as well -- it stays the evaluation target and the
fallback, exactly as the plan requires.

Two stratum schemes are built and gated against each other:

    phase3   G1 | S | G2M                 -- the phases as 0b.1 scored them
    cycle2   G1 | cycling (S+G2M)         -- the merge the plan prescribes for
                                             an underpowered stratum

GATE 0b (per-stratum power) is decided on the noise floor 0b.2 measured, not
on a rule of thumb. For each stratum: fit noise(n) = a * n^b to the measured
NTC-vs-NTC curve, read off n_swamp = the cell count at which that floor equals
the stratum's median response magnitude, and compare it with the median cells
per perturbation actually available. A stratum whose median perturbation sits
below n_swamp is carrying more noise than signal and must be merged rather
than propagated.

Depth is regressed out, not stratified on (0b.2 item 2): per stratum and per
gene, Y_s is regressed across perturbations on each perturbation's
depth offset (mean log10 library size minus its matched control's) and the
fitted component is removed. Both the raw and the corrected targets are saved.

Nothing is read from the 8.7GB matrix -- 0b.1's per-(perturbation, phase) sums
and per-cell assignments carry everything this step needs.

Run: python -m src.stage0b3 --line RPE1
"""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

PROC = Path("data/proc")
REPORTS = Path("reports")
FIGS = REPORTS / "figs"
EPS = 0.1                  # CP10k pseudocount, identical to stage0b.py / stage0b2.py
PHASES = ["G1", "S", "G2M"]
SNR_KEEP = 2.0             # a per-stratum estimate is kept when signal >= 2 x floor
MIN_CELLS = 20             # same reporting floor as 0b.1

SCHEMES = {
    "phase3": {"G1": (0,), "S": (1,), "G2M": (2,)},
    "cycle2": {"G1": (0,), "cycling (S+G2M)": (1, 2)},
}


def fit_power_law(n: np.ndarray, noise: np.ndarray) -> tuple[float, float, float]:
    """noise = a * n^b fitted in log-log; returns (a, b, max |relative error|)."""
    b, loga = np.polyfit(np.log(n), np.log(noise), 1)
    a = float(np.exp(loga))
    pred = a * n ** b
    return a, float(b), float(np.max(np.abs(pred / noise - 1)))


def stratum_counts(cell_pert, cell_batch, cell_phase, is_ntc, phases, n_pert, n_batch):
    """Cells per (perturbation, gem_group) inside one stratum."""
    m = (~is_ntc) & np.isin(cell_phase, phases)
    counts = np.zeros((n_pert, n_batch), dtype=np.int64)
    np.add.at(counts, (cell_pert[m], cell_batch[m]), 1)
    return counts


def depth_offset(cell_pert, cell_batch, cell_phase, is_ntc, loglib, phases, n_pert, n_batch):
    """Mean log10 library size of each perturbation's cells in this stratum,
    minus the gem_group-matched NTC mean of the same stratum."""
    ntc_m = is_ntc & np.isin(cell_phase, phases)
    ntc_sum = np.bincount(cell_batch[ntc_m], weights=loglib[ntc_m], minlength=n_batch)
    ntc_n = np.bincount(cell_batch[ntc_m], minlength=n_batch)
    ntc_mean = ntc_sum / np.maximum(ntc_n, 1)

    m = (~is_ntc) & np.isin(cell_phase, phases)
    psum = np.bincount(cell_pert[m], weights=loglib[m], minlength=n_pert)
    pn = np.bincount(cell_pert[m], minlength=n_pert)
    share = np.zeros((n_pert, n_batch))
    np.add.at(share, (cell_pert[m], cell_batch[m]), 1.0)
    ok = ntc_n > 0
    ref = (share[:, ok] @ ntc_mean[ok]) / np.maximum(share[:, ok].sum(1), 1e-12)
    with np.errstate(invalid="ignore"):
        return np.where(pn > 0, psum / np.maximum(pn, 1) - ref, np.nan), pn


def regress_out(Y: np.ndarray, x: np.ndarray, rows: np.ndarray) -> tuple[np.ndarray, float]:
    """Remove the per-gene least-squares component of Y along covariate x,
    fitted on `rows` only (perturbations with enough cells to be informative)."""
    Yc = Y.copy()
    xr = x[rows] - x[rows].mean()
    denom = float((xr ** 2).sum())
    if denom <= 0:
        return Yc, 0.0
    Yr = Y[rows]
    beta = (xr[:, None] * (Yr - Yr.mean(0))).sum(0) / denom
    before = float(np.nanmean(Yr ** 2))
    Yc[rows] = Yr - np.outer(xr, beta)
    after = float(np.nanmean(Yc[rows] ** 2))
    return Yc, 1.0 - after / before if before > 0 else 0.0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--line", default="RPE1")
    args = ap.parse_args()
    line = args.line
    FIGS.mkdir(parents=True, exist_ok=True)

    strata = np.load(PROC / f"{line}_strata_0b1.npz", allow_pickle=True)
    sums = np.load(PROC / f"{line}_pert_phase_sums.npz", allow_pickle=True)
    floor = np.load(PROC / f"{line}_noise_floor_0b2.npz", allow_pickle=True)

    expressed = strata["expressed"]
    pert_names = strata["pert_names"].astype(str)
    n_pert, n_batch = len(pert_names), len(strata["batches"])
    cell_pert, cell_batch = strata["cell_pert"], strata["cell_batch"].astype(int)
    cell_phase, is_ntc = strata["cell_phase"], strata["cell_is_ntc"]
    loglib = np.log10(np.maximum(strata["cell_libsize"], 1.0))
    pert_phase_sum = sums["pert_phase_sum"].astype(np.float64)
    pert_phase_n = sums["pert_phase_n"]
    ntc_bp_sum = sums["ntc_batch_phase_sum"].astype(np.float64)
    ntc_bp_n = sums["ntc_batch_phase_n"]

    # measured noise floor -> a power law per stratum
    floor_strata = floor["strata"].astype(str)
    floor_n = floor["n_cells"]
    floor_med = floor["noise_median"]
    laws, law_rows = {}, []
    for i, name in enumerate(floor_strata):
        ok = np.isfinite(floor_med[i])
        a, b, err = fit_power_law(floor_n[ok].astype(float), floor_med[i][ok])
        laws[name] = (a, b)
        law_rows.append({"stratum": name, "a": a, "b": b, "max_rel_err": err,
                         "noise_at_20": a * 20.0 ** b, "noise_at_80": a * 80.0 ** b})
    law_df = pd.DataFrame(law_rows)
    print(law_df.to_string(index=False))
    print(f"[{line}] floor follows n^b with b in "
          f"[{law_df.b.min():.3f}, {law_df.b.max():.3f}] (pure counting noise would be -0.5)\n")

    out, gate_rows, per_pert = {}, [], {}
    for scheme, defn in SCHEMES.items():
        for s_name, phases in defn.items():
            key = f"{scheme}/{s_name}"
            law_key = s_name if s_name in laws else "unstratified"

            n_ks = pert_phase_n[:, list(phases)].sum(1)
            pert_mean = pert_phase_sum[:, list(phases), :].sum(1) / np.maximum(n_ks, 1)[:, None]

            # gem_group-matched NTC reference inside this stratum
            ntc_mean_b = (ntc_bp_sum[:, list(phases), :].sum(1)
                          / np.maximum(ntc_bp_n[:, list(phases)].sum(1), 1)[:, None])
            has_ntc = ntc_bp_n[:, list(phases)].sum(1) > 0
            counts = stratum_counts(cell_pert, cell_batch, cell_phase, is_ntc, phases, n_pert, n_batch)
            w = counts[:, has_ntc].astype(np.float64)
            ref = (w @ ntc_mean_b[has_ntc]) / np.maximum(w.sum(1, keepdims=True), 1e-12)

            Y = np.log2((pert_mean[:, expressed] + EPS) / (ref[:, expressed] + EPS)).astype(np.float32)
            Y[n_ks == 0] = np.nan
            signal = np.sqrt(np.nanmean(Y ** 2, axis=1))

            dlog, _ = depth_offset(cell_pert, cell_batch, cell_phase, is_ntc, loglib,
                                   phases, n_pert, n_batch)
            rows = np.where((n_ks >= MIN_CELLS) & np.isfinite(dlog))[0]
            Y_corr, var_removed = regress_out(Y, np.nan_to_num(dlog), rows)
            signal_corr = np.sqrt(np.nanmean(Y_corr ** 2, axis=1))

            a, b = laws[law_key]
            noise = np.where(n_ks > 0, a * np.maximum(n_ks, 1).astype(float) ** b, np.nan)
            snr = signal / noise

            out[f"Y_{key}"] = Y
            out[f"Ycorr_{key}"] = Y_corr
            out[f"n_{key}"] = n_ks
            out[f"snr_{key}"] = snr.astype(np.float32)
            out[f"depth_delta_{key}"] = dlog.astype(np.float32)
            per_pert[key] = pd.DataFrame({"target": pert_names, "n_cells": n_ks, "signal": signal,
                                          "signal_depth_corrected": signal_corr,
                                          "noise_floor": noise, "snr": snr})

            powered = n_ks >= MIN_CELLS
            med_signal = float(np.nanmedian(signal[powered]))
            n_swamp = float((med_signal / a) ** (1.0 / b))
            gate_rows.append({
                "scheme": scheme, "stratum": s_name,
                "median_cells": float(np.median(n_ks)),
                "median_signal_rms_log2fc": med_signal,
                "noise_at_median_cells": float(a * max(np.median(n_ks), 1.0) ** b),
                "n_swamp": n_swamp,
                "gate_pass": bool(np.median(n_ks) > n_swamp),
                "perturbations_snr_ge_2": int(np.nansum(snr >= SNR_KEEP)),
                "perturbations_snr_ge_1": int(np.nansum(snr >= 1.0)),
                "median_snr": float(np.nanmedian(snr[powered])),
                "depth_variance_removed": var_removed,
            })

    # the unstratified target stays, as the plan requires
    n_all = pert_phase_n.sum(1)
    pert_mean_all = pert_phase_sum.sum(1) / np.maximum(n_all, 1)[:, None]
    ntc_mean_all = ntc_bp_sum.sum(1) / np.maximum(ntc_bp_n.sum(1), 1)[:, None]
    has_ntc_all = ntc_bp_n.sum(1) > 0
    counts_all = stratum_counts(cell_pert, cell_batch, cell_phase, is_ntc, (0, 1, 2), n_pert, n_batch)
    w_all = counts_all[:, has_ntc_all].astype(np.float64)
    ref_all = (w_all @ ntc_mean_all[has_ntc_all]) / np.maximum(w_all.sum(1, keepdims=True), 1e-12)
    Y_all = np.log2((pert_mean_all[:, expressed] + EPS) / (ref_all[:, expressed] + EPS)).astype(np.float32)
    signal_all = np.sqrt(np.nanmean(Y_all ** 2, axis=1))
    a, b = laws["unstratified"]
    noise_all = np.where(n_all > 0, a * np.maximum(n_all, 1).astype(float) ** b, np.nan)
    gate_rows.append({
        "scheme": "none", "stratum": "unstratified",
        "median_cells": float(np.median(n_all)),
        "median_signal_rms_log2fc": float(np.nanmedian(signal_all[n_all >= MIN_CELLS])),
        "noise_at_median_cells": float(a * np.median(n_all) ** b),
        "n_swamp": float((np.nanmedian(signal_all[n_all >= MIN_CELLS]) / a) ** (1.0 / b)),
        "gate_pass": bool(np.median(n_all) > (np.nanmedian(signal_all[n_all >= MIN_CELLS]) / a) ** (1.0 / b)),
        "perturbations_snr_ge_2": int(np.nansum(signal_all / noise_all >= SNR_KEEP)),
        "perturbations_snr_ge_1": int(np.nansum(signal_all / noise_all >= 1.0)),
        "median_snr": float(np.nanmedian((signal_all / noise_all)[n_all >= MIN_CELLS])),
        "depth_variance_removed": float("nan"),
    })
    out["Y_unstratified"] = Y_all
    out["n_unstratified"] = n_all
    out["snr_unstratified"] = (signal_all / noise_all).astype(np.float32)

    gate_df = pd.DataFrame(gate_rows)
    print(gate_df.to_string(index=False))

    # stratum fractions and their shift, for both schemes
    w_pert, w_ctrl = strata["w_pert"], strata["w_ctrl"]
    out["w_pert_phase3"], out["w_ctrl_phase3"] = w_pert, w_ctrl
    out["dw_phase3"] = (w_pert - w_ctrl).astype(np.float32)
    w2_pert = np.stack([w_pert[:, 0], w_pert[:, 1:].sum(1)], 1)
    w2_ctrl = np.stack([w_ctrl[:, 0], w_ctrl[:, 1:].sum(1)], 1)
    out["w_pert_cycle2"], out["w_ctrl_cycle2"] = w2_pert.astype(np.float32), w2_ctrl.astype(np.float32)
    out["dw_cycle2"] = (w2_pert - w2_ctrl).astype(np.float32)

    # ---- what the gate leaves us with -------------------------------------
    # In RPE1 neither scheme survives (see reports/gates.md): per-stratum gene
    # means need cells that screen does not have, and merging S+G2M does not
    # rescue it -- the merged stratum's own signal is weaker, so its n_swamp
    # rises faster than its cell count. K562_essential has ~1.7x the cells per
    # perturbation and clears the gate for S, G2M and cycling, but retains
    # fewer perturbations at SNR >= 2 than the unstratified target does, so the
    # target below is the primary one in both lines. The composition itself is
    # estimated from
    # CELL COUNTS, not per-gene means, and 0b.1 showed it clears its multinomial
    # floor for 87% of perturbations. So the affordable route is to subtract the
    # measured compositional term from the unstratified target instead of
    # splitting the target:
    #
    #   Y_corrected = Y_unstratified - log2( sum_s w_pert,s x_s / sum_s w_ctrl,s x_s )
    #
    # and the noise that subtraction injects is measured by resampling w from
    # the multinomial at each perturbation's own cell count.
    x_s = strata["x_s"].astype(np.float64)[:, expressed]
    comp = np.log2((w_pert.astype(np.float64) @ x_s + EPS)
                   / (w_ctrl.astype(np.float64) @ x_s + EPS)).astype(np.float32)
    Y_corr_all = Y_all - comp
    signal_corr_all = np.sqrt(np.nanmean(Y_corr_all ** 2, axis=1))

    # w_ctrl rests on every NTC cell in the screen (11,485 in RPE1, 10,691 in
    # K562_essential), so its own multinomial spread (~0.004 per fraction) is an
    # order below w_pert's at a median of tens of cells per perturbation;
    # only w_pert is resampled.
    rng = np.random.default_rng(0)
    p_pert = np.asarray(w_pert, dtype=np.float64)
    p_pert = p_pert / np.maximum(p_pert.sum(1, keepdims=True), 1e-12)
    p_pert[:, -1] = np.maximum(0.0, 1.0 - p_pert[:, :-1].sum(1))     # exact for multinomial()
    w_ctrl64 = np.asarray(w_ctrl, dtype=np.float64)
    dev_sq = np.zeros(n_pert, dtype=np.float64)
    draws = 20
    for _ in range(draws):
        wp = np.empty_like(p_pert)
        for k in range(n_pert):
            n = int(max(n_all[k], 1))
            wp[k] = rng.multinomial(n, p_pert[k]) / n
        c = np.log2((wp @ x_s + EPS) / (w_ctrl64 @ x_s + EPS))
        dev_sq += np.nanmean((c - comp) ** 2, axis=1)
    comp_noise = np.sqrt(dev_sq / draws)
    total_noise = np.sqrt(noise_all ** 2 + comp_noise ** 2)
    snr_corr = signal_corr_all / total_noise

    from scipy import stats as _st
    ok_c = (n_all >= MIN_CELLS) & np.isfinite(signal_corr_all)
    tv = strata["tv"]
    correction = {
        "median_signal_before": float(np.nanmedian(signal_all[ok_c])),
        "median_signal_after": float(np.nanmedian(signal_corr_all[ok_c])),
        "median_comp_noise_injected": float(np.median(comp_noise[ok_c])),
        "median_floor": float(np.median(noise_all[ok_c])),
        "median_snr_before": float(np.nanmedian((signal_all / noise_all)[ok_c])),
        "median_snr_after": float(np.nanmedian(snr_corr[ok_c])),
        "perturbations_snr_ge_2_before": int(np.nansum((signal_all / noise_all)[ok_c] >= SNR_KEEP)),
        "perturbations_snr_ge_2_after": int(np.nansum(snr_corr[ok_c] >= SNR_KEEP)),
        "spearman_tv_vs_signal_before": float(_st.spearmanr(tv[ok_c], signal_all[ok_c]).statistic),
        "spearman_tv_vs_signal_after": float(_st.spearmanr(tv[ok_c], signal_corr_all[ok_c]).statistic),
    }
    # ---- is the response weak, or concentrated? ---------------------------
    # RMS over all 8,744 genes is a harsh summary: a response carried by a few
    # hundred genes can sit near the floor on that metric and still be real.
    # The per-gene floor 0b.2 stored answers it directly: count the genes each
    # perturbation moves past twice its own gene's noise SD, scaled from the
    # reference cell count by the sqrt(n) law the floor was shown to follow.
    pg_strata = floor["per_gene_strata"].astype(str)
    pg_n = floor["per_gene_n"]
    ref_i, ref_j = int(np.where(pg_strata == "unstratified")[0][0]), int(np.argmax(pg_n))
    sd_ref, n_ref = floor["per_gene_sd"][ref_i, ref_j], float(pg_n[ref_j])
    scale = np.sqrt(n_ref / np.maximum(n_all, 1).astype(float))[:, None]
    thresh = 2.0 * sd_ref[None, :] * scale
    detected = np.nansum(np.abs(Y_all) > thresh, axis=1)
    detected_corr = np.nansum(np.abs(Y_corr_all) > thresh, axis=1)
    null_hits = float(floor["null_hits_2sd"][ref_i, ref_j])
    top = signal_all >= np.nanquantile(signal_all[ok_c], 0.9)
    detection = {
        "per_gene_floor_reference_cells": n_ref,
        "null_genes_past_2sd_measured": null_hits,
        "median_genes_detected_above_null": float(np.median(detected[ok_c])) - null_hits,
        "median_genes_detected": float(np.median(detected[ok_c])),
        "median_genes_detected_top_decile": float(np.median(detected[ok_c & top])),
        "median_genes_detected_after_correction": float(np.median(detected_corr[ok_c])),
        "perturbations_above_null": int((detected[ok_c] > null_hits).sum()),
        "perturbations_2x_null": int((detected[ok_c] > 2 * null_hits).sum()),
        "n_powered_perturbations": int(ok_c.sum()),
    }
    out["genes_detected_unstratified"] = detected.astype(np.int32)
    out["genes_detected_corrected"] = detected_corr.astype(np.int32)
    print(json.dumps(correction, indent=1))
    print(json.dumps(detection, indent=1))
    out["Y_corrected_unstratified"] = Y_corr_all
    out["comp_term_unstratified"] = comp
    out["comp_noise_unstratified"] = comp_noise.astype(np.float32)
    out["snr_corrected_unstratified"] = snr_corr.astype(np.float32)

    # The gate outcome is line-specific -- RPE1 passes only G1, K562 passes
    # everything but G1 -- so state what was measured rather than a fixed verdict.
    passed = [f"{r['scheme']}/{r['stratum']}" for r in gate_rows
              if r["gate_pass"] and r["scheme"] != "none"]
    failed = [f"{r['scheme']}/{r['stratum']}" for r in gate_rows
              if not r["gate_pass"] and r["scheme"] != "none"]
    chosen = ("none: GATE 0b passes for [" + ", ".join(passed) + "] and fails for ["
              + ", ".join(failed) + "]; the unstratified target with the compositional "
              "term subtracted is carried as primary either way, because no stratum "
              "beats it on perturbations retained at SNR >= 2")
    summary = {
        "line": line,
        "n_perturbations": int(n_pert),
        "n_genes": int(expressed.sum()),
        "pseudocount_cp10k": EPS,
        "snr_keep_threshold": SNR_KEEP,
        "noise_power_law": law_df.to_dict("records"),
        "gate_0b": gate_df.to_dict("records"),
        "chosen_scheme": chosen,
        "composition_correction": correction,
        "per_gene_detection": detection,
    }
    print(json.dumps({k: v for k, v in summary.items() if k not in ("noise_power_law", "gate_0b")}, indent=1))

    PROC.mkdir(exist_ok=True)
    np.savez_compressed(PROC / f"{line}_stratified_targets_0b3.npz",
                        pert_names=pert_names, var_symbols=strata["var_symbols"][expressed],
                        schemes=np.asarray(list(SCHEMES)), chosen_scheme=np.asarray(chosen), **out)
    gate_df.to_csv(REPORTS / f"stage0b3_{line}_gate.csv", index=False, float_format="%.4f")
    for key, df in per_pert.items():
        fn = key.replace("/", "_").replace(" ", "").replace("(", "").replace(")", "").replace("+", "")
        df.to_csv(REPORTS / f"stage0b3_{line}_{fn}.csv", index=False, float_format="%.4f")
    with open(REPORTS / f"stage0b3_{line}_summary.json", "w") as fh:
        json.dump(summary, fh, indent=1, default=str)
    make_figure(line, per_pert, law_df, gate_df)
    print(f"wrote reports/stage0b3_{line}_summary.json, reports/stage0b3_{line}_gate.csv, "
          f"reports/figs/stage0b3_{line}.png, data/proc/{line}_stratified_targets_0b3.npz")


def make_figure(line, per_pert, law_df, gate_df):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    ink, muted, grid = "#1a1a19", "#6b6a63", "#e6e5df"
    colors = {"phase3/G1": "#2a78d6", "phase3/S": "#eb6834", "phase3/G2M": "#2f9e6f",
              "cycle2/G1": "#2a78d6", "cycle2/cycling (S+G2M)": "#8b5cf6"}
    plt.rcParams.update({"font.size": 9, "axes.edgecolor": grid, "axes.labelcolor": ink,
                         "xtick.color": muted, "ytick.color": muted,
                         "axes.spines.top": False, "axes.spines.right": False})
    fig, axes = plt.subplots(1, 2, figsize=(9.5, 3.6), facecolor="#fcfcfb")
    for ax in axes:
        ax.set_facecolor("#fcfcfb")
        ax.grid(True, color=grid, linewidth=0.6)
        ax.set_axisbelow(True)

    ax = axes[0]
    n_grid = np.logspace(np.log10(5), np.log10(400), 60)
    for key in ["phase3/S", "cycle2/cycling (S+G2M)", "phase3/G1"]:
        df = per_pert[key]
        ok = df.n_cells >= MIN_CELLS
        ax.scatter(df.n_cells[ok], df.signal[ok], s=4, alpha=0.35, linewidths=0,
                   color=colors[key], label=key)
    law = law_df.set_index("stratum")
    ax.plot(n_grid, law.loc["unstratified", "a"] * n_grid ** law.loc["unstratified", "b"],
            color=ink, linewidth=2, label="noise floor (measured)")
    ax.plot(n_grid, 2 * law.loc["unstratified", "a"] * n_grid ** law.loc["unstratified", "b"],
            color=ink, linewidth=1, linestyle="--", label="2 x floor (keep threshold)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("cells in the stratum")
    ax.set_ylabel("response magnitude (RMS log2FC)")
    ax.set_title(f"{line}: per-stratum signal against the floor", loc="left", color=ink)
    ax.legend(frameon=False, fontsize=7)

    ax = axes[1]
    g = gate_df[gate_df.scheme != "none"]
    labels = [f"{r.scheme}\n{r.stratum}" for r in g.itertuples()]
    ax.bar(labels, g.perturbations_snr_ge_2, color="#2a78d6", alpha=0.9)
    ax.set_ylabel("perturbations kept (signal >= 2 x floor)")
    ax.set_title("what each stratum scheme retains", loc="left", color=ink)
    ax.tick_params(axis="x", labelsize=7)
    fig.tight_layout()
    fig.savefig(FIGS / f"stage0b3_{line}.png", dpi=150)


if __name__ == "__main__":
    main()
