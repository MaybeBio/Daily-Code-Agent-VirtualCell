"""Interactive CPU-only Streamlit dashboard for CellRank-UQ."""

from __future__ import annotations

from pathlib import Path
import sys

import numpy as np
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st

REPO_ROOT = Path(__file__).resolve().parents[1]
SRC_DIR = REPO_ROOT / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from cellrank_uq.metrics import hit_rate_at_k, ndcg_at_k
from cellrank_uq.paths import ASSETS_DIR, DATA_DIR
from cellrank_uq.reranker import TARGET_PATHWAY_GENES, rerank_candidates

st.set_page_config(
    page_title="CellRank-UQ | CellGemma Re-Ranker",
    page_icon="🧬",
    layout="wide",
)


@st.cache_data
def load_candidates() -> pd.DataFrame:
    """Load precomputed 90-drug Track A + Track B candidate predictions."""
    return pd.read_parquet(DATA_DIR / "evaluated_candidates.parquet")


@st.cache_data
def load_benchmark_metrics() -> pd.DataFrame:
    """Load Track A benchmark and ablation comparison metrics."""
    return pd.read_csv(DATA_DIR / "benchmark_metrics.csv")


def _compute_live_track_a_metrics(
    base_df: pd.DataFrame,
    w1: float,
    w2: float,
    w3: float,
    w4: float,
    filter_pains: bool,
    t_thresh: float,
) -> tuple[float, float]:
    """Evaluate live NDCG@10 and Hit Rate@10 on Track A under current weights."""
    track_a = base_df[base_df["track"] == "track_a"].copy().reset_index(drop=True)
    ranked_a = rerank_candidates(
        track_a,
        w1=w1,
        w2=w2,
        w3=w3,
        w4=w4,
        filter_pains=filter_pains,
        tanimoto_threshold=t_thresh,
    )
    score_map = dict(zip(ranked_a["drug_id"], ranked_a["score_final"]))
    min_score = float(ranked_a["score_final"].min()) if not ranked_a.empty else 0.0
    scores = np.array(
        [score_map.get(did, min_score - 1.0) for did in track_a["drug_id"]],
        dtype=np.float64,
    )
    y_true = track_a["true_pathway_lfc"].to_numpy(dtype=np.float64)
    is_hit = track_a["is_hit"].to_numpy(dtype=bool)
    return ndcg_at_k(y_true, scores, k=10), hit_rate_at_k(is_hit, scores, k=10)


def main() -> None:
    st.title("CellRank-UQ — Uncertainty- & Applicability-Domain-Aware Re-Ranker for CellGemma")
    st.caption(
        f"Target Signature (A549 ER/Proteostasis Stress, 10 genes): `{' '.join(TARGET_PATHWAY_GENES)}` "
        "| Multi-seed Stage 1 (`M=3`, seeds 42/43/44) + CPU `ExpressionDecoder('tahoe')`"
    )
    st.warning(
        "**Research Use Only:** CellRank-UQ is built exclusively for virtual screening and perturbation "
        "experiment hypothesis prioritization. It is NOT intended for clinical diagnosis, medical "
        "decision-making, or patient treatment."
    )

    candidates_df = load_candidates()
    metrics_df = load_benchmark_metrics()

    # Sidebar Controls
    st.sidebar.header("Multi-Objective Weights & Filters")
    w1 = st.sidebar.slider("w1 — Efficacy (eff_z)", 0.0, 2.0, 1.00, 0.05)
    w2 = st.sidebar.slider("w2 — Uncertainty Penalty (P_unc)", 0.0, 1.5, 0.35, 0.05)
    w3 = st.sidebar.slider("w3 — Applicability Domain (P_AD)", 0.0, 4.0, 0.35, 0.05)
    w4 = st.sidebar.slider("w4 — Developability (S_dev)", 0.0, 1.0, 0.20, 0.05)
    t_thresh = st.sidebar.slider(
        "AD Tanimoto Threshold (T_max)",
        min_value=0.10,
        max_value=0.80,
        value=0.40,
        step=0.05,
        help="Molecules with Morgan r=2 (2048-bit) Max Tanimoto < T_max against Tahoe-100M are flagged OOD.",
    )
    filter_pains = st.sidebar.checkbox("Hard-filter RDKit PAINS alerts", value=True)

    pool_choice = st.sidebar.selectbox(
        "Candidate Pool",
        [
            "Combined (Track A + Track B, n=90)",
            "Track A Only (Tahoe-100M A549, n=60)",
            "Track B Only (Unseen FDA OOD, n=30)",
        ],
    )
    pareto_only = st.sidebar.checkbox("Show Pareto Frontier (Front 1) only", value=False)
    ood_only = st.sidebar.checkbox("Show OOD candidates only", value=False)

    if pool_choice.startswith("Track A"):
        pool_df = candidates_df[candidates_df["track"] == "track_a"].copy()
    elif pool_choice.startswith("Track B"):
        pool_df = candidates_df[candidates_df["track"] == "track_b"].copy()
    else:
        pool_df = candidates_df.copy()

    flagged_pains = sorted(
        pool_df.loc[pool_df["pains_alert"].astype(bool), "drug_name"].tolist()
    )
    st.sidebar.caption(
        f"PAINS alerts in selected pool ({len(flagged_pains)}): "
        f"{', '.join(flagged_pains) if flagged_pains else 'None'}"
    )

    ranked_df = rerank_candidates(
        pool_df,
        w1=w1,
        w2=w2,
        w3=w3,
        w4=w4,
        filter_pains=filter_pains,
        tanimoto_threshold=t_thresh,
    )

    display_df = ranked_df.copy()
    if pareto_only:
        display_df = display_df[display_df["is_pareto_optimal"]]
    if ood_only:
        display_df = display_df[display_df["is_ood"]]
    display_df = display_df.reset_index(drop=True)
    display_df.insert(0, "rank", np.arange(1, len(display_df) + 1))

    top10_live = ranked_df.head(10)
    ndcg10_live, hit10_live = _compute_live_track_a_metrics(
        candidates_df, w1, w2, w3, w4, filter_pains, t_thresh
    )

    # Top KPI Strip
    k1, k2, k3, k4, k5, k6 = st.columns(6)
    k1.metric("Retained Candidates", f"{len(ranked_df)} / {len(pool_df)}")
    k2.metric("Top-10 OOD Count", f"{int(top10_live['is_ood'].sum())} / {len(top10_live)}")
    k3.metric(
        "Top-10 Track B Count",
        f"{int((top10_live['track'] == 'track_b').sum())} / {len(top10_live)}",
    )
    k4.metric("Pareto Front 1 Size", f"{int(ranked_df['is_pareto_optimal'].sum())}")
    k5.metric("Live Track A NDCG@10", f"{ndcg10_live:.3f}")
    k6.metric("Live Track A Hit@10", f"{hit10_live:.3f}")

    tab1, tab2, tab3, tab4 = st.tabs(
        [
            "Top-10 & Ranked Candidates",
            "Pareto Frontier & AD Audit",
            "Track B OOD Warning Inspector",
            "Track A Benchmark & Ablation",
        ]
    )

    # Tab 1: Ranked Table
    with tab1:
        st.subheader("Live Re-Ranked Top-10 Candidates")
        cols_to_show = [
            "rank",
            "drug_name",
            "track",
            "moa_or_indication",
            "score_final",
            "eff_z",
            "p_unc",
            "ad_penalty",
            "dev_score",
            "max_tanimoto",
            "is_ood",
            "all_seeds_zero_residual",
            "pains_alert",
            "brenk_alert",
            "qed",
            "sa_score",
            "pareto_front",
            "true_pathway_lfc",
            "is_hit",
        ]
        present_cols = [c for c in cols_to_show if c in display_df.columns]
        format_map = {
            "score_final": "{:.3f}",
            "eff_z": "{:.3f}",
            "p_unc": "{:.3f}",
            "ad_penalty": "{:.3f}",
            "dev_score": "{:.3f}",
            "max_tanimoto": "{:.3f}",
            "qed": "{:.3f}",
            "sa_score": "{:.2f}",
            "true_pathway_lfc": "{:.3f}",
        }
        top10_view = display_df[present_cols].head(10)
        st.dataframe(
            top10_view.style.format(
                {k: v for k, v in format_map.items() if k in present_cols},
                na_rep="—",
            ),
            width="stretch",
            hide_index=True,
        )

        with st.expander(f"Full Ranked Table ({len(display_df)} rows)", expanded=False):
            st.dataframe(
                display_df[present_cols].style.format(
                    {k: v for k, v in format_map.items() if k in present_cols},
                    na_rep="—",
                ),
                width="stretch",
                hide_index=True,
            )

        st.download_button(
            label="Download Ranked Candidates (CSV)",
            data=display_df[present_cols].to_csv(index=False).encode("utf-8"),
            file_name="cellrank_uq_ranked_candidates.csv",
            mime="text/csv",
        )

    # Tab 2: Pareto & AD Charts
    with tab2:
        c1, c2 = st.columns(2)
        plot_df = ranked_df.copy()
        plot_df["combined_risk"] = 0.5 * plot_df["p_unc"] + 0.5 * plot_df["ad_penalty"]

        with c1:
            fig_pareto = px.scatter(
                plot_df,
                x="combined_risk",
                y="eff_z",
                color="track",
                symbol="is_pareto_optimal",
                hover_name="drug_name",
                hover_data={
                    "moa_or_indication": True,
                    "score_final": ":.3f",
                    "max_tanimoto": ":.3f",
                    "p_unc": ":.3f",
                    "ad_penalty": ":.3f",
                    "qed": ":.3f",
                    "sa_score": ":.2f",
                    "all_seeds_zero_residual": True,
                    "pareto_front": True,
                },
                color_discrete_map={"track_a": "#2563eb", "track_b": "#dc2626"},
                title="Efficacy (eff_z) vs. Combined Uncertainty & AD Risk",
                labels={
                    "combined_risk": "Combined Risk Penalty (0.5 P_unc + 0.5 P_AD)",
                    "eff_z": "Normalized Efficacy (eff_z, clipped Z-score)",
                },
            )
            pareto_pts = plot_df[plot_df["is_pareto_optimal"]]
            if not pareto_pts.empty:
                fig_pareto.add_trace(
                    go.Scatter(
                        x=pareto_pts["combined_risk"],
                        y=pareto_pts["eff_z"],
                        mode="markers",
                        name="Pareto Front 1",
                        marker=dict(
                            size=13,
                            color="rgba(0,0,0,0)",
                            line=dict(width=2, color="#16a34a"),
                        ),
                        text=pareto_pts["drug_name"],
                        hoverinfo="skip",
                    )
                )
            st.plotly_chart(fig_pareto, width="stretch")

        with c2:
            fig_hist = px.histogram(
                plot_df,
                x="max_tanimoto",
                color="track",
                nbins=20,
                barmode="overlay",
                opacity=0.65,
                color_discrete_map={"track_a": "#2563eb", "track_b": "#dc2626"},
                title="Applicability Domain Audit (Max Tanimoto vs. Tahoe-100M)",
                labels={
                    "max_tanimoto": "Max Tanimoto Similarity (Morgan r=2, 2048-bit)",
                    "count": "Drug Count",
                },
            )
            fig_hist.add_vline(
                x=t_thresh,
                line_dash="dash",
                line_color="#111827",
                annotation_text=f"AD Threshold ({t_thresh:.2f})",
                annotation_position="top right",
            )
            st.plotly_chart(fig_hist, width="stretch")

    # Tab 3: Track B OOD Inspector
    with tab3:
        st.subheader("Naive CellGemma (M=1) vs. Live CellRank-UQ Top-10")
        naive_df = pool_df.sort_values("raw_m1_eff", ascending=False).copy()
        naive_df["is_ood_thresh"] = naive_df["max_tanimoto"] < t_thresh
        naive_top10 = naive_df.head(10)
        uq_top10 = ranked_df.head(10)

        col_a, col_b = st.columns(2)
        with col_a:
            st.markdown("**Naive `Raw CellGemma (M=1)` Top-10**")
            st.write(
                f"OOD (`T_max < {t_thresh:.2f}`): **{int(naive_top10['is_ood_thresh'].sum())}/10** | "
                f"Track B: **{int((naive_top10['track'] == 'track_b').sum())}/10** | "
                f"PAINS: **{int(naive_top10['pains_alert'].sum())}/10**"
            )
            st.dataframe(
                naive_top10[
                    ["drug_name", "track", "raw_m1_eff", "max_tanimoto", "pains_alert"]
                ].style.format({"raw_m1_eff": "{:.4f}", "max_tanimoto": "{:.3f}"}),
                width="stretch",
                hide_index=True,
            )

        with col_b:
            st.markdown("**Live `CellRank-UQ` Top-10**")
            st.write(
                f"OOD (`T_max < {t_thresh:.2f}`): **{int(uq_top10['is_ood'].sum())}/10** | "
                f"Track B: **{int((uq_top10['track'] == 'track_b').sum())}/10** | "
                f"PAINS: **{int(uq_top10['pains_alert'].sum())}/10**"
            )
            st.dataframe(
                uq_top10[
                    ["drug_name", "track", "score_final", "max_tanimoto", "p_unc", "ad_penalty"]
                ].style.format(
                    {
                        "score_final": "{:.3f}",
                        "max_tanimoto": "{:.3f}",
                        "p_unc": "{:.3f}",
                        "ad_penalty": "{:.3f}",
                    }
                ),
                width="stretch",
                hide_index=True,
            )

        st.divider()
        st.subheader("Track B Unseen FDA OOD Penalty Breakdown & Single-Drug Inspector")
        tb_ranked = ranked_df[ranked_df["track"] == "track_b"].copy()
        if not tb_ranked.empty:
            st.dataframe(
                tb_ranked[
                    [
                        "drug_name",
                        "moa_or_indication",
                        "raw_m1_eff",
                        "mu_eff",
                        "max_tanimoto",
                        "ad_penalty",
                        "p_unc",
                        "dev_score",
                        "score_final",
                        "all_seeds_zero_residual",
                    ]
                ].style.format(
                    {
                        "raw_m1_eff": "{:.4f}",
                        "mu_eff": "{:.4f}",
                        "max_tanimoto": "{:.3f}",
                        "ad_penalty": "{:.3f}",
                        "p_unc": "{:.3f}",
                        "dev_score": "{:.3f}",
                        "score_final": "{:.3f}",
                    }
                ),
                width="stretch",
                hide_index=True,
            )
        else:
            st.info("No Track B entries in the currently selected pool.")

        if not ranked_df.empty:
            selected_drug = st.selectbox(
                "Inspect Drug Details",
                ranked_df["drug_name"].tolist(),
            )
            row = ranked_df[ranked_df["drug_name"] == selected_drug].iloc[0]
            d1, d2 = st.columns(2)
            with d1:
                st.write(f"**Track:** `{row['track']}` | **MoA / Indication:** {row['moa_or_indication']}")
                st.write(f"**Canonical SMILES:** `{row['canonical_smiles']}`")
                st.write(f"**Murcko Scaffold:** `{row['murcko_scaffold']}`")
            with d2:
                st.write(
                    f"**eff_z:** `{row['eff_z']:.3f}` | **P_unc:** `{row['p_unc']:.3f}` | "
                    f"**P_AD:** `{row['ad_penalty']:.3f}` | **S_dev:** `{row['dev_score']:.3f}`"
                )
                st.write(
                    f"**Max Tanimoto:** `{row['max_tanimoto']:.3f}` (`is_ood={bool(row['is_ood'])}`) | "
                    f"**Zero-Residual (3/3 seeds):** `{bool(row['all_seeds_zero_residual'])}`"
                )
                st.write(
                    f"**QED:** `{row['qed']:.3f}` | **SA Score:** `{row['sa_score']:.2f}` | "
                    f"**PAINS:** `{bool(row['pains_alert'])}` | **BRENK:** `{bool(row['brenk_alert'])}`"
                )

    # Tab 4: Static Benchmark & Plots
    with tab4:
        st.subheader("Track A Benchmark & Ablation Summary (Tahoe-100M A549, n=60)")
        st.dataframe(
            metrics_df.style.format(
                {
                    "ndcg_10": "{:.3f}",
                    "hit_rate_10": "{:.3f}",
                    "spearman_rho": "{:.3f}",
                    "aurc": "{:.3f}",
                    "augrc": "{:.3f}",
                    "risk_70": "{:.3f}",
                    "top10_mean_qed": "{:.3f}",
                    "top10_brenk_rate": "{:.3f}",
                    "top10_scaffold_diversity": "{:.3f}",
                }
            ),
            width="stretch",
            hide_index=True,
        )

        plot_files = [
            ("benchmark_comparison.png", "Track A Benchmark Comparison"),
            ("risk_coverage_augrc.png", "Selective Prediction Risk-Coverage Curve (AURC / AUGRC)"),
            ("pareto_and_ood_audit.png", "Pareto Frontier & Applicability Domain Audit"),
            ("w3_ood_suppression_sweep.png", "w3 AD-Penalty Sensitivity & OOD Suppression Curve"),
        ]
        for fname, caption in plot_files:
            fpath = ASSETS_DIR / fname
            if fpath.exists():
                st.image(str(fpath), caption=caption, width="stretch")


if __name__ == "__main__":
    main()
