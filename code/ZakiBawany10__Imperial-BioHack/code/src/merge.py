"""A5: merge expression scores and priors into the ranked top 100.

Usage:
    python3 src/merge.py             # Sub 1 weights -> out/submission.csv
    python3 src/merge.py --no-trend  # trend's 0.10 moves to disease
    python3 src/merge.py --variant A # -> out/variants/submission_A.csv

Variants (default output is untouched by them):
    A  reweight: clinical 0.25, specificity 0.15
    B  anchors: every gene with an IBD indication at phase >= 3 (score_clinical >= 0.75, i.e.
       (phase / 4) x 1.0 for an IBD drug-indication pair, overrides included) is forced into the
       top 100; the rest is filled by normal ranking; the 100 are ordered by their own score
    C  neutral: rows failing the 10% expression filter get 0.5 on the three RNA channels
    S2 Sub 2 (Z12): WEIGHTS_S2 (adds Geneformer knockout 0.10 and, once Finn delivers
       scores/scores_circuit.csv, the signalling circuit 0.15); tract_multiplier replaced by
       drugability v2's drug_multiplier x direction_factor (out/drugability/drugability_scores.csv);
       B's anchor rule, except direction-flagged genes (direction_factor < 1) are never anchors.
       Three hand-checked anchors are also removed (ANCHOR_DROP_HANDCHECK), and three named
       genetic positive controls (ref/genetic_controls.csv) are guaranteed a place.
       Named, hand-checked tie-breaks (ref/tiebreaks.csv) then swap a gene at the cut for the
       next one below it when the two are within max_gap on score; --no-tiebreaks skips them
       (to rebuild S2k_final and earlier).
       Named coverage swaps (ref/coverage_swaps.csv) follow, for two themes only: fibrosis/ECM and
       epithelial barrier, which had one gene each in the top 100 (MMP9, PTGER4). Each gets two named
       in-genes (FAP, TGFB1; FUT2, ERRFI1) in place of two named out-genes, taking it to 3. Other
       themes are untouched (innate_complement stays at 1, C3). No score-gap check. Swapped-in genes are confidence tier 4 and sit at the bottom of
       the top 100 in score order; --no-coverage skips them (to rebuild S2m_il1r1 and earlier).
       Fails loudly unless there are exactly 42 clinical anchors + 3 genetic controls, none of the
       excluded genes is in the top 100, smoke >= 8/9 and check_contract passes; and none of the 18 co-medication
       artefacts is in the top 100. The top 100 is then re-ordered by confidence tier (Z13);
       membership is unchanged. --order score keeps the plain score order.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

WEIGHTS = {"score_specificity": 0.20, "score_disease": 0.20, "score_trend": 0.10,
           "score_genetic": 0.30, "score_clinical": 0.20}
EXPR = ["score_specificity", "score_disease", "score_trend"]
SOFT_FACTOR = 0.85
MIN_PCT = 0.10
NEUTRAL = 0.5
ANCHOR_MIN_CLINICAL = 0.75
WEIGHTS_S2 = {"score_specificity": 0.10, "score_disease": 0.10, "score_trend": 0.05,
              "score_perturbation": 0.10, "score_circuit": 0.15,
              "score_genetic": 0.30, "score_clinical": 0.20}
PERTURBATION = Path("scores/scores_perturbation.csv")
CIRCUIT = Path("scores/scores_circuit.csv")        # Finn, S1: optional until delivered
DRUG = Path("out/drugability/drugability_scores.csv")
DRUG_COLS = ["drug_multiplier", "direction_factor", "flag_status", "best_route", "tier",
             "essential_excluded"]
# Decision 23:00: trial co-medications that inherited an IBD phase-4 record (INSTRUCTIONS.md).
CO_MEDICATION = ["ATP4A", "ATP4B", "CRBN", "CUL4A", "DDB1", "GHR", "GIPR", "GLP1R", "HMGCR", "MC2R",
                 "NCBP1", "NCBP2", "PPARA", "RBX1", "SLC5A2", "SLC6A2", "SLC6A3", "XDH"]
# Decision 01:30 (Zaki): an anchor is removed only if it was flagged in the hand-check
# (ref/direction_flags.csv) AND appears on none of our evidence lists. These two are ranked on score.
ANCHOR_DROP_HANDCHECK = ["NTSR1", "CNR1", "MS4A1"]
EXPECTED_ANCHORS_S2 = 42    # 63 (Sub 1) - 18 co-medication - 3 hand-check
# Decision 02:00 (Zaki): named genetic positive controls, one reason each. A list, not a threshold.
GENETIC_CONTROLS = Path("ref/genetic_controls.csv")
EXPECTED_GENETIC_CONTROLS = 3
# Decision 02:30 (Zaki): a near-tie at the cut goes to the gene with external evidence. Named pairs,
# one reason each; each is asserted (out-gene in the top 100, in-gene outside, gap <= max_gap,
# neither guaranteed) so a rebuild that changes the scores fails instead of swapping blindly.
TIEBREAKS = Path("ref/tiebreaks.csv")
# Decision 03:00 (Zaki): two themes, fibrosis/ECM and epithelial barrier, had one gene each in the top
# 100 (MMP9, PTGER4); each gets named in-genes (ref/coverage_swaps.csv) in place of named out-genes,
# up to COVERAGE_MIN. Only themes listed there are swapped; innate_complement (C3 only) is untouched. Unlike tie-breaks there is no
# score-gap check: the swap is for functional coverage, and it is asserted, never silent.
COVERAGE_SWAPS = Path("ref/coverage_swaps.csv")
IBD_THEMES = Path("ref/ibd_themes.csv")
COVERAGE_MIN = 3
GENETIC_CONTROLS_TIER = 2   # by the rules IL7R / RIPK2 land at 99-100; tier 2 scored better (pursued + exper AP)
SMOKE = ["TNF", "TNFSF15", "ITGA4", "IL23A", "IL12B", "JAK1", "IL6ST", "OSMR", "IL11"]
SMOKE_MIN = 8
# Immediate-early / dissociation-stress genes (van den Brink et al. 2017, Nat Methods core set).
# Enzymatic dissociation induces them ex vivo, so a knockout "hit" on them is technical: FOS was the
# top knockout hit (z 14.8, out/model_report.md). They get no perturbation credit; genetics and the
# RNA channels are unchanged.
DISSOCIATION_IEG = ["FOS", "FOSB", "JUN", "JUNB", "JUND", "EGR1", "ATF3", "IER2", "IER3", "DUSP1",
                    "ZFP36", "NR4A1", "HSPA1A", "HSPA1B"]
# Z15 item 7: the knockout needs the gene in >= 20 of the 200 target cells. Below that the model
# cannot test it, which is not evidence of no effect. Modes for such rows:
#   zero        score 0, like any other channel (decision 7, Sub 1 behaviour)
#   untestable  rows with n_cells < KO_MIN_CELLS leave the weighted sum and the gene's other
#               weights are rescaled to 1.0; rows never sent to the model still score 0
#   all         as untestable, and rows never sent to the model are treated the same way
# A tested gene with no effect keeps its 0 in every mode. Dissociation genes count as tested.
KO_MIN_CELLS = 20
KO_MISSING_MODES = ("zero", "untestable", "all")
# Z13 confidence tiers (thresholds picked by AP@100 sweep over proxy lists, src/drugability_eval.py):
#   1 clinical precedence (IBD phase >= 3) AND (atlas RNA signal OR genetic support)
#   2 strong genetics AND atlas RNA signal
#   3 clinical precedence, no RNA evidence (anchor only)
#   4 everything else (novel candidates)
# Within a tier: final_score. "Atlas RNA signal" = any of the three RNA channels > 0, i.e. the gene
# passes the 10% expression filter in its cell type and has a non-zero score.
TIER_CLINICAL = ANCHOR_MIN_CLINICAL
TIER_GENETIC_SUPPORT = 0.3
TIER_GENETIC_STRONG = 0.9
TOP_N = 100
REPORT = ["TNF", "TNFSF15", "IL23A", "IL12B", "JAK1", "ITGA4", "S1PR1", "OSMR", "IL6ST", "IL7R",
          "CXCL9", "CXCL10"]


def assert_join(left, right, key="ensembl_id", min_rate=0.9, name=""):
    rate = left[key].isin(right[key]).mean()
    print(f"[join {name}] {rate:.1%} of left keys matched")
    assert rate >= min_rate, f"join {name} matched only {rate:.1%} — check gene IDs"


def read_ids(path: str) -> set[str]:
    with open(path) as fh:
        return set(fh.read().split())


def add_cell_channel(df: pd.DataFrame, path: Path, col: str, extra: list[str] = ()) -> pd.DataFrame:
    """Left-join a per gene x cell-type channel; missing rows (untested genes) score 0."""
    if not path.exists():
        print(f"!! {path} not found: {col} = 0 for every gene (its weight ranks nothing)")
        df[col] = 0.0
        return df
    ch = pd.read_csv(path)
    bad = set(ch.cell_type) - set(df.cell_type)
    assert not bad, f"{path}: unexpected cell_type values {bad}"
    # one row per gene x cell type: keep the best (circuit may list several partners)
    ch = (ch.sort_values(col, ascending=False)
            .drop_duplicates(["ensembl_id", "cell_type"])[["ensembl_id", "cell_type", col, *extra]])
    df = df.merge(ch, on=["ensembl_id", "cell_type"], how="left", validate="many_to_one")
    hit = df[col].notna()
    df[col] = df[col].fillna(0.0)
    print(f"[{col}] {path}: {int(hit.sum()):,} of {len(df):,} gene x cell-type rows scored")
    return df


def apply_tiebreaks(best: pd.DataFrame) -> pd.DataFrame:
    """Swap each named out-gene (in the top 100) with its in-gene (outside it). Score order is kept
    in the columns; only membership of the top 100 changes. Fails loudly if a pair no longer holds."""
    tb = pd.read_csv(TIEBREAKS)
    best = best.copy()
    best["tiebreak"] = ""
    pos = {e: i for i, e in enumerate(best.ensembl_id)}
    problems = []
    for r in tb.itertuples():
        if r.in_ensembl_id not in pos or r.out_ensembl_id not in pos:
            problems.append(f"{r.in_symbol}/{r.out_symbol}: not both ranked"); continue
        i, o = pos[r.in_ensembl_id], pos[r.out_ensembl_id]
        gi, go = best.iloc[i], best.iloc[o]
        if not (o < TOP_N <= i):
            problems.append(f"{r.in_symbol} at {i + 1} / {r.out_symbol} at {o + 1}: not across the cut")
        if gi.guaranteed or go.guaranteed:
            problems.append(f"{r.in_symbol}/{r.out_symbol}: a guaranteed gene cannot be tie-broken")
        gap = go.final_score - gi.final_score
        if not 0 <= gap <= r.max_gap:
            problems.append(f"{r.in_symbol}/{r.out_symbol}: score gap {gap:.4f} not in [0, {r.max_gap}]")
        if problems:
            continue
        idx = best.index.tolist()
        idx[i], idx[o] = idx[o], idx[i]
        best = best.loc[idx].reset_index(drop=True)
        pos = {e: k for k, e in enumerate(best.ensembl_id)}
        best.loc[pos[r.in_ensembl_id], "tiebreak"] = "in"
        best.loc[pos[r.out_ensembl_id], "tiebreak"] = "out"
        print(f"tie-break: {r.in_symbol} ({gi.final_score:.4f}) in, {r.out_symbol} "
              f"({go.final_score:.4f}) out, gap {gap:.4f}")
    if problems:
        raise SystemExit("TIE-BREAK FAILED:\n  " + "\n  ".join(problems))
    return best


def apply_coverage(best: pd.DataFrame) -> pd.DataFrame:
    """Named coverage swaps for the themes in COVERAGE_SWAPS (fibrosis/ECM, epithelial barrier), each
    applied only while that theme is under COVERAGE_MIN genes in the top 100. In-genes go to the
    bottom of the top 100 (score order); out-genes go to the head of ranks 101+ (score order).
    Fails loudly if an in-gene is unranked or already in, or an out-gene is not in the top 100."""
    sw = pd.read_csv(COVERAGE_SWAPS)
    themes = pd.read_csv(IBD_THEMES)
    best = best.copy()
    best["coverage"] = ""
    top = set(best.head(TOP_N).symbol)
    count = {t: len(set(g.symbol) & top) for t, g in themes.groupby("theme")}
    theme_genes = set(themes.symbol)
    pos = {g: i for i, g in enumerate(best.symbol)}
    problems = []
    if best.symbol.duplicated().any():
        problems.append("symbols are not unique in the ranking")
    for r in sw.itertuples():
        if r.theme not in count:
            problems.append(f"{r.in_symbol}/{r.out_symbol}: theme {r.theme} not in {IBD_THEMES}")
        if r.in_symbol not in pos:
            problems.append(f"in-gene {r.in_symbol} is not in the ranking")
        elif pos[r.in_symbol] < TOP_N:
            problems.append(f"in-gene {r.in_symbol} is already in the top {TOP_N} (rank {pos[r.in_symbol] + 1})")
        if r.out_symbol not in pos or pos[r.out_symbol] >= TOP_N:
            problems.append(f"out-gene {r.out_symbol} is not in the top {TOP_N}")
        else:
            go = best.iloc[pos[r.out_symbol]]
            if go.guaranteed or (go.get("tiebreak", "") == "in"):
                problems.append(f"out-gene {r.out_symbol} is guaranteed or a tie-break gene")
        if r.out_symbol in theme_genes:
            problems.append(f"out-gene {r.out_symbol} is itself in {IBD_THEMES}")
    if sw.in_symbol.duplicated().any() or sw.out_symbol.duplicated().any():
        problems.append("an in- or out-gene is listed twice")
    if problems:
        raise SystemExit("COVERAGE SWAP FAILED:\n  " + "\n  ".join(problems))
    todo = sw[sw.theme.map(count) < COVERAGE_MIN]
    for t in sorted(set(sw.theme) - set(todo.theme)):
        print(f"coverage: {t} has {count[t]} genes in the top {TOP_N} (>= {COVERAGE_MIN}), no swap")
    if todo.empty:
        return best
    ins, outs = set(todo.in_symbol), set(todo.out_symbol)
    head, tail = best.head(TOP_N), best.iloc[TOP_N:]
    in_rows = tail[tail.symbol.isin(ins)].sort_values("final_score", ascending=False, kind="stable")
    out_rows = head[head.symbol.isin(outs)].sort_values("final_score", ascending=False, kind="stable")
    best = pd.concat([head[~head.symbol.isin(outs)], in_rows, out_rows,
                      tail[~tail.symbol.isin(ins)]]).reset_index(drop=True)
    best.loc[best.symbol.isin(ins), "coverage"] = "in"
    best.loc[best.symbol.isin(outs), "coverage"] = "out"
    for r in todo.itertuples():
        gi, go = best[best.symbol == r.in_symbol].iloc[0], best[best.symbol == r.out_symbol].iloc[0]
        print(f"coverage: {r.theme} ({count[r.theme]} genes): {r.in_symbol} ({gi.final_score:.4f}) in, "
              f"{r.out_symbol} ({go.final_score:.4f}) out")
    assert len(set(best.head(TOP_N).symbol)) == TOP_N
    return best


def build_ranking(weights: dict[str, float], neutral_missing: bool = False,
                  anchors: bool = False, drug: bool = False, ko_missing: str = "zero",
                  tiebreaks: bool = False, coverage: bool = False) -> pd.DataFrame:
    """One row per surviving gene, best first, with the winning cell type.

    drug=True (Sub 2): drug_multiplier x direction_factor replaces tract_multiplier, and
    direction-flagged genes cannot be anchors."""
    expr = pd.read_csv("scores/scores_expression.csv")
    priors = pd.read_csv("scores/scores_priors.csv")

    # priors are protein-coding only, so check the join where it matters: genes with evidence
    for col in ["score_genetic", "score_clinical"]:
        assert_join(priors[priors[col] > 0], expr, name=f"{col}>0 -> expression")

    # use the HGNC symbol from priors; atlas symbols are older
    df = expr.rename(columns={"symbol": "atlas_symbol"}).merge(
        priors, on="ensembl_id", how="inner", validate="many_to_one")

    black = read_ids("scores/blacklist.txt")
    soft = read_ids("ref/soft_downweight.txt")
    n0 = df.ensembl_id.nunique()
    df = df[~df.ensembl_id.isin(black)]
    n1 = df.ensembl_id.nunique()
    df = df[df.tract_class != "none"].copy()
    print(f"genes: {n0:,} joined, {n0 - n1:,} blacklisted, "
          f"{n1 - df.ensembl_id.nunique():,} not tractable, {df.ensembl_id.nunique():,} ranked")

    if "score_perturbation" in weights:
        df = add_cell_channel(df, PERTURBATION, "score_perturbation", extra=["n_cells"])
        df["ko_status"] = np.select([df.n_cells >= KO_MIN_CELLS, df.n_cells.notna()],
                                    ["tested", "untestable"], "not_sent")
        df = df.rename(columns={"n_cells": "ko_n_cells"})
        print("[score_perturbation] gene x cell-type rows:", df.ko_status.value_counts().to_dict())
        ieg = df.symbol.isin(DISSOCIATION_IEG) & (df.score_perturbation > 0)
        print(f"[score_perturbation] zeroed for {int(ieg.sum())} dissociation-stress gene x cell-type "
              f"rows: {sorted(df.loc[ieg, 'symbol'].unique())}")
        df.loc[ieg, "score_perturbation"] = 0.0
    if "score_circuit" in weights:
        df = add_cell_channel(df, CIRCUIT, "score_circuit", extra=["partner_symbol", "direction"])
    if drug:
        dr = pd.read_csv(DRUG, usecols=["ensembl_id", *DRUG_COLS])
        n_before = df.ensembl_id.nunique()
        df = df.merge(dr, on="ensembl_id", how="left", validate="many_to_one")
        assert df.drug_multiplier.notna().all(), f"{DRUG} is missing genes: rebuild src/drugability.py"
        df = df[df.drug_multiplier > 0].copy()
        print(f"drugability v2: {n_before - df.ensembl_id.nunique():,} more genes dropped "
              f"(no tier / undrugged essential), {df.ensembl_id.nunique():,} ranked")
        df["multiplier"] = df.drug_multiplier * df.direction_factor
    else:
        df["multiplier"] = df.tract_multiplier

    if neutral_missing:
        low = df.pct_expressing < MIN_PCT
        df.loc[low, EXPR] = NEUTRAL
        print(f"neutral {NEUTRAL} on RNA channels for {int(low.sum()):,} gene x cell-type rows")

    weighted = sum(df[col] * w for col, w in weights.items())
    assert ko_missing in KO_MISSING_MODES, ko_missing
    if ko_missing != "zero" and "score_perturbation" in weights:
        out = {"untestable": ["untestable"], "all": ["untestable", "not_sent"]}[ko_missing]
        excl = df.ko_status.isin(out)
        assert (df.loc[excl, "score_perturbation"] == 0).all(), "excluded knockout rows carry a score"
        w_ko = weights["score_perturbation"]
        weighted = np.where(excl, weighted / (sum(weights.values()) - w_ko) * sum(weights.values()), weighted)
        print(f"[score_perturbation] ko_missing={ko_missing}: {int(excl.sum()):,} rows out of the sum, "
              f"other weights rescaled")
    df["soft_downweighted"] = df.ensembl_id.isin(soft).astype(int)
    df["final_score"] = (weighted * df.multiplier
                         * np.where(df.soft_downweighted == 1, SOFT_FACTOR, 1.0))

    spread = df.groupby("ensembl_id").final_score.transform("nunique")
    best = (df.sort_values(["final_score", "pct_expressing", "cell_type"],
                           ascending=[False, False, True])
              .drop_duplicates("ensembl_id").copy())
    # both cell types equal means no expression signal decided it
    best.loc[spread.loc[best.index] == 1, "cell_type"] = "tie"
    best = best.sort_values(["final_score", "symbol"], ascending=[False, True]).reset_index(drop=True)
    is_anchor = best.score_clinical >= ANCHOR_MIN_CLINICAL
    if drug:  # a direction-flagged gene (co-medication artefact) never gets the forced slot
        is_anchor &= best.direction_factor == 1
        is_anchor &= ~best.symbol.isin(ANCHOR_DROP_HANDCHECK)
    best["anchor"] = is_anchor.astype(int)
    best["genetic_control"] = 0
    if drug:
        gc = pd.read_csv(GENETIC_CONTROLS)
        absent = sorted(set(gc.ensembl_id) - set(best.ensembl_id))
        assert not absent, f"genetic controls not in the ranking (filtered?): {absent}"
        best["genetic_control"] = best.ensembl_id.isin(gc.ensembl_id).astype(int)
    best["guaranteed"] = ((best.anchor == 1) | (best.genetic_control == 1)).astype(int)
    if anchors:
        n_anchor = int(best.guaranteed.sum())
        assert n_anchor <= TOP_N, f"{n_anchor} guaranteed genes do not fit in the top {TOP_N}"
        fill = best[best.guaranteed == 0].head(TOP_N - n_anchor).index
        in_top = best.index.isin(fill) | (best.guaranteed == 1).values
        best = pd.concat([best[in_top], best[~in_top]]).reset_index(drop=True)
        print(f"guaranteed: {int(best.anchor.sum())} clinical anchors + {int(best.genetic_control.sum())} "
              f"genetic controls forced into the top {TOP_N}")
    if tiebreaks:
        best = apply_tiebreaks(best)
    if coverage:
        best = apply_coverage(best)
    best.insert(0, "rank", np.arange(1, len(best) + 1))
    return best


def order_by_tier(best: pd.DataFrame, controls_tier: int | None = None) -> pd.DataFrame:
    """Z13: re-order the top 100 by confidence tier; ranks 101+ keep the score order.
    controls_tier: put the genetic positive controls in this tier instead of where the rules put them."""
    top, rest = best.head(TOP_N).copy(), best.iloc[TOP_N:].copy()
    clinical = top.score_clinical >= TIER_CLINICAL
    atlas = top[EXPR].sum(axis=1) > 0
    top["confidence_tier"] = np.select(
        [clinical & (atlas | (top.score_genetic >= TIER_GENETIC_SUPPORT)),
         (top.score_genetic >= TIER_GENETIC_STRONG) & atlas,
         clinical & ~atlas], [1, 2, 3], 4)
    if controls_tier is not None and "genetic_control" in top:
        top.loc[top.genetic_control == 1, "confidence_tier"] = controls_tier
    rest["confidence_tier"] = 0
    swapped_in = top.get("coverage", pd.Series("", index=top.index)).eq("in")
    top.loc[swapped_in, "confidence_tier"] = 4   # coverage swaps: tier 4, below every other gene
    top["_cov"] = swapped_in.astype(int)
    top = top.sort_values(["_cov", "confidence_tier", "final_score", "symbol"],
                          ascending=[True, True, False, True]).drop(columns="_cov")
    out = pd.concat([top, rest]).reset_index(drop=True)
    out["score_rank"] = out["rank"]
    out["rank"] = np.arange(1, len(out) + 1)
    assert set(out.head(TOP_N).ensembl_id) == set(best.head(TOP_N).ensembl_id), "tiering moved genes"
    print("confidence tiers in the top 100:", top.confidence_tier.value_counts().sort_index().to_dict())
    return out


def check_s2(best: pd.DataFrame) -> None:
    """Z12 hard checks. Plain raises, so python -O cannot strip them."""
    top = best.head(TOP_N)
    problems = []
    n_anchor = int(best.anchor.sum())
    n_gc = int(best.genetic_control.sum())
    if n_anchor != EXPECTED_ANCHORS_S2:
        problems.append(f"clinical anchor count is {n_anchor}, expected {EXPECTED_ANCHORS_S2} (Sub 1 had 63)")
    if n_gc != EXPECTED_GENETIC_CONTROLS:
        problems.append(f"genetic control count is {n_gc}, expected {EXPECTED_GENETIC_CONTROLS}")
    n_guar = int(best.guaranteed.sum())
    if n_guar != EXPECTED_ANCHORS_S2 + EXPECTED_GENETIC_CONTROLS or int(top.guaranteed.sum()) != n_guar:
        problems.append(f"guaranteed: {n_guar} total, {int(top.guaranteed.sum())} in the top {TOP_N}; "
                        f"expected {EXPECTED_ANCHORS_S2 + EXPECTED_GENETIC_CONTROLS}, all in")
    flags = set(pd.read_csv("ref/direction_flags.csv", comment="#").symbol)
    unflagged = sorted(set(ANCHOR_DROP_HANDCHECK) - flags)
    if unflagged:
        problems.append(f"hand-check anchor drops not flagged in ref/direction_flags.csv: {unflagged}")
    still = sorted(best[best.symbol.isin(ANCHOR_DROP_HANDCHECK) & (best.anchor == 1)].symbol)
    if still:
        problems.append(f"hand-check drops still anchors: {still}")
    missing = sorted(set(CO_MEDICATION) - set(best.symbol))
    rank = best.set_index("symbol")["rank"]
    inside = sorted(g for g in CO_MEDICATION + ANCHOR_DROP_HANDCHECK if g in rank and rank[g] <= TOP_N)
    if inside:
        problems.append(f"excluded genes (co-medication / hand-check) still in the top {TOP_N}: {inside}")
    smoke = [g for g in SMOKE if g in set(top.symbol)]
    if len(smoke) < SMOKE_MIN:
        problems.append(f"smoke test {len(smoke)}/{len(SMOKE)}, need >= {SMOKE_MIN}")
    anchored = sorted(best[best.symbol.isin(CO_MEDICATION) & (best.anchor == 1)].symbol)
    if anchored:
        problems.append(f"co-medication genes still anchors: {anchored}")
    if len(top) != TOP_N or top.symbol.duplicated().any():
        problems.append("top 100 is not 100 unique genes")
    if problems:
        raise SystemExit("Z12 CHECK FAILED:\n  " + "\n  ".join(problems))
    where = ", ".join(f"{g} {rank[g]}" for g in sorted(rank.index.intersection(CO_MEDICATION),
                                                       key=lambda g: rank[g]))
    print(f"Z12 checks OK: {n_anchor} clinical anchors (no {'/'.join(ANCHOR_DROP_HANDCHECK)}) + {n_gc} genetic "
          f"controls, all in the top {TOP_N}; smoke {len(smoke)}/{len(SMOKE)}; 0 of 18 co-medication genes "
          f"in the top {TOP_N}.\n  their ranks: {where}"
          + (f"\n  not ranked at all (filtered): {missing}" if missing else ""))


def main() -> None:
    global PERTURBATION, CIRCUIT
    ap = argparse.ArgumentParser()
    ap.add_argument("--no-trend", action="store_true", help="move trend weight to disease")
    ap.add_argument("--variant", choices=["A", "B", "C", "S2"], help="write to out/variants/ instead")
    ap.add_argument("--order", choices=["tier", "score"], default="tier",
                    help="S2 only: order the top 100 by confidence tier (default) or by score")
    ap.add_argument("--name", help="S2 only: build name for the outputs (default S2), e.g. S2e_circuit")
    ap.add_argument("--perturbation", type=Path, help=f"S2 only: knockout file (default {PERTURBATION})")
    ap.add_argument("--circuit", help=f"S2 only: circuit file (default {CIRCUIT}); 'none' = absent")
    ap.add_argument("--ko-missing", choices=KO_MISSING_MODES, default="zero",
                    help="S2 only: how an untested knockout row counts (see KO_MISSING_MODES)")
    ap.add_argument("--controls-tier", type=int, choices=[0, 1, 2, 3, 4], default=GENETIC_CONTROLS_TIER,
                    help=f"S2 only: confidence tier for the genetic controls (default {GENETIC_CONTROLS_TIER}; 0 = by the rules)")
    ap.add_argument("--w-circuit", type=float,
                    help="S2 only: circuit weight; the difference from 0.15 goes to (or comes from) "
                         "specificity and disease equally, so Open Targets stays at 0.50")
    ap.add_argument("--no-tiebreaks", action="store_true",
                    help=f"S2 only: skip the named tie-breaks in {TIEBREAKS} (S2k_final and earlier)")
    ap.add_argument("--no-coverage", action="store_true",
                    help=f"S2 only: skip the named coverage swaps in {COVERAGE_SWAPS} (S2m_il1r1 and earlier)")
    args = ap.parse_args()
    s2 = args.variant == "S2"
    if not s2 and (args.name or args.perturbation or args.circuit or args.w_circuit is not None):
        ap.error("--name / --perturbation / --circuit / --w-circuit need --variant S2")
    if args.perturbation:
        PERTURBATION = args.perturbation
    if args.circuit:
        CIRCUIT = Path("/nonexistent") if args.circuit == "none" else Path(args.circuit)
    weights = dict(WEIGHTS_S2 if s2 else WEIGHTS)
    if args.w_circuit is not None:
        delta = weights["score_circuit"] - args.w_circuit
        weights["score_circuit"] = args.w_circuit
        weights["score_specificity"] += delta / 2
        weights["score_disease"] += delta / 2
    if args.variant == "A":
        weights.update(score_clinical=0.25, score_specificity=0.15)
    if args.no_trend:
        weights["score_disease"] += weights["score_trend"]
        weights["score_trend"] = 0.0
    assert np.isclose(sum(weights.values()), 1.0)
    print("weights:", weights)

    best = build_ranking(weights, neutral_missing=args.variant == "C",
                         anchors=args.variant in ("B", "S2"), drug=s2,
                         ko_missing=args.ko_missing if s2 else "zero",
                         tiebreaks=s2 and not args.no_tiebreaks,
                         coverage=s2 and not args.no_coverage)
    if s2:
        check_s2(best)
        if args.order == "tier":
            best = order_by_tier(best, controls_tier=args.controls_tier or None)
    if args.variant:
        Path("out/variants").mkdir(parents=True, exist_ok=True)
        tag = args.name or args.variant
        sub = f"out/variants/submission_{tag}"
        full = f"data/ranking_{tag}.csv"
    else:
        sub, full = "out/submission", "data/ranking_full.csv"
    best.to_csv(full, index=False)
    top = best.head(TOP_N)
    top[["rank", "symbol"]].rename(columns={"symbol": "gene"}).to_csv(f"{sub}.csv", index=False)
    top.to_csv(f"{sub}_annotated.csv", index=False)
    print(f"wrote {sub}.csv")
    if s2:  # hard check: the contract, as a separate process, fails the build loudly
        import subprocess, sys
        res = subprocess.run([sys.executable, "src/check_contract.py", f"{sub}.csv"], capture_output=True, text=True)
        print(res.stdout.strip())
        if res.returncode != 0:
            raise SystemExit(f"check_contract.py FAILED on {sub}.csv")

    cols = ["rank", "symbol", "cell_type", *weights, "multiplier", "soft_downweighted",
            "final_score"]
    print(f"\nTop 20\n{top.head(20)[cols].round(3).to_string(index=False)}")
    print(f"\nNamed genes (rank out of {len(best):,})")
    print(best[best.symbol.isin(REPORT)][cols].round(3).to_string(index=False))
    gone = sorted(set(REPORT) - set(best.symbol))
    if gone:
        print("not ranked:", gone)
    print("\ncell type counts, top 100:", top.cell_type.value_counts().to_dict())


if __name__ == "__main__":
    main()
