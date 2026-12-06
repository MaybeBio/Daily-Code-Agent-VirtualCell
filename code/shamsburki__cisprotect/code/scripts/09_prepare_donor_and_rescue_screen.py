#!/usr/bin/env python3
"""Step 9: Extract 10 individual Healthy & 10 individual AKI adult KPMP donors + build Exp A & Exp B1 manifests.

Outputs:
1. `data/processed/kpmp_20donor_pt_profiles.json` — 10 healthy + 10 AKI individual adult human donor PT pseudobulks
2. `data/processed/kpmp_donor_level_aki_deg.csv` — true 10v10 donor-level Welch t-test / BH-FDR human AKI DEG table
3. `data/prompts/expA_kpmp_10donor_forward.jsonl` — 20 prompts (10 individual healthy donors x IFNG & TNF)
4. `data/prompts/expB1_kpmp_aki_60drug_rescue.jsonl` — 60 organic FDA-approved drugs screened on pooled `kpmp_aki_pt`
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import cellxgene_census
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy import stats
from statsmodels.stats.multitest import multipletests

from cisprotect.config import load_config, resolve_path
from cisprotect.data.geo_organoids import load_hgnc_ensembl_to_protein_coding
from cisprotect.prompts.cellgemma_prompt import (
    DrugSpec,
    build_cellgemma_prompt,
    compute_mean_shift_baseline,
    normalize_pseudobulk,
)


def extract_20_kpmp_donor_profiles(
    raw_dir: Path,
    proc_dir: Path,
    n_per_group: int = 10,
    min_cells_per_donor: int = 40,
) -> tuple[list[dict[str, Any]], pd.DataFrame]:
    """Pull top 10 individual healthy & top 10 individual AKI KPMP v1.5 scRNA-seq PT donors."""
    ens_to_hgnc = load_hgnc_ensembl_to_protein_coding(raw_dir)
    valid_pc_symbols = set(ens_to_hgnc.values())
    dataset_id = "dea717d4-7bc0-4e46-950f-fd7e1cc8df7d"  # KPMP v1.5 Adult Human Kidney scRNA-seq

    with cellxgene_census.open_soma(census_version="2025-11-08") as census:
        obs_df = (
            census["census_data"]["homo_sapiens"]
            .obs.read(
                value_filter=f'is_primary_data == True and dataset_id == "{dataset_id}"',
                column_names=["soma_joinid", "donor_id", "cell_type", "disease", "sex"],
            )
            .concat()
            .to_pandas()
        )
        pt_obs = obs_df[obs_df["cell_type"].str.contains("proximal", case=False, na=False)].copy()
        pt_obs["group"] = np.where(
            pt_obs["disease"].str.lower() == "normal",
            "healthy",
            np.where(pt_obs["disease"].str.contains("acute kidney", case=False, na=False), "aki", "other"),
        )
        pt_obs = pt_obs[pt_obs["group"].isin(["healthy", "aki"])]

        # Pick top n_per_group donors by PT cell count in each group
        donor_counts = (
            pt_obs.groupby(["group", "donor_id"], observed=True)
            .size()
            .reset_index(name="n_cells")
            .sort_values("n_cells", ascending=False)
        )
        selected_donors: list[tuple[str, str, int]] = []
        for grp in ("healthy", "aki"):
            sub = donor_counts[(donor_counts["group"] == grp) & (donor_counts["n_cells"] >= min_cells_per_donor)].head(n_per_group)
            print(f"Selected {len(sub)} KPMP {grp.upper()} donors (min cells={sub['n_cells'].min()}, max={sub['n_cells'].max()}):")
            for r in sub.itertuples(index=False):
                selected_donors.append((grp, str(r.donor_id), int(r.n_cells)))

        # Map protein-coding genes once
        var_df = (
            census["census_data"]["homo_sapiens"]
            .ms["RNA"]
            .var.read(column_names=["soma_joinid", "feature_id", "feature_name"])
            .concat()
            .to_pandas()
        )
        var_df["hgnc"] = var_df["feature_id"].astype(str).str.split(".").str[0].str.upper().map(ens_to_hgnc)
        missing = var_df["hgnc"].isna()
        cand_sym = var_df.loc[missing, "feature_name"].astype(str).str.upper()
        var_df.loc[missing, "hgnc"] = cand_sym.where(cand_sym.isin(valid_pc_symbols), np.nan)
        pc_var = var_df.dropna(subset=["hgnc"]).drop_duplicates(subset=["hgnc"]).reset_index(drop=True)
        pc_var_joinids = pc_var["soma_joinid"].to_numpy(dtype=np.int64)
        genes = pc_var["hgnc"].tolist()

        # Fetch all selected donor cells in a single efficient SOMA query!
        sel_pairs = {(g, d) for g, d, _ in selected_donors}
        sel_obs = pt_obs[pt_obs.apply(lambda r: (r["group"], str(r["donor_id"])) in sel_pairs, axis=1)].copy()
        # Cap at 500 cells per donor so SOMA query stays fast & balanced
        rng = np.random.default_rng(42)
        capped_frames = []
        for (grp, did), gdf in sel_obs.groupby(["group", "donor_id"], observed=True):
            if len(gdf) > 500:
                idx = np.sort(rng.choice(len(gdf), size=500, replace=False))
                capped_frames.append(gdf.iloc[idx])
            else:
                capped_frames.append(gdf)
        sel_obs = pd.concat(capped_frames, ignore_index=True)
        print(f"Fetching {len(sel_obs):,} PT cells across {len(selected_donors)} individual adult KPMP donors...")

        adata = cellxgene_census.get_anndata(
            census,
            organism="Homo sapiens",
            obs_coords=sel_obs["soma_joinid"].to_numpy(dtype=np.int64).tolist(),
            var_coords=pc_var_joinids.tolist(),
        )

    # Align metadata cleanly by soma_joinid
    obs_meta = sel_obs.set_index("soma_joinid").loc[adata.obs["soma_joinid"].to_numpy()]
    X = adata.X

    profiles: list[dict[str, Any]] = []
    healthy_vecs: list[np.ndarray] = []
    aki_vecs: list[np.ndarray] = []

    for grp, did, orig_n in selected_donors:
        mask = (obs_meta["group"].to_numpy() == grp) & (obs_meta["donor_id"].astype(str).to_numpy() == did)
        row_idx = np.flatnonzero(mask)
        sub_x = X[row_idx]
        if sp.issparse(sub_x):
            summed = np.asarray(sub_x.sum(axis=0)).ravel().astype(np.float32)
        else:
            summed = np.asarray(sub_x.sum(axis=0), dtype=np.float32).ravel()
        expr = normalize_pseudobulk(summed, target_sum=1e4)
        if grp == "healthy":
            healthy_vecs.append(expr)
        else:
            aki_vecs.append(expr)

        g2v = dict(zip(genes, expr.tolist()))
        safe_did = did.replace(" ", "_").replace("/", "_")
        profiles.append(
            {
                "profile_id": f"kpmp_{grp}_{safe_did}",
                "group": grp,
                "donor_id": did,
                "n_cells_used": int(len(row_idx)),
                "n_cells_total": int(orig_n),
                "sex": str(obs_meta.iloc[row_idx[0]]["sex"]),
                "genes": genes,
                "expression": expr.tolist(),
            }
        )
        print(
            f"  [{grp.upper():7}] {did:<16} cells={len(row_idx):3d} | "
            f"LRP2={g2v.get('LRP2',0):.2f} CUBN={g2v.get('CUBN',0):.2f} "
            f"HAVCR1={g2v.get('HAVCR1',0):.2f} SPP1={g2v.get('SPP1',0):.2f} VCAM1={g2v.get('VCAM1',0):.2f}"
        )

    # True 10v10 Donor-Level Human AKI DEG Table (Welch t-test + BH-FDR!)
    h_mat = np.vstack(healthy_vecs)
    a_mat = np.vstack(aki_vecs)
    h_mean = h_mat.mean(axis=0)
    a_mean = a_mat.mean(axis=0)
    delta = a_mean - h_mean
    t_stat, pvals = stats.ttest_ind(a_mat, h_mat, axis=0, equal_var=False)
    pvals = np.nan_to_num(pvals, nan=1.0)
    _, fdr, _, _ = multipletests(pvals, method="fdr_bh")

    deg_df = pd.DataFrame(
        {
            "gene": genes,
            "healthy_mean_log1p": h_mean,
            "aki_mean_log1p": a_mean,
            "aki_minus_healthy_delta": delta,
            "t_stat": np.nan_to_num(t_stat, nan=0.0),
            "pval": pvals,
            "fdr": fdr,
        }
    ).sort_values("aki_minus_healthy_delta", ascending=False)

    (proc_dir / "kpmp_20donor_pt_profiles.json").write_text(json.dumps(profiles), encoding="utf-8")
    deg_df.to_csv(proc_dir / "kpmp_donor_level_aki_deg.csv", index=False)
    n_sig = int((deg_df["fdr"] < 0.05).sum())
    print(f"\nSaved 20 individual KPMP donor profiles & 10v10 donor DEG table ({n_sig:,} DEGs at FDR<0.05).")
    print("Top 10 donor-level UP in Human AKI PT:")
    print(deg_df[["gene", "aki_minus_healthy_delta", "pval", "fdr"]].head(10).to_string(index=False))
    print("Top 10 donor-level DOWN in Human AKI PT:")
    print(deg_df[["gene", "aki_minus_healthy_delta", "pval", "fdr"]].tail(10).to_string(index=False))
    return profiles, deg_df


def build_60_organic_fda_drug_panel(proc_dir: Path) -> pd.DataFrame:
    """Combine our 27 curated drugs (excluding non-organic heavy metals) + 33 diverse oral/IV ChEMBL FDA drugs."""
    curated = pd.read_csv(proc_dir / "curated_onconephrology_panel.csv")
    curated["source_panel"] = "curated_27"
    seen = set(curated["drug_name_upper"].astype(str).str.upper())

    chembl = pd.read_csv(proc_dir / "fda_drugs.csv")
    # Pick diverse systemic oral/parenteral small molecules not already in curated panel, across distinct ATC classes
    chembl_filt = chembl[
        (~chembl["drug_name_upper"].astype(str).str.upper().isin(seen))
        & (chembl["oral"].fillna(False) | chembl["parenteral"].fillna(False))
        & (~chembl["smiles"].astype(str).str.contains(r"\[Pt|\[Gd|\[Tc|\[Au|\[Li", regex=True))
    ].copy()

    # Maximize ATC therapeutic-class diversity first (pick 1-2 per ATC prefix, then fill up to 33)
    chembl_filt["atc_l2"] = chembl_filt["atc_codes"].fillna("UNK").astype(str).str.slice(0, 3)
    picked_rows = []
    atc_counts: dict[str, int] = {}
    for row in chembl_filt.itertuples(index=False):
        k = row.atc_l2
        if atc_counts.get(k, 0) < 2 or k == "UNK":
            picked_rows.append(row)
            atc_counts[k] = atc_counts.get(k, 0) + 1
        if len(picked_rows) >= 33:
            break
    if len(picked_rows) < 33:
        already = {r.drug_name_upper for r in picked_rows}
        for row in chembl_filt.itertuples(index=False):
            if row.drug_name_upper not in already:
                picked_rows.append(row)
            if len(picked_rows) >= 33:
                break

    extra_df = pd.DataFrame(
        [
            {
                "drug_name": r.drug_name,
                "drug_name_upper": str(r.drug_name_upper).upper(),
                "mechanism_class": f"fda_atc_{r.atc_l2}",
                "source_id": r.chembl_id,
                "smiles": r.smiles,
                "source_panel": "chembl_diverse_33",
            }
            for r in picked_rows
        ]
    )
    # Also include Panobinostat (our validated HDACi reference) if not in curated
    combined = pd.concat(
        [
            curated[["drug_name", "drug_name_upper", "mechanism_class", "source_id", "smiles", "source_panel"]],
            extra_df,
        ],
        ignore_index=True,
    )
    out_csv = proc_dir / "organic_fda_60_rescue_panel.csv"
    combined.to_csv(out_csv, index=False)
    print(f"Built 60-drug organic FDA rescue panel -> {out_csv} ({len(combined)} drugs)")
    return combined


def main() -> None:
    cfg = load_config()
    raw_dir = resolve_path(cfg, "data_raw")
    proc_dir = resolve_path(cfg, "data_processed")
    prompts_dir = resolve_path(cfg, "prompts_dir")
    model_dir = Path(cfg["_project_root"]) / "models" / "cellgemma-e4b"

    donor_profiles, _ = extract_20_kpmp_donor_profiles(raw_dir, proc_dir, n_per_group=10, min_cells_per_donor=40)
    drugs_60 = build_60_organic_fda_drug_panel(proc_dir)

    tahoe_md = json.loads((proc_dir / "tahoe_mean_deltas.json").read_text(encoding="utf-8"))
    parse_md = json.loads((model_dir / "decoders_parse_mean_delta_global.json").read_text(encoding="utf-8"))
    kg = json.loads((model_dir / "kg_sentences.json").read_text(encoding="utf-8"))

    # -------------------------------------------------------------------------
    # EXP A: 10 Individual Healthy KPMP Donors x (IFNG, TNF) = 20 prompts
    # -------------------------------------------------------------------------
    exp_a_records: list[dict[str, Any]] = []
    healthy_donors = [p for p in donor_profiles if p["group"] == "healthy"]
    for prof in healthy_donors:
        genes = prof["genes"]
        ctrl = np.asarray(prof["expression"], dtype=np.float32)
        base = compute_mean_shift_baseline(ctrl, genes, parse_md)
        for cyto in ("IFNG", "TNF"):
            prompt = build_cellgemma_prompt(
                perturbation_text=kg[cyto].strip(),
                genes=genes,
                ctrl_expr=ctrl,
                baseline_expr=base,
                top_k=1000,
            )
            exp_a_records.append(
                {
                    "prompt_id": f"expA_{prof['profile_id']}__{cyto}",
                    "phase": "expA_10donor_forward",
                    "profile_id": prof["profile_id"],
                    "donor_id": prof["donor_id"],
                    "group": "healthy",
                    "pert_name": cyto,
                    "prompt": prompt,
                }
            )
    exp_a_path = prompts_dir / "expA_kpmp_10donor_forward.jsonl"
    with exp_a_path.open("w", encoding="utf-8") as fh:
        for r in exp_a_records:
            fh.write(json.dumps(r) + "\n")
    print(f"Wrote {len(exp_a_records)} Exp A per-donor forward prompts -> {exp_a_path}")

    # -------------------------------------------------------------------------
    # EXP B1: 60 Organic FDA Drugs on Pooled KPMP AKI PT (Direct Rescue Screen)
    # -------------------------------------------------------------------------
    ablation_profs = json.loads((proc_dir / "kpmp_census_ablation_profiles.json").read_text(encoding="utf-8"))
    pooled_aki = next(p for p in ablation_profs if p["profile_id"] == "kpmp_aki_pt")
    genes = pooled_aki["genes"]
    ctrl = np.asarray(pooled_aki["expression"], dtype=np.float32)
    base = compute_mean_shift_baseline(ctrl, genes, tahoe_md)

    exp_b1_records: list[dict[str, Any]] = []
    for row in drugs_60.itertuples(index=False):
        spec = DrugSpec(name=str(row.drug_name), smiles=str(row.smiles), concentration_um=1.0)
        prompt = build_cellgemma_prompt(
            perturbation_text=spec.to_block(),
            genes=genes,
            ctrl_expr=ctrl,
            baseline_expr=base,
            top_k=1000,
        )
        exp_b1_records.append(
            {
                "prompt_id": f"expB1_kpmp_aki_pt__{row.drug_name_upper}",
                "phase": "expB1_60drug_aki_rescue",
                "profile_id": "kpmp_aki_pt",
                "candidate_drug": str(row.drug_name_upper),
                "mechanism_class": str(row.mechanism_class),
                "source_panel": str(row.source_panel),
                "smiles": str(row.smiles),
                "prompt": prompt,
            }
        )
    exp_b1_path = prompts_dir / "expB1_kpmp_aki_60drug_rescue.jsonl"
    with exp_b1_path.open("w", encoding="utf-8") as fh:
        for r in exp_b1_records:
            fh.write(json.dumps(r) + "\n")
    print(f"Wrote {len(exp_b1_records)} Exp B1 organic FDA AKI rescue prompts -> {exp_b1_path}")


if __name__ == "__main__":
    main()
