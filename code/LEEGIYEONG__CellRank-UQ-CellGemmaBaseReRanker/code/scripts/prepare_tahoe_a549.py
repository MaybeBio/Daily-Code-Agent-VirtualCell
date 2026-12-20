"""Prepare lightweight Tahoe-100M A549 ground truth (Track A) and unseen FDA OOD set (Track B)."""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

SRC_DIR = Path(__file__).resolve().parents[1] / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from huggingface_hub import hf_hub_download
from rdkit import Chem, DataStructs

from cellrank_uq.cheminf import featurize_molecules, mol_from_smiles, morgan_fingerprint
from cellrank_uq.paths import DATA_DIR
from cellrank_uq.prompt_builder import canonicalize_smiles, load_controls_sample

TAHOE_DATASET_REPO = "tahoebio/Tahoe-100M"
A549_SHARDS = (
    "metadata/pseudobulk_differential_expression/train-00005-of-01026.parquet",
    "metadata/pseudobulk_differential_expression/train-00010-of-01026.parquet",
    "metadata/pseudobulk_differential_expression/train-00015-of-01026.parquet",
)

# Curated FDA-approved small molecules spanning metabolic, CV, GI, respiratory, immunology, and CNS classes.
TRACK_B_CANDIDATES: list[tuple[str, str, str]] = [
    ("Metformin", "CN(C)C(=N)NC(=N)N", "Metabolic / Type 2 diabetes"),
    ("Sitagliptin", "N[C@@H](CC(=O)N1CCn2c(nnc2C(F)(F)F)C1)Cc1cc(F)c(F)cc1F", "Metabolic / DPP-4i"),
    ("Empagliflozin", "OC[C@H]1O[C@@H](c2ccc(Cl)c(Cc3ccc(O[C@H]4CCOC4)cc3)c2)[C@H](O)[C@@H](O)[C@@H]1O", "Metabolic / SGLT2i"),
    ("Atorvastatin", "CC(C)c1c(C(=O)Nc2ccccc2)c(-c2ccccc2)c(-c2ccc(F)cc2)n1CC[C@@H](O)C[C@@H](O)CC(=O)O", "Cardiovascular / Statin"),
    ("Rosuvastatin", "CC(C)c1nc(N(C)S(C)(=O)=O)nc(-c2ccc(F)cc2)c1/C=C/[C@@H](O)C[C@@H](O)CC(=O)O", "Cardiovascular / Statin"),
    ("Simvastatin", "CCC(C)(C)C(=O)O[C@H]1C[C@@H](C)C=C2C=C[C@H](C)[C@H](CC[C@@H]3C[C@@H](O)CC(=O)O3)[C@H]21", "Cardiovascular / Statin"),
    ("Lisinopril", "NCCCC[C@H](N[C@@H](CCc1ccccc1)C(=O)O)C(=O)N1CCC[C@H]1C(=O)O", "Cardiovascular / ACEi"),
    ("Losartan", "CCCCc1nc(Cl)c(CO)n1Cc1ccc(-c2ccccc2-c2nnn[nH]2)cc1", "Cardiovascular / ARB"),
    ("Valsartan", "CCCCC(=O)N(Cc1ccc(-c2ccccc2-c2nnn[nH]2)cc1)[C@@H](C(C)C)C(=O)O", "Cardiovascular / ARB"),
    ("Amlodipine", "CCOC(=O)C1=C(COCCN)NC(C)=C(C(=O)OC)C1c1ccccc1Cl", "Cardiovascular / CCB"),
    ("Metoprolol", "COCCc1ccc(OCC(O)CNC(C)C)cc1", "Cardiovascular / Beta-blocker"),
    ("Carvedilol", "COc1ccccc1OCCNCC(O)COc1cccc2[nH]c3ccccc3c12", "Cardiovascular / Beta-blocker"),
    ("Apixaban", "COc1ccc(-n2nc(C(N)=O)c3c2C(=O)N(c2ccc(N4CCCCC4=O)cc2)CC3)cc1", "Anticoagulant / Factor Xa"),
    ("Rivaroxaban", "O=C(NC[C@H]1CN(c2ccc(N3CCOCC3=O)cc2)C(=O)O1)c1ccc(Cl)s1", "Anticoagulant / Factor Xa"),
    ("Warfarin", "CC(=O)CC(c1ccccc1)c1c(O)c2ccccc2oc1=O", "Anticoagulant / VKORC1"),
    ("Spironolactone", "CC(=O)S[C@@H]1CC2=CC(=O)CC[C@]2(C)[C@H]2CC[C@@]3(C)[C@@H](CC[C@@]34CCC(=O)O4)[C@@H]21", "Cardiovascular / MR antagonist"),
    ("Pantoprazole", "COc1ccnc(CS(=O)c2nc3cc(OC(F)F)ccc3[nH]2)c1OC", "GI / PPI"),
    ("Famotidine", "NC(N)=Nc1nc(CSCCC(=N)NS(N)(=O)=O)cs1", "GI / H2RA"),
    ("Ibuprofen", "CC(C)Cc1ccc(C(C)C(=O)O)cc1", "Anti-inflammatory / NSAID"),
    ("Acetaminophen", "CC(=O)Nc1ccc(O)cc1", "Analgesic"),
    ("Montelukast", "CC(C)(O)c1ccccc1CC[C@@H](SCC1(CC(=O)O)CC1)c1cccc(/C=C/c2ccc3ccc(Cl)cc3n2)c1", "Respiratory / CysLT1"),
    ("Loratadine", "CCOC(=O)N1CCC(=C2c3ccc(Cl)cc3CCc3cccnc32)CC1", "Immunology / Antihistamine"),
    ("Cetirizine", "O=C(O)COCCN1CCN(C(c2ccccc2)c2ccc(Cl)cc2)CC1", "Immunology / Antihistamine"),
    ("Sertraline", "CN[C@H]1CC[C@@H](c2ccc(Cl)c(Cl)c2)c2ccccc21", "CNS / SSRI"),
    ("Fluoxetine", "CNCCC(Oc1ccc(C(F)(F)F)cc1)c1ccccc1", "CNS / SSRI"),
    ("Escitalopram", "CN(C)CCC[C@@]1(c2ccc(F)cc2)OCc2cc(C#N)ccc21", "CNS / SSRI"),
    ("Gabapentin", "NCC1(CC(=O)O)CCCCC1", "CNS / Anticonvulsant"),
    ("Pregabalin", "CC(C)C[C@H](CN)CC(=O)O", "CNS / Anticonvulsant"),
    ("Levetiracetam", "CC[C@@H](C(N)=O)N1CCCC1=O", "CNS / Anticonvulsant"),
    ("Lamotrigine", "Nc1nnc(-c2cccc(Cl)c2Cl)c(N)n1", "CNS / Anticonvulsant"),
    ("Acyclovir", "Nc1nc2c(ncn2COCCO)c(=O)[nH]1", "Antiviral"),
    ("Oseltamivir", "CCC(CC)O[C@@H]1C=C(C(=O)OCC)C[C@H](N)[C@H]1NC(C)=O", "Antiviral"),
    ("Fluconazole", "OC(Cn1cncn1)(Cn1cncn1)c1ccc(F)cc1F", "Antifungal"),
    ("Ciprofloxacin", "O=C(O)c1cn(C2CC2)c2cc(N3CCNCC3)c(F)cc2c1=O", "Antibiotic"),
]


def _slugify(name: str) -> str:
    return re.sub(r"[^a-z0-9]+", "_", name.lower()).strip("_")


def select_maxmin_diverse(
    candidates_df: pd.DataFrame,
    n_select: int = 60,
    seed_drug: str = "Panobinostat",
) -> pd.DataFrame:
    """Deterministic greedy MaxMin Tanimoto diversity selection."""
    df = candidates_df.sort_values("drug").reset_index(drop=True)
    fps = [morgan_fingerprint(mol_from_smiles(s)) for s in df["smiles"]]
    n = len(df)
    if n <= n_select:
        return df

    start_matches = df.index[df["drug"] == seed_drug].tolist()
    start_idx = start_matches[0] if start_matches else 0

    selected = [start_idx]
    selected_set = {start_idx}
    max_sim_to_sel = np.array(
        DataStructs.BulkTanimotoSimilarity(fps[start_idx], fps), dtype=np.float64
    )

    while len(selected) < n_select:
        # Pick candidate minimizing its maximum similarity to already selected drugs.
        best_idx = -1
        best_sim = float("inf")
        for idx in range(n):
            if idx in selected_set:
                continue
            if max_sim_to_sel[idx] < best_sim:
                best_sim = max_sim_to_sel[idx]
                best_idx = idx
        selected.append(best_idx)
        selected_set.add(best_idx)
        sims = np.array(
            DataStructs.BulkTanimotoSimilarity(fps[best_idx], fps), dtype=np.float64
        )
        max_sim_to_sel = np.maximum(max_sim_to_sel, sims)

    return df.iloc[selected].reset_index(drop=True)


def main() -> int:
    parser = argparse.ArgumentParser(description="Prepare Tahoe-100M A549 & Track B FDA OOD data.")
    parser.add_argument(
        "--out-dir",
        default=str(DATA_DIR),
        help="Output directory for compact cached Parquet files.",
    )
    parser.add_argument("--n-track-a", type=int, default=60)
    parser.add_argument("--n-track-b", type=int, default=30)
    parser.add_argument("--dose-um", type=float, default=0.5)
    args = parser.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    # 1. Load Tahoe-100M drug metadata & canonicalize SMILES
    dm_path = hf_hub_download(
        TAHOE_DATASET_REPO, "metadata/drug_metadata.parquet", repo_type="dataset"
    )
    dm = pq.read_table(dm_path).to_pandas()

    ref_rows = []
    tahoe_names_lower: set[str] = set()
    tahoe_canon_smiles: set[str] = set()
    tahoe_flat_smiles: set[str] = set()
    tahoe_inchikey14: set[str] = set()

    for _, row in dm.iterrows():
        name = str(row["drug"]).strip()
        tahoe_names_lower.add(name.lower())
        raw_smi = row["canonical_smiles"]
        if pd.isna(raw_smi):
            continue
        try:
            csmi = canonicalize_smiles(str(raw_smi))
            mol = mol_from_smiles(csmi)
        except ValueError:
            continue
        tahoe_canon_smiles.add(csmi)
        tahoe_flat_smiles.add(Chem.MolToSmiles(mol, canonical=True, isomericSmiles=False))
        tahoe_inchikey14.add(Chem.MolToInchiKey(mol)[:14])
        ref_rows.append(
            {
                "drug": name,
                "smiles": csmi,
                "moa_broad": str(row.get("moa-broad", "")),
                "moa_fine": str(row.get("moa-fine", "")),
                "targets": str(row.get("targets", "")),
                "human_approved": str(row.get("human-approved", "")),
            }
        )

    ref_df = pd.DataFrame(ref_rows).drop_duplicates(subset=["drug"]).reset_index(drop=True)
    ref_df.to_parquet(out_dir / "tahoe_reference_drugs.parquet", index=False)
    tahoe_ref_smiles_list = ref_df["smiles"].tolist()
    print(f"Saved tahoe_reference_drugs.parquet ({len(ref_df)} valid drugs)")

    # 2. Load CellGemma Tahoe gene vocabulary
    controls = load_controls_sample("google/cellgemma-e4b")
    tahoe_vocab = {g.upper() for g in controls["tahoe"]["genes"]}
    print(f"CellGemma Tahoe gene vocab size: {len(tahoe_vocab)}")

    # 3. Stream & filter A549 0.5 uM rows from Tahoe-100M pseudobulk shards
    de_cols = [
        "drug",
        "gene_name",
        "baseMean",
        "log2FoldChange",
        "lfcSE",
        "pvalue",
        "padj",
        "plate",
        "n_cells_trt",
        "n_cells_ctrl",
        "concentration",
        "Cell_Name_Vevo",
    ]
    a549_parts: list[pd.DataFrame] = []
    valid_drug_names = set(ref_df["drug"])

    for shard in A549_SHARDS:
        p = hf_hub_download(TAHOE_DATASET_REPO, shard, repo_type="dataset")
        df = pq.read_table(p, columns=de_cols).to_pandas()
        mask = (
            (df["Cell_Name_Vevo"] == "A549")
            & ((df["concentration"] - args.dose_um).abs() < 1e-3)
            & (df["drug"].isin(valid_drug_names))
        )
        sub = df.loc[mask].copy()
        sub["gene_upper"] = sub["gene_name"].astype(str).str.upper()
        sub = sub[sub["gene_upper"].isin(tahoe_vocab)].copy()
        a549_parts.append(sub)

    de_all = pd.concat(a549_parts, ignore_index=True)

    # Deduplicate multiple plates per drug by selecting the plate with highest n_cells_trt
    plate_stats = (
        de_all.groupby(["drug", "plate"], as_index=False)["n_cells_trt"]
        .max()
        .sort_values(["drug", "n_cells_trt", "plate"], ascending=[True, False, True])
        .drop_duplicates(subset=["drug"], keep="first")
    )
    de_dedup = de_all.merge(plate_stats[["drug", "plate"]], on=["drug", "plate"], how="inner")
    de_dedup = de_dedup.drop_duplicates(subset=["drug", "gene_upper"], keep="first")

    # Merge drug metadata and select 60 diverse drugs
    cand_df = plate_stats.merge(ref_df, on="drug", how="inner")
    selected_a = select_maxmin_diverse(cand_df, n_select=args.n_track_a, seed_drug="Panobinostat")
    selected_a["drug_id"] = ["track_a_" + _slugify(d) for d in selected_a["drug"]]
    selected_a["drug_name"] = selected_a["drug"]
    selected_a["dose_um"] = float(args.dose_um)
    selected_a["track"] = "track_a"

    track_a_df = featurize_molecules(
        selected_a[
            [
                "drug_id",
                "drug_name",
                "smiles",
                "dose_um",
                "track",
                "moa_broad",
                "moa_fine",
                "targets",
                "human_approved",
                "plate",
                "n_cells_trt",
            ]
        ],
        ref_smiles_list=tahoe_ref_smiles_list,
        smiles_col="smiles",
        threshold=0.40,
        exclude_self=True,
    )
    track_a_df.to_parquet(out_dir / "track_a_drugs.parquet", index=False)

    de_60 = de_dedup[de_dedup["drug"].isin(set(track_a_df["drug_name"]))].copy()
    de_60["gene_name"] = de_60["gene_upper"]
    de_60 = de_60[
        [
            "drug",
            "gene_name",
            "baseMean",
            "log2FoldChange",
            "lfcSE",
            "pvalue",
            "padj",
            "n_cells_trt",
            "n_cells_ctrl",
        ]
    ].reset_index(drop=True)
    de_path = out_dir / "tahoe_a549_de_60drugs.parquet"
    de_60.to_parquet(de_path, index=False, compression="zstd")
    de_mb = de_path.stat().st_size / (1024 * 1024)
    print(
        f"Saved track_a_drugs.parquet ({len(track_a_df)} drugs) and "
        f"tahoe_a549_de_60drugs.parquet ({len(de_60)} rows, {de_mb:.2f} MB)"
    )

    # 4. Curate Track B unseen FDA OOD drugs with verified 0% overlap
    track_b_rows = []
    for name, raw_smi, indication in TRACK_B_CANDIDATES:
        csmi = canonicalize_smiles(raw_smi)
        mol = mol_from_smiles(csmi)
        flat = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=False)
        ik14 = Chem.MolToInchiKey(mol)[:14]
        if (
            name.lower() in tahoe_names_lower
            or csmi in tahoe_canon_smiles
            or flat in tahoe_flat_smiles
            or ik14 in tahoe_inchikey14
        ):
            continue
        track_b_rows.append(
            {
                "drug_id": "track_b_" + _slugify(name),
                "drug_name": name,
                "smiles": csmi,
                "dose_um": float(args.dose_um),
                "track": "track_b",
                "indication": indication,
            }
        )
        if len(track_b_rows) == args.n_track_b:
            break

    if len(track_b_rows) < args.n_track_b:
        raise RuntimeError(
            f"Only {len(track_b_rows)} unseen FDA drugs remained; need {args.n_track_b}."
        )

    track_b_raw = pd.DataFrame(track_b_rows)
    overlap = set(track_b_raw["smiles"]).intersection(tahoe_canon_smiles)
    assert len(overlap) == 0, f"Found unexpected Track B overlap: {overlap}"

    track_b_df = featurize_molecules(
        track_b_raw,
        ref_smiles_list=tahoe_ref_smiles_list,
        smiles_col="smiles",
        threshold=0.40,
        exclude_self=False,
    )
    track_b_df.to_parquet(out_dir / "track_b_fda_ood.parquet", index=False)
    print(
        f"Saved track_b_fda_ood.parquet ({len(track_b_df)} drugs, "
        f"OOD count={int(track_b_df['is_ood'].sum())}/{len(track_b_df)}, "
        f"SMILES overlap=0%)"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
