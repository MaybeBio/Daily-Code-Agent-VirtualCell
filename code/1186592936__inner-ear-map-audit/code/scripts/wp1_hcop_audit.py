import gzip
import json
import pathlib
import pickle

import numpy as np
import pandas as pd


ROOT = pathlib.Path(__file__).resolve().parents[2]
DATA = ROOT / "work" / "data"
OUT = ROOT / "work" / "wp1"


def main():
    hcop = pd.read_csv(
        DATA / "HCOP/human_mouse_hcop_fifteen_column.txt.gz",
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )
    # NCBI gene-level mapping table already contains mouse symbol resolution and GeneID.
    ncbi = pd.read_csv(
        OUT / "wp1_ncbi_mapping_by_gene.tsv", sep="\t", dtype=str, keep_default_na=False
    )
    # Put both mouse GeneID and symbol indexes on HCOP.
    hcop_by_gid = {}
    hcop_by_symbol = {}
    for _, row in hcop.iterrows():
        gid = row["mouse_entrez_gene"]
        sym = row["mouse_symbol"]
        rec = (row["human_ensembl_gene"], row["human_symbol"], row["support"])
        if gid and gid != "-":
            hcop_by_gid.setdefault(gid, []).append(rec)
        if sym and sym != "-":
            hcop_by_symbol.setdefault(sym, []).append(rec)

    records = []
    for _, row in ncbi.iterrows():
        mouse_symbol = row["mouse_symbol"]
        gid = row["mouse_gene_id"]
        if gid and gid != "-":
            matches = hcop_by_gid.get(gid, [])
        else:
            matches = []
        if not matches:
            matches = hcop_by_symbol.get(mouse_symbol, [])
        human = sorted(
            {
                (x[0], x[1])
                for x in matches
                if x[0].startswith("ENSG")
            }
        )
        if len(human) == 0:
            state = "no_hcop_human"
        elif len(human) > 1:
            state = "multiple_hcop_human"
        else:
            state = "single_hcop_human"
        records.append(
            {
                "mouse_symbol": mouse_symbol,
                "mouse_gene_id": gid,
                "hcop_state": state,
                "hcop_human_ensembles": "|".join(x[0] for x in human),
                "hcop_human_symbols": "|".join(sorted({x[1] for x in human if x[1] and x[1] != "-"})),
                "hcop_support": "|".join(sorted({x[2] for x in matches if x[2]})),
                "hcop_n_human": len(human),
            }
        )
    df = pd.DataFrame(records)

    # Vocabularies.
    gf30 = pickle.load(open(DATA / "Geneformer_gc30M_token_dictionary.pkl", "rb"))
    gf104 = pickle.load(open(DATA / "Geneformer_gc104M_token_dictionary.pkl", "rb"))
    scw = json.load(open(DATA / "scGPT_default_gene_vocab.json", encoding="utf-8"))
    scc = json.load(open(DATA / "scGPT_default_census_vocab.json", encoding="utf-8"))
    vocabs = {
        "Geneformer_gc30M": ({k for k in gf30 if k.startswith("ENSG")}, "ens"),
        "Geneformer_gc104M": ({k for k in gf104 if k.startswith("ENSG")}, "ens"),
        "scGPT_whole_human": (set(scw), "sym"),
        "scGPT_census": (set(scc), "sym"),
    }
    summary_rows = []
    for model, (vocab, kind) in vocabs.items():
        single = df["hcop_state"].eq("single_hcop_human")
        if kind == "ens":
            visible = single & df["hcop_human_ensembles"].isin(vocab)
        else:
            visible = single & df["hcop_human_symbols"].isin(vocab)
        df[f"visible_{model}"] = visible
        cat = np.select(
            [
                df["hcop_state"].eq("no_hcop_human"),
                df["hcop_state"].eq("multiple_hcop_human"),
                single & ~visible,
                single & visible,
            ],
            [
                "A_no_hcop_human",
                "B_multiple_hcop_human",
                "C_single_hcop_outside_vocab",
                "D_single_hcop_visible",
            ],
            default="unknown",
        )
        for c in np.unique(cat):
            summary_rows.append(
                {
                    "model": model,
                    "category": str(c),
                    "n_genes": int((cat == c).sum()),
                    "pct": round(100 * (cat == c).mean(), 3),
                }
            )

    # Expression-weighted and group metrics.
    tpm = pd.read_csv(
        DATA / "GSE71982_RSEM_TPM_Matrix.txt.gz",
        sep="\t",
        index_col=0,
        low_memory=False,
    )
    tpm.index = tpm.index.astype(str).str.replace('"', "", regex=False)
    tpm = tpm.drop(index=[x for x in ["EGFP", "tdTom"] if x in tpm.index])
    tpm = tpm.apply(pd.to_numeric, errors="coerce").fillna(0.0)
    phenos = []
    for p in sorted(DATA.glob("GSE71982_*PhenoData.txt.gz")):
        f = pd.read_csv(p, sep="\t")
        c = "Short_Name" if "Short_Name" in f.columns else "ShortSampleName"
        phenos.append(f[[c, "GroupID"]].rename(columns={c: "cell"}))
    pheno = pd.concat(phenos).drop_duplicates("cell")
    cells = [x for x in pheno["cell"] if x in tpm.columns]
    pheno = pheno.set_index("cell").loc[cells].reset_index()
    hair_groups = [
        x for x in pheno["GroupID"].astype(str).unique() if x == "HC" or x.startswith("HC (")
    ]
    hair_cells = pheno.loc[pheno["GroupID"].astype(str).isin(hair_groups), "cell"].tolist()
    nonhair = [x for x in cells if x not in set(hair_cells)]
    exp_rows = []
    for model in vocabs:
        vis = set(df.loc[df[f"visible_{model}"], "mouse_symbol"])
        for gname, cols in [("hair_cells", hair_cells), ("nonhair_cells", nonhair), ("all_301", cells)]:
            mass = tpm[cols].sum(axis=1)
            v = float(mass.loc[mass.index.isin(vis)].sum())
            exp_rows.append(
                {
                    "model": model,
                    "group": gname,
                    "visible_TPM_pct": 100 * v / float(mass.sum()),
                }
            )

    df.to_csv(OUT / "wp1_hcop_mapping_by_gene.tsv", sep="\t", index=False)
    pd.DataFrame(summary_rows).to_csv(OUT / "wp1_hcop_representability_summary.csv", index=False)
    pd.DataFrame(exp_rows).to_csv(OUT / "wp1_hcop_expression_weighted.csv", index=False)

    # Compare HCOP single state to NCBI and gOrth.
    comp = pd.read_csv(OUT / "wp1_mapping_resource_comparison.tsv", sep="\t", keep_default_na=False)
    merged = comp.merge(
        df[["mouse_symbol", "hcop_state", "hcop_human_ensembles"]], on="mouse_symbol", how="left"
    )
    table = pd.crosstab(merged["g_state"], merged["hcop_state"])
    table.to_csv(OUT / "wp1_hcop_vs_gorth_crosstab.csv")
    hcop_single_ncbi_single = merged[
        merged.hcop_state.eq("single_hcop_human") & merged.ncbi_state.eq("single_human_ortholog")
    ]
    concordant = int(
        (hcop_single_ncbi_single["hcop_human_ensembles"] == hcop_single_ncbi_single["human_ensembles"]).sum()
    )
    summary = {
        "hcop_rows_full_table": int(len(hcop)),
        "detected_genes": int(len(df)),
        "hcop_states": df["hcop_state"].value_counts().to_dict(),
        "hcop_single_ncbi_single_shared": int(len(hcop_single_ncbi_single)),
        "hcop_single_ncbi_single_ensembl_concordant": concordant,
        "concordant_pct": round(100 * concordant / len(hcop_single_ncbi_single), 3)
        if len(hcop_single_ncbi_single)
        else None,
        "gorth_vs_hcop_crosstab": table.to_dict(),
    }
    (OUT / "wp1_hcop_summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(summary, ensure_ascii=False, indent=2))
    print(pd.DataFrame(summary_rows).to_string(index=False))
    print(pd.DataFrame(exp_rows).to_string(index=False))


if __name__ == "__main__":
    main()
