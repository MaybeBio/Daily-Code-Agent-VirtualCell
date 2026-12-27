import gzip
import json
import pathlib
import pickle
import re

import numpy as np
import pandas as pd


ROOT = pathlib.Path(__file__).resolve().parents[2]
DATA = ROOT / "work" / "data"
OUT = ROOT / "work" / "wp1"


def load_tpm_symbols():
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
    for path in sorted(DATA.glob("GSE71982_*PhenoData.txt.gz")):
        frame = pd.read_csv(path, sep="\t")
        name_col = "Short_Name" if "Short_Name" in frame.columns else "ShortSampleName"
        phenos.append(frame[[name_col, "GroupID"]].rename(columns={name_col: "cell"}))
    pheno = pd.concat(phenos, ignore_index=True).drop_duplicates("cell")
    cells = [x for x in pheno["cell"] if x in tpm.columns]
    tpm = tpm[cells]
    detected = tpm.index[tpm.max(axis=1) > 0].astype(str)
    robust = tpm.index[(tpm > 1).sum(axis=1) >= 3].astype(str)
    return detected, robust


def parse_mouse_info():
    exact = {}
    synonym_hits = {}
    with gzip.open(DATA / "ncbi_mouse_gene_info.gz", "rt", errors="replace") as f:
        header = [x.lstrip("#") for x in f.readline().rstrip("\n").split("\t")]
        for line in f:
            parts = line.rstrip("\n").split("\t")
            row = dict(zip(header, parts))
            symbol = row.get("Symbol", "")
            gene_id = row.get("GeneID", "")
            if symbol and symbol != "-":
                exact[symbol] = gene_id
                synonym_hits.setdefault(symbol.lower(), set()).add(gene_id)
            for syn in row.get("Synonyms", "").split("|"):
                if syn and syn != "-":
                    synonym_hits.setdefault(syn.lower(), set()).add(gene_id)
    return exact, synonym_hits


def parse_human_info():
    gene_to_symbol = {}
    gene_to_ensembl = {}
    with gzip.open(DATA / "ncbi_human_gene_info.gz", "rt", errors="replace") as f:
        header = f.readline().rstrip("\n").split("\t")
        for line in f:
            parts = line.rstrip("\n").split("\t")
            row = dict(zip(header, parts))
            gid = row.get("GeneID", "")
            gene_to_symbol[gid] = row.get("Symbol", "")
            m = re.search(r"Ensembl:(ENSG\d+)", row.get("dbXrefs", ""))
            if m:
                gene_to_ensembl[gid] = m.group(1)
    return gene_to_symbol, gene_to_ensembl


def parse_orthologs():
    pairs = []
    relationships = {}
    with gzip.open(DATA / "ncbi_gene_orthologs.gz", "rt", errors="replace") as f:
        header = [x.lstrip("#") for x in f.readline().rstrip("\n").split("\t")]
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 5:
                continue
            row = dict(zip(header, parts))
            t1, t2 = row["tax_id"], row["Other_tax_id"]
            if t1 == "10090" and t2 == "9606":
                mouse, human = row["GeneID"], row["Other_GeneID"]
            elif t1 == "9606" and t2 == "10090":
                human, mouse = row["GeneID"], row["Other_GeneID"]
            else:
                continue
            rel = row["relationship"]
            relationships[rel] = relationships.get(rel, 0) + 1
            pairs.append((mouse, human, rel))
    return pd.DataFrame(pairs, columns=["mouse_gene_id", "human_gene_id", "relationship"]), relationships


def main():
    detected, robust = load_tpm_symbols()
    mouse_exact, mouse_syn = parse_mouse_info()
    human_symbol, human_ensembl = parse_human_info()
    pairs, relationships = parse_orthologs()
    print("ortholog pair rows", len(pairs), relationships, flush=True)

    # Keep NCBI ortholog records; retain relationship for audit but treat all as candidate
    # unless a gene has more than one human GeneID.
    human_ids_by_mouse = (
        pairs.groupby("mouse_gene_id")["human_gene_id"]
        .agg(lambda x: sorted(set(x)))
        .to_dict()
    )

    resolution = {}
    for symbol in set(detected).union(set(robust)):
        if symbol in mouse_exact:
            resolution[symbol] = (mouse_exact[symbol], "exact_symbol")
        else:
            hits = mouse_syn.get(symbol.lower(), set())
            if len(hits) == 1:
                resolution[symbol] = (next(iter(hits)), "unique_synonym")
            elif len(hits) > 1:
                resolution[symbol] = ("", "ambiguous_synonym")
            else:
                resolution[symbol] = ("", "unresolved")

    rows = []
    for symbol in detected:
        mouse_gid, how = resolution.get(symbol, ("", "unresolved"))
        human_ids = human_ids_by_mouse.get(mouse_gid, []) if mouse_gid else []
        human_ens = sorted(
            {human_ensembl[x] for x in human_ids if x in human_ensembl}
        )
        human_syms = sorted(
            {human_symbol[x] for x in human_ids if x in human_symbol and human_symbol[x]}
        )
        if not mouse_gid:
            state = "mouse_symbol_unresolved"
        elif len(human_ens) == 0:
            state = "no_human_ortholog"
        elif len(human_ens) > 1:
            state = "multiple_human_orthologs"
        else:
            state = "single_human_ortholog"
        rows.append(
            {
                "mouse_symbol": symbol,
                "mouse_resolution": how,
                "mouse_gene_id": mouse_gid,
                "ncbi_state": state,
                "human_gene_ids": "|".join(human_ids),
                "human_ensembles": "|".join(human_ens),
                "human_symbols": "|".join(human_syms),
                "relationship": "|".join(
                    sorted(
                        set(
                            pairs.loc[
                                pairs["mouse_gene_id"] == mouse_gid,
                                "relationship",
                            ].astype(str)
                        )
                    )
                )
                if mouse_gid
                else "",
            }
        )
    ncbi = pd.DataFrame(rows)

    with open(DATA / "Geneformer_gc30M_token_dictionary.pkl", "rb") as handle:
        gf30 = pickle.load(handle)
    with open(DATA / "Geneformer_gc104M_token_dictionary.pkl", "rb") as handle:
        gf104 = pickle.load(handle)
    with open(DATA / "scGPT_default_gene_vocab.json", encoding="utf-8") as handle:
        sc_whole = json.load(handle)
    with open(DATA / "scGPT_default_census_vocab.json", encoding="utf-8") as handle:
        sc_census = json.load(handle)
    vocabs = {
        "Geneformer_gc30M": ({k for k in gf30 if k.startswith("ENSG")}, "ensembl"),
        "Geneformer_gc104M": ({k for k in gf104 if k.startswith("ENSG")}, "ensembl"),
        "scGPT_whole_human": (set(sc_whole), "symbol"),
        "scGPT_census": (set(sc_census), "symbol"),
    }
    summary_rows = []
    for model, (vocab, key) in vocabs.items():
        if key == "ensembl":
            single = ncbi["ncbi_state"].eq("single_human_ortholog")
            visible = single & ncbi["human_ensembles"].isin(vocab)
        else:
            single = ncbi["ncbi_state"].eq("single_human_ortholog")
            visible = single & ncbi["human_symbols"].isin(vocab)
        cat = np.select(
            [
                ncbi["ncbi_state"].eq("mouse_symbol_unresolved"),
                ncbi["ncbi_state"].eq("no_human_ortholog"),
                ncbi["ncbi_state"].eq("multiple_human_orthologs"),
                single & (~visible),
                single & visible,
            ],
            [
                "A0_mouse_symbol_unresolved",
                "A_no_human_ortholog",
                "B_multiple_human_orthologs",
                "C_single_ortholog_outside_vocab",
                "D_single_ortholog_visible",
            ],
            default="unknown",
        )
        for c in pd.unique(cat):
            summary_rows.append(
                {
                    "model": model,
                    "category": c,
                    "n_genes": int((cat == c).sum()),
                    "pct": round(100 * (cat == c).mean(), 3),
                }
            )
        ncbi[f"category_{model}"] = cat
        ncbi[f"visible_{model}"] = visible

    ncbi.to_csv(OUT / "wp1_ncbi_mapping_by_gene.tsv", sep="\t", index=False)
    pd.DataFrame(summary_rows).to_csv(
        OUT / "wp1_ncbi_representability_summary.csv", index=False
    )

    # Compare gOrth snapshot and NCBI mapping on detected genes.
    g = pd.read_csv(OUT / "gorth_raw.tsv", sep="\t", keep_default_na=False, dtype=str)
    g = g.replace({"N/A": "", "": ""})
    gsum = g.groupby("mouse_query").agg(
        g_ens=(
            "human_ensembl",
            lambda x: sorted({v for v in x if str(v).startswith("ENSG")}),
        )
    )
    comp = ncbi.set_index("mouse_symbol").join(gsum, how="left")
    comp["g_n"] = comp["g_ens"].apply(lambda x: len(x) if isinstance(x, list) else 0)
    comp["n_n"] = comp["ncbi_state"].map(
        {
            "single_human_ortholog": 1,
            "multiple_human_orthologs": 2,
            "no_human_ortholog": 0,
            "mouse_symbol_unresolved": 0,
        }
    )
    comp["concordant_single"] = False
    candidate_idx = comp.index[(comp["g_n"] == 1) & (comp["n_n"] == 1)]
    for idx in candidate_idx:
        g_ens = comp.at[idx, "g_ens"]
        if isinstance(g_ens, list) and g_ens and g_ens[0] == comp.at[idx, "human_ensembles"]:
            comp.at[idx, "concordant_single"] = True
    comp["g_state"] = np.select(
        [comp["g_n"] == 0, comp["g_n"] > 1, comp["g_n"] == 1],
        ["g_none", "g_multiple", "g_single"],
        default="missing",
    )
    table = pd.crosstab(comp["g_state"], comp["ncbi_state"])
    table.to_csv(OUT / "wp1_mapping_resource_crosstab.csv")
    comp.reset_index()[
        [
            "mouse_symbol",
            "mouse_resolution",
            "mouse_gene_id",
            "ncbi_state",
            "human_ensembles",
            "human_symbols",
            "g_state",
            "g_ens",
            "concordant_single",
        ]
    ].to_csv(OUT / "wp1_mapping_resource_comparison.tsv", sep="\t", index=False)

    summary = {
        "ncbi_detected_genes": int(len(ncbi)),
        "mouse_resolution": ncbi["mouse_resolution"].value_counts().to_dict(),
        "ncbi_states": ncbi["ncbi_state"].value_counts().to_dict(),
        "ortholog_relationship_counts": relationships,
        "mapping_resource_crosstab": table.to_dict(),
        "single_single_concordant": int(comp["concordant_single"].sum()),
        "single_both_total": int(((comp["g_n"] == 1) & (comp["n_n"] == 1)).sum()),
    }
    (OUT / "wp1_ncbi_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(json.dumps(summary, ensure_ascii=False, indent=2))
    print(pd.DataFrame(summary_rows).to_string(index=False))


if __name__ == "__main__":
    main()
