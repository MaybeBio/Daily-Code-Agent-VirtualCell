"""Biology-focused audit of mapping loss across predefined inner-ear modules."""

from __future__ import annotations

import gzip
import json
import pathlib

import numpy as np
import pandas as pd
import requests
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests


ROOT = pathlib.Path(__file__).resolve().parents[2]
DATA = ROOT / "work/data"
WP1 = ROOT / "work/wp1"
OUT = ROOT / "work/wp6/modules"
OUT.mkdir(parents=True, exist_ok=True)


MODULES = {
    "mechanotransduction": [
        "Myo6", "Myo7a", "Myo3a", "Myo15a", "Cdh23", "Pcdh15", "Tmc1",
        "Tmc2", "Tmc3", "Lhfpl5", "Tmie", "Cib2", "Whrn", "Loxhd1",
        "Adgrv1", "Ush1c", "Ush1g", "Ush2a", "Clrn1", "Clrn2", "Pdzd7",
    ],
    "ihc_ohc_maturation": [
        "Slc26a5", "Ocm", "Slc17a8", "Otof", "Fgf8", "Atp2a3", "Cabp2",
        "Tbx2", "Kcnj13", "Fam19a3", "Calca", "Serpina1c", "Cacng2",
        "Strip2", "Msln1", "Veph1", "Atoh1", "Pou4f3", "Lhx3", "Barhl1",
        "Gfi1", "Isl1", "Insm1",
    ],
    "synapse_ion_channels": [
        "Slc17a8", "Otof", "Rims2", "Syt1", "Snap25", "Cacna1d", "Cacnb2",
        "Kcnma1", "Kcnq4", "Kcna2", "Kcnj13", "Atp1a3", "Atp2a3", "Slc1a3",
        "Gria2", "Grin2b", "Gria4", "Kcne1", "Kcnq1", "Bsnd", "Clcnka",
    ],
    "development_transcription": [
        "Atoh1", "Pou4f3", "Sox2", "Prox1", "Lhx3", "Barhl1", "Gfi1",
        "Isl1", "Insm1", "Hey2", "Hes1", "Hes5", "Fgfr3", "Fgfr1",
        "Jag1", "Notch1", "Six1", "Eya1", "Pax2", "Pax8", "Tbx2", "Tbx3",
    ],
    "classic_hair_markers": [
        "Myo6", "Myo7a", "Pou4f3", "Pvalb", "Cib2", "Atoh1", "Lhx3",
        "Barhl1", "Gfi1", "Tmc1",
    ],
}


def fetch_panelapp():
    path = OUT / "panelapp_deafness_panel_251.json"
    if not path.exists():
        data = requests.get(
            "https://panelapp.genomicsengland.co.uk/api/v1/panels/251/",
            timeout=60,
        ).json()
        path.write_text(json.dumps(data, indent=2), encoding="utf-8")
    else:
        data = json.loads(path.read_text(encoding="utf-8"))
    genes = [g["gene_data"]["gene_symbol"] for g in data["genes"] if g.get("entity_type") == "gene"]
    return genes, data


def parse_gene_info():
    biotype = {}
    lower_to_symbol = {}
    with gzip.open(DATA / "ncbi_mouse_gene_info.gz", "rt", errors="replace") as handle:
        header = [x.lstrip("#") for x in handle.readline().rstrip("\n").split("\t")]
        for line in handle:
            row = dict(zip(header, line.rstrip("\n").split("\t")))
            gid = row["GeneID"]
            biotype[gid] = row.get("type_of_gene", "unknown")
            lower_to_symbol[row["Symbol"].lower()] = row["Symbol"]
    return biotype, lower_to_symbol


def gorth_mapped():
    raw = pd.read_csv(WP1 / "gorth_raw.tsv", sep="\t", dtype=str, keep_default_na=False)
    raw = raw.replace({"N/A": "", "nan": "", "": ""})
    return set(
        raw.loc[raw.human_ensembl.str.startswith("ENSG"), "mouse_query"].astype(str)
    )


def main():
    panel_genes, panel = fetch_panelapp()
    modules = dict(MODULES)
    modules["hereditary_deafness_panelapp"] = panel_genes
    tpm = pd.read_csv(
        DATA / "GSE71982_RSEM_TPM_Matrix.txt.gz",
        sep="\t",
        index_col=0,
        low_memory=False,
    )
    tpm.index = tpm.index.astype(str).str.replace('"', "", regex=False)
    tpm = tpm.drop(index=[x for x in ["EGFP", "tdTom"] if x in tpm.index])
    tpm = tpm.apply(pd.to_numeric, errors="coerce").fillna(0)
    detected = set(tpm.index[tpm.max(axis=1) > 0])
    mass = tpm.sum(axis=1)
    ncbi = pd.read_csv(WP1 / "wp1_ncbi_mapping_by_gene.tsv", sep="\t", dtype=str, keep_default_na=False)
    hcop = pd.read_csv(WP1 / "wp1_hcop_mapping_by_gene.tsv", sep="\t", dtype=str, keep_default_na=False)
    mapping = ncbi.merge(
        hcop[["mouse_symbol", "hcop_state", "hcop_n_human"]],
        on="mouse_symbol",
        how="left",
    )
    mapping["ncbi_mapped"] = mapping.ncbi_state.eq("single_human_ortholog")
    mapping["hcop_single_mapped"] = mapping.hcop_state.eq("single_hcop_human")
    mapping["hcop_primary_mapped"] = ~mapping.hcop_state.isin(["no_hcop_human", ""])
    gorth = gorth_mapped()
    mapping["gorth_mapped"] = mapping.mouse_symbol.isin(gorth)
    biotype, lower_to_mouse = parse_gene_info()
    mapping["biotype"] = mapping.mouse_gene_id.map(biotype).fillna("unknown")
    lengths = pd.read_csv(
        ROOT / "work/wp6/controlled/mouse_gene_lengths.csv",
        dtype={"mouse_gene_id": str},
    )
    mapping = mapping.merge(
        lengths[["mouse_gene_id", "gene_length_bp"]],
        on="mouse_gene_id",
        how="left",
    )
    mapping["mean_tpm"] = mapping.mouse_symbol.map(mass)
    mapping["detected"] = mapping.mouse_symbol.isin(detected)
    mapping["log_mean_tpm"] = np.log1p(mapping.mean_tpm.fillna(0))
    mapping["log_length"] = np.log1p(mapping.gene_length_bp)
    mapping["length_missing"] = mapping.gene_length_bp.isna().astype(int)
    mapping["mean_tpm_scaled"] = (
        mapping.log_mean_tpm - mapping.log_mean_tpm.mean()
    ) / mapping.log_mean_tpm.std()
    mapping["length_scaled"] = (
        mapping.log_length.fillna(mapping.log_length.median()) - mapping.log_length.mean()
    ) / mapping.log_length.std()

    audit_rows, summary_rows = [], []
    for module, genes in modules.items():
        normalized = sorted(
            {lower_to_mouse.get(g.lower(), g) for g in genes}
        )
        in_module = mapping.mouse_symbol.isin(normalized)
        for gene in normalized:
            row = mapping.loc[mapping.mouse_symbol == gene]
            audit_rows.append(
                {
                    "module": module,
                    "gene": gene,
                    "defined_in_panel": True,
                    "detected_in_GSE71982": gene in detected,
                    "mean_tpm": float(mass.get(gene, 0.0)),
                    "ncbi_mapped": bool(row.ncbi_mapped.iloc[0]) if len(row) else False,
                    "gorth_mapped": bool(row.gorth_mapped.iloc[0]) if len(row) else False,
                    "hcop_single_mapped": bool(row.hcop_single_mapped.iloc[0]) if len(row) else False,
                    "hcop_primary_mapped": bool(row.hcop_primary_mapped.iloc[0]) if len(row) else False,
                    "biotype": row.biotype.iloc[0] if len(row) else "not_in_detected_mapping_table",
                    "gene_length_bp": row.gene_length_bp.iloc[0] if len(row) else np.nan,
                }
            )
        part = mapping[in_module & mapping.detected].copy()
        total_mass = part.mean_tpm.sum()
        for resource, col in [
            ("NCBI_single", "ncbi_mapped"),
            ("gOrth_unique", "gorth_mapped"),
            ("HCOP_strict_single", "hcop_single_mapped"),
            ("HCOP_primary_supported", "hcop_primary_mapped"),
        ]:
            retained = part.loc[part[col], "mean_tpm"].sum()
            summary_rows.append(
                {
                    "module": module,
                    "n_defined": len(normalized),
                    "n_detected": len(part),
                    "resource_policy": resource,
                    "gene_fraction_mapped": float(part[col].mean()) if len(part) else np.nan,
                    "expression_fraction_mapped": retained / total_mass if total_mass > 0 else np.nan,
                    "detected_mean_tpm": total_mass,
                }
            )
    module_audit = pd.DataFrame(audit_rows)
    module_summary = pd.DataFrame(summary_rows)
    module_audit.to_csv(OUT / "module_gene_audit.csv", index=False)
    module_summary.to_csv(OUT / "module_mapping_summary.csv", index=False)

    # Biotype-level mapping loss.
    bio = []
    for bt, part in mapping[mapping.detected].groupby("biotype"):
        mass_sum = part.mean_tpm.sum()
        bio.append(
            {
                "biotype": bt,
                "n_detected": len(part),
                "mean_tpm": mass_sum,
                "ncbi_single_fraction": part.ncbi_mapped.mean(),
                "gorth_unique_fraction": part.gorth_mapped.mean(),
                "hcop_single_fraction": part.hcop_single_mapped.mean(),
                "hcop_primary_fraction": part.hcop_primary_mapped.mean(),
                "hcop_single_expression_fraction": part.loc[part.hcop_single_mapped, "mean_tpm"].sum() / mass_sum if mass_sum > 0 else np.nan,
                "hcop_primary_expression_fraction": part.loc[part.hcop_primary_mapped, "mean_tpm"].sum() / mass_sum if mass_sum > 0 else np.nan,
            }
        )
    pd.DataFrame(bio).sort_values("n_detected", ascending=False).to_csv(
        OUT / "biotype_mapping_summary.csv", index=False
    )

    # Adjusted association between predefined module membership and strict-HCOP
    # mapping among genes visible under NCBI single mapping and detected here.
    model_df = mapping[mapping.detected & mapping.ncbi_mapped].copy()
    model_df["hcop_single"] = model_df.hcop_single_mapped.astype(int)
    results = []
    for module, genes in modules.items():
        normalized = {lower_to_mouse.get(g.lower(), g) for g in genes}
        model_df["module"] = model_df.mouse_symbol.isin(normalized).astype(int)
        formula = "hcop_single ~ module + mean_tpm_scaled + length_scaled"
        try:
            fit = smf.logit(formula, data=model_df).fit(disp=False, maxiter=200)
            coef = fit.params["module"]
            ci = fit.conf_int().loc["module"]
            results.append(
                {
                    "module": module,
                    "odds_ratio_hcop_single_mapping": float(np.exp(coef)),
                    "or_lo95": float(np.exp(ci.iloc[0])),
                    "or_hi95": float(np.exp(ci.iloc[1])),
                    "p_value": float(fit.pvalues["module"]),
                    "n_genes": len(model_df),
                    "n_module_detected_ncbi_visible": int(model_df.module.sum()),
                    "covariates": "log mean TPM and log gene length; biotype summarized separately",
                }
            )
        except Exception as exc:
            results.append({"module": module, "error": repr(exc)})
    results = pd.DataFrame(results)
    mask = results.p_value.notna()
    results.loc[mask, "q_value_bh"] = multipletests(
        results.loc[mask, "p_value"], method="fdr_bh"
    )[1]
    results.to_csv(OUT / "adjusted_module_hcop_loss_logistic.csv", index=False)
    meta = {
        "expression_data": "GSE71982 RSEM TPM, 301 cells; expression weighting uses gene-wise TPM mass",
        "module_source": "predeclared inner-ear marker/function panels; hereditary panel from Genomics England PanelApp panel 251 version " + str(panel.get("version")),
        "panel_app_url": "https://panelapp.genomicsengland.co.uk/panels/251/",
        "module_overlap": "allowed; adjusted models test modules one at a time",
        "adjustment": "log mean TPM and log gene length; biotype summarized separately",
    }
    (OUT / "metadata.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")
    print(module_summary[module_summary.resource_policy.eq("HCOP_strict_single")].to_string(index=False))
    print(results.to_string(index=False))


if __name__ == "__main__":
    main()
