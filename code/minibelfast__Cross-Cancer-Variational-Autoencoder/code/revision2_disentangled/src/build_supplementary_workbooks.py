"""Generate nine independent supplementary Excel workbooks from final outputs."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from openpyxl.styles import Font, PatternFill
from openpyxl.utils import get_column_letter

ROOT = Path(__file__).resolve().parent.parent
DOC = ROOT / "results" / "doc_inputs"
OUT = ROOT / "supplementary_tables"
OUT.mkdir(exist_ok=True)


def frame_from_json(path):
    data = json.loads(Path(path).read_text())
    rows = []
    def walk(obj, prefix=""):
        if isinstance(obj, dict):
            for k, v in obj.items():
                walk(v, f"{prefix}.{k}" if prefix else k)
        elif isinstance(obj, list):
            for index, value in enumerate(obj):
                walk(value, f"{prefix}[{index}]")
        else:
            rows.append((prefix, obj))
    walk(data)
    return pd.DataFrame(rows, columns=["field", "value"])


def write_book(filename, title, description, sheets):
    path = OUT / filename
    with pd.ExcelWriter(path, engine="openpyxl") as writer:
        pd.DataFrame({"Field": ["Title", "Description", "Revision"],
                      "Value": [title, description, "GPB-D-26-00334 revision 2; generated from executed outputs"]}).to_excel(
            writer, sheet_name="README", index=False)
        for name, frame in sheets.items():
            clean = frame.copy()
            for col in clean.columns:
                if clean[col].map(lambda x: isinstance(x, (dict, list, tuple))).any():
                    clean[col] = clean[col].map(lambda x: json.dumps(x, ensure_ascii=False) if isinstance(x, (dict, list, tuple)) else x)
            clean.to_excel(writer, sheet_name=name[:31], index=False)
        wb = writer.book
        for ws in wb.worksheets:
            ws.freeze_panes = "A2"
            if ws.title != "README" and ws.max_row > 1:
                ws.auto_filter.ref = ws.dimensions
            for cell in ws[1]:
                cell.font = Font(bold=True, color="FFFFFF")
                cell.fill = PatternFill("solid", fgColor="44546A")
            for col in range(1, ws.max_column + 1):
                values = [str(ws.cell(row=r, column=col).value or "") for r in range(1, min(ws.max_row, 200) + 1)]
                ws.column_dimensions[get_column_letter(col)].width = min(45, max(10, max(map(len, values), default=10) + 2))
    print("WROTE", path.name)


write_book("TableS1_Data_provenance.xlsx", "Table S1 | Data provenance and count integrity",
           "No raw expression matrices are redistributed. CRC exclusion is based on non-integer after_QC input.",
           {"Count_integrity": frame_from_json(DOC / "real" / "count_integrity.json"),
            "Spatial_manifest": pd.read_csv(ROOT / "tables" / "spatial_manifest.csv")})
write_book("TableS2_Unit_and_regression_tests.xlsx", "Table S2 | Unit and regression tests",
           "All listed tests passed; analysis completeness was checked after final outputs.",
           {"Model_tests": frame_from_json(DOC / "tests" / "unit_tests.json"),
            "Metric_tests": frame_from_json(DOC / "tests" / "real_metrics_tests.json"),
            "Completeness": frame_from_json(DOC / "analysis_completeness.json")})
raw = pd.read_csv(ROOT / "results" / "final_true_rare_ablation_raw.csv")
full = raw[raw.variant == "full"].set_index("seed")
deltas = []
for variant, group in raw.groupby("variant"):
    if variant in ["full", "matched_scVI"]:
        continue
    other = group.set_index("seed")
    row = {"variant": variant}
    for metric in ["ARI_broad", "rare_recall", "rare_isolated_f1", "rare_average_precision",
                   "shared_sample_probe", "shared_cancer_probe", "logfc_pearson", "iLISI"]:
        row[metric] = (other[metric] - full[metric]).mean()
    deltas.append(row)
s3_sheets = {"Raw_metrics": raw, "Summary": pd.read_csv(ROOT / "tables" / "simulation_true_rare_ablation_summary.csv"),
             "Paired_deltas": pd.DataFrame(deltas),
             "Baseline_FC_grid": pd.read_csv(ROOT / "results" / "median_grid" / "baseline_all_metrics.csv"),
             "Baseline_overall_rank": pd.read_csv(ROOT / "results" / "median_grid" / "baseline_ranking_medians.csv"),
             "Baseline_scIB_summary": pd.read_csv(ROOT / "results" / "median_grid" / "baseline_scib_summary.csv"),
             "Baseline_scIB_by_organ": pd.read_csv(ROOT / "results" / "median_grid" / "baseline_scib_by_organ.csv"),
             "Baseline_rank_by_organ": pd.read_csv(ROOT / "results" / "median_grid" / "baseline_ranking_by_organ.csv"),
             "Median_FC_grid": pd.read_csv(ROOT / "results" / "median_grid" / "ablation_all_metrics.csv"),
             "Median_overall_rank": pd.read_csv(ROOT / "results" / "median_grid" / "ablation_ranking_medians.csv"),
             "Extended_scIB_summary": pd.read_csv(ROOT / "results" / "median_grid" / "ablation_scib_summary.csv"),
             "All_FC_grid": pd.read_csv(ROOT / "results" / "median_grid" / "all_models_all_metrics.csv"),
             "All_scIB_summary": pd.read_csv(ROOT / "results" / "median_grid" / "all_models_scib_summary.csv"),
             "All_scIB_by_organ": pd.read_csv(ROOT / "results" / "median_grid" / "all_models_scib_by_organ.csv"),
             "Extended_scIB_by_organ": pd.read_csv(ROOT / "results" / "median_grid" / "ablation_scib_by_organ.csv"),
             "Extended_rank_by_organ": pd.read_csv(ROOT / "results" / "median_grid" / "ablation_ranking_by_organ.csv"),
             "Foundation_manifest": frame_from_json(ROOT / "results" / "foundation_manifest.json"),
             "Foundation_gene_mapping": pd.read_csv(ROOT / "results" / "simulated_gene_mapping.csv"),
             "Real_gene_mapping": pd.read_csv(ROOT / "results" / "real_gene_mapping.csv"),
             "Real_mapping_summary": frame_from_json(ROOT / "results" / "real_gene_mapping_summary.json"),
             "Mapping_correction": frame_from_json(ROOT / "results" / "spatial" / "foundation_mapping_correction.json"),
             "Resolution_stability": pd.read_csv(ROOT / "results" / "resolution_stability" / "resolution_stability_raw.csv"),
             "Resolution_by_condition": pd.read_csv(ROOT / "results" / "resolution_stability" / "resolution_stability_summary.csv"),
             "Resolution_by_method": pd.read_csv(ROOT / "results" / "resolution_stability" / "resolution_stability_method_summary.csv"),
             "scGPT_config": frame_from_json(ROOT / "results" / "scgpt_args.json"),
             "Geneformer_config": frame_from_json(ROOT / "results" / "geneformer_config.json"),
             "UMAP_manifest": frame_from_json(ROOT / "results" / "selected_condition_umaps" / "umap_manifest.json")}
write_book("TableS3_True_rare_simulation.xlsx", "Table S3 | True-rare and original-style FC-grid simulations",
           "Rare prevalence is approximately 2%; the original-style grid contains 2/3/4 organs, five FC values, three replicates, global and organ-stratified rankings, and scIB summaries.",
           s3_sheets)
write_book("TableS4_Simulation_matrix.xlsx", "Table S4 | Confounding, regime, and empirical NB matrix",
           "At complete confounding no factor-identifiability claim is made; undefined metrics remain missing.",
           {"Matrix": pd.read_csv(ROOT / "results" / "simulation_matrix_raw.csv")})
dev = DOC / "real" / "validation" / "development"
old_tables = json.loads((ROOT.parent / "一返" / "final_docgen" / "tables_content.json").read_text())
old_spec = old_tables["table1"]
method_parameters = pd.DataFrame([r for r in old_spec["rows"] if r[0] != "CC-VAE"], columns=old_spec["headers"])
for idx, row in method_parameters.iterrows():
    if row.iloc[0] == "scVI-default":
        method_parameters.loc[idx, old_spec["headers"][-1]] = "Default model settings; maximum 200 epochs with early stopping; seed = replicate"
    elif row.iloc[0] in ["scANVI", "scPoli"]:
        method_parameters.loc[idx, old_spec["headers"][-1]] = (row.iloc[-1]
            .replace("Maximum 50 epochs", "Maximum 100 epochs").replace("50 epochs", "100 epochs"))
new_parameter_rows = pd.DataFrame([
    ["HD-CC-VAE", "Raw integer counts; custom PyTorch", "Hierarchical sample/cancer prior; modular adversarial, retention, structure, and orthogonality objectives",
     "20 total latent (14+3+3); three two-layer 128-unit encoders; batch normalization; dropout 0.1; ZINB; residual scale 0.2; batch 128; Adam lr 10−3; weight decay 10−5; simulation weights 5/5/5/20 and real weights 1/1/1/5",
     "KL warmup 400; residual/adversarial/structure start 20/5/10; development 50 and final maximum 100 epochs; validation-ELBO selection; patience 20; final seeds 0–4"],
    ["Original CC-VAE wrapper", "Raw counts; original CrossCancerVAE wrapper", "Decoder-only sample conditioning; original implementation",
     "20 latent; 2 layers; dropout 0.1; ZINB; gene dispersion; batch 128; Adam lr 10−3; weight decay 10−5",
     "Maximum 150 epochs; early-stopping patience 20; seed = replicate"],
    ["Matched scVI", "Raw integer counts; scvi.model.SCVI", "Decoder-only sample conditioning; encode_covariates = False",
     "20 latent; 2 layers; 128 hidden; dropout 0.1; ZINB; gene dispersion; observed library; batch 128; Adam lr 10−3; weight decay 10−5",
     "KL warmup 400; development 50 and final maximum 100 epochs; validation-ELBO selection; patience 20; final seeds 0–4"],
    ["Tuned scVI", "Raw integer counts; scvi.model.SCVI", "Same as matched scVI; eight equal-budget development trials",
     "Matched architecture; selected learning rate 0.002; other locked parameters identical to matched scVI",
     "KL warmup 400; development 50 and final maximum 100 epochs; validation-ELBO selection; patience 20; final seeds 0–4"],
    ["scGPT", "Raw counts; official continual-pretrained checkpoint", "Zero-shot; no fine-tuning",
     "512-dimensional CLS embedding; 12 layers; 8 heads; hidden 512; max sequence 1200; n_bins 51; checkpoint SHA ad0252a1",
     "Official embed_data; vocabulary-mapped genes; no model fitting"],
    ["Geneformer V2-104M", "Raw counts; official V2-104M safetensors", "Zero-shot; rank-value tokenization; second-last layer",
     "768-dimensional cell embedding; 12 layers; 12 heads; hidden 768; checkpoint SHA fff5cba2",
     "Official TranscriptomeTokenizer + EmbExtractor; no model fitting"],
], columns=old_spec["headers"])
method_parameters = pd.concat([method_parameters, new_parameter_rows], ignore_index=True)
write_book("TableS5_Development_and_locked_models.xlsx", "Table S5 | Equal-budget development and locked models",
           "Eight trials per family on donor split 0; selection rule and simulation-only amendment are recorded.",
           {"All_method_parameters": method_parameters,
            "HD_trials": pd.read_csv(dev / "hd" / "metrics_grouped.csv"),
            "HD_joint_secondary": pd.read_csv(dev / "hd" / "metrics_grouped_shared_cancer.csv"),
            "scVI_trials": pd.read_csv(dev / "scvi" / "metrics_grouped.csv"),
            "Locked_models": frame_from_json(dev / "locked_models.json")})
final_frames = []
for cohort in ["validation", "discovery"]:
    for path in sorted((DOC / "real" / cohort).glob("final_*_raw.csv")):
        frame = pd.read_csv(path)
        frame.insert(0, "source_table", path.name)
        if "cohort" not in frame.columns:
            frame.insert(0, "cohort", cohort)
        final_frames.append(frame)
write_book("TableS6_Final_real_five_seed.xlsx", "Table S6 | Five-seed final real-data results",
           "Shared-only, shared+cancer, grouped, transductive, HD-CC-VAE, and tuned-scVI rows are retained.",
           {"All_final_runs": pd.concat(final_frames, ignore_index=True),
            "Mean_SD": pd.read_csv(ROOT / "tables" / "real_five_seed_summary.csv")})
write_book("TableS7_Eight_method_baselines.xlsx", "Table S7 | Eight-method transductive baselines",
           "All methods were rerun on the ZINB-valid validation and discovery cohorts.",
           {"Validation": pd.read_csv(ROOT / "tables" / "validation_eight_method_baselines.csv"),
            "Discovery": pd.read_csv(ROOT / "tables" / "discovery_eight_method_baselines.csv")})
write_book("TableS8_Real_component_ablations.xlsx", "Table S8 | Real-data component ablations",
           "One locked donor fold per cohort; complete, one-component, split-only, and shuffled-ID controls.",
           {"Validation": pd.read_csv(ROOT / "results" / "real" / "validation_ablation.csv"),
            "Discovery": pd.read_csv(ROOT / "results" / "real" / "discovery_ablation.csv")})
write_book("TableS9_Scaling_spatial_environment.xlsx", "Table S9 | Scalability, spatial statistics, and environment",
           "Five-epoch scaling is separate from final quality. Strict target-held-out and 18-model transductive spatial tracks are separated. Only CAF_Remodelling was evaluable for corrected Moran's I; models without compatible corrected-expression outputs are not assigned zero.",
           {"Scalability": pd.read_csv(ROOT / "tables" / "scalability.csv"),
            "HD_spatial": pd.read_csv(ROOT / "results" / "spatial" / "hd_metrics.csv"),
            "scVI_spatial": pd.read_csv(ROOT / "results" / "spatial" / "scvi_metrics.csv"),
            "Corrected_Moran": pd.read_csv(ROOT / "results" / "spatial" / "corrected_morans_i.csv"),
            "All_spatial_targets": pd.read_csv(ROOT / "results" / "spatial" / "all_models_target_metrics.csv"),
            "All_spatial_summary": pd.read_csv(ROOT / "results" / "spatial" / "all_models_method_summary.csv"),
            "All_spatial_ranks": pd.read_csv(ROOT / "results" / "spatial" / "all_models_method_ranks.csv"),
            "All_spatial_Moran": pd.read_csv(ROOT / "results" / "spatial" / "all_models_morans_i.csv"),
            "All_spatial_recall": pd.read_csv(ROOT / "results" / "spatial" / "all_models_class_recall.csv"),
            "All_spatial_runs": pd.read_csv(ROOT / "results" / "spatial" / "all_models_run_metadata.csv"),
            "Domain_map_metrics": pd.read_csv(ROOT / "results" / "spatial" / "domain_maps" / "domain_metrics.csv"),
            "Domain_color_key": pd.read_csv(ROOT / "results" / "spatial" / "domain_maps" / "domain_color_key.csv"),
            "Domain_map_manifest": frame_from_json(ROOT / "results" / "spatial" / "domain_maps" / "domain_map_manifest.json"),
            "Domain_map_validation": frame_from_json(ROOT / "results" / "spatial" / "domain_maps" / "validation.json"),
            "Runtime_environment": frame_from_json(DOC / "env" / "runtime_versions.json"),
            "Package_versions": pd.read_csv(DOC / "env" / "pip_freeze.txt", header=None, names=["package_version"])})
print("ALL SUPPLEMENTARY WORKBOOKS GENERATED")
