"""Rebuild all 53 responses with revision-2 evidence and actual manuscript line IDs."""
import json
from datetime import date
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OLD = json.loads((ROOT.parent / "一返" / "final_docgen" / "response_content.json").read_text())
R = json.loads((ROOT / "results" / "results_summary.json").read_text())
GRID = pd.read_csv(ROOT / "results" / "median_grid" / "ablation_all_metrics.csv")
BASELINE = pd.read_csv(ROOT / "results" / "median_grid" / "baseline_all_metrics.csv")
RANK = pd.read_csv(ROOT / "results" / "median_grid" / "ablation_ranking_medians.csv").set_index("variant")
BASELINE_RANK = pd.read_csv(ROOT / "results" / "median_grid" / "baseline_ranking_medians.csv").set_index("variant")
SCIB = pd.read_csv(ROOT / "results" / "median_grid" / "ablation_scib_summary.csv").set_index("variant")
SPATIAL_ALL = pd.read_csv(ROOT / "results" / "spatial" / "all_models_method_summary.csv").set_index("method")
RESOLUTION_METHOD = pd.read_csv(ROOT / "results" / "resolution_stability" / "resolution_stability_method_summary.csv").set_index("method_label")


def v(cohort, mode, embedding, model, metric):
    return R["real"][cohort][mode][embedding][model][f"{metric}_mean"]


def f(x):
    return f"{x:.4f}"


def grid_metric(variant, metric, baseline=False):
    frame = BASELINE if baseline else GRID
    return frame.loc[frame.variant == variant, metric].median()


original_grid_response = (
    f"In the direct original-grid reproduction across two, three, and four organs, original CC-VAE had median ARI {f(grid_metric('original_ccvae', 'ARI', True))}, "
    f"ASW {f(grid_metric('original_ccvae', 'Silhouette_Bio', True))}, and F1 {f(grid_metric('original_ccvae', 'F1_DEG', True))}, "
    f"compared with default-scVI values {f(grid_metric('scvi_default', 'ARI', True))}, {f(grid_metric('scvi_default', 'Silhouette_Bio', True))}, "
    f"and {f(grid_metric('scvi_default', 'F1_DEG', True))} (Overall ranks {BASELINE_RANK.loc['original_ccvae', 'Overall']:.0f} and {BASELINE_RANK.loc['scvi_default', 'Overall']:.0f}). "
    f"With only four ablations and median-only plotting, the full HD-CC-VAE had ARI {f(grid_metric('full', 'ARI'))}, "
    f"ASW {f(grid_metric('full', 'Silhouette_Bio'))}, and F1 {f(grid_metric('full', 'F1_DEG'))}; default scVI had "
    f"{f(grid_metric('scvi_default', 'ARI'))}, {f(grid_metric('scvi_default', 'Silhouette_Bio'))}, and {f(grid_metric('scvi_default', 'F1_DEG'))}. "
    f"Its original rank-based Overall was {RANK.loc['full', 'Overall']:.0f} versus {RANK.loc['scvi_default', 'Overall']:.0f} for scVI, "
    f"while no-structure ranked {RANK.loc['no_struct', 'Overall']:.0f}. Complete scIB results are in Figure S7: full HD-CC-VAE scored "
    f"{f(SCIB.loc['full', 'scib_Overall_score'])} on the biological/batch trade-off, compared with {f(SCIB.loc['scvi_default', 'scib_Overall_score'])} "
    f"for default scVI, {f(SCIB.loc['seurat_v5', 'scib_Overall_score'])} for Seurat v5, {f(SCIB.loc['scANVI', 'scib_Overall_score'])} for scANVI, "
    f"{f(SCIB.loc['scPoli', 'scib_Overall_score'])} for scPoli, {f(SCIB.loc['scgpt', 'scib_Overall_score'])} for scGPT, and "
    f"{f(SCIB.loc['geneformer', 'scib_Overall_score'])} for Geneformer. Figure S8a–d additionally shows saved-embedding UMAPs for the four requested conditions. "
    "Thus, the ablations explain specific leakage and rare-state effects, not a universal improvement over scVI."
)


spatial_best_ba_key = SPATIAL_ALL["cross_slide_balanced_accuracy"].idxmax()
spatial_best_ba = SPATIAL_ALL.loc[spatial_best_ba_key, "cross_slide_balanced_accuracy"]
spatial_best_ba_method = SPATIAL_ALL.loc[spatial_best_ba_key, "method_label"]
spatial_best_coherence_key = SPATIAL_ALL["spatial_coherence"].idxmax()
spatial_best_coherence = SPATIAL_ALL.loc[spatial_best_coherence_key, "spatial_coherence"]
spatial_best_coherence_method = SPATIAL_ALL.loc[spatial_best_coherence_key, "method_label"]
spatial_all_response = (
    f"We additionally completed a unified 18-model transductive-expression spatial benchmark. Mean balanced accuracy for the HD shared embedding was {f(SPATIAL_ALL.loc['full', 'cross_slide_balanced_accuracy'])}, "
    f"compared with {f(SPATIAL_ALL.loc['scvi_default', 'cross_slide_balanced_accuracy'])} for default scVI and {f(spatial_best_ba)} for the highest-ranked method ({spatial_best_ba_method}). "
    f"Mean HD spatial coherence was {f(SPATIAL_ALL.loc['full', 'spatial_coherence'])}; the highest was {f(spatial_best_coherence)} for {spatial_best_coherence_method}. "
    "Target labels were hidden separately for every scANVI fit. Corrected Moran's I was computed for ten models with compatible corrected-expression outputs and recorded as not applicable for the other eight, rather than assigned zero. All 144 model-target rows are provided in Figure S9 and Table S9. Target-specific spatial-domain maps for all 18 models and eight slides are additionally provided in Figure S11, with spot-level labels, cluster counts, and complete cluster-ID/RGB colour keys in Table S9 and Figure S11; no universal spatial advantage is claimed."
)


review = {
    "Opening assessment": (["The revision replaces the configured conditional-scVI workflow rather than defending it as a new architecture. HD-CC-VAE now has separate shared/cancer/sample encoders, a hierarchical sample prior, residual ZINB decoding, and independently ablatable objectives. All performance statements were rewritten to include negative donor-transfer, discovery, spatial, rare-F1/AP, and mixing results."], ["intro.3", "mm.model.h", "disc.2"]),
    "Major concern 1 — methodological novelty over scVI": (["Equations 1–5 now define the factorized posterior, sample-and-cancer conditional prior, bottlenecked residual decoder, ELBO, and modular objective. The residual mean decoder cannot bypass z_sample through a sample one-hot input. Corrected expression is sample-ID invariant by construction. A dedicated Methods subsection now contrasts the single-scVI posterior/prior/decoder/ELBO with each HD-CC-VAE component and lists the matched backbone and training conditions. Split-only, no-prior, no-residual, no-adversarial, and shuffled-ID controls directly test these architectural distinctions."], ["mm.model.1", "EQ1", "EQ2", "EQ3", "EQ4", "EQ5", "mm.compare.1", "mm.compare.2", "mm.compare.3"]),
    "Major concern 2 — unexplained performance difference from scVI": (["We agree that the original uniform-outperformance claim was not interpretable, and we have withdrawn it. (i) Complete hyperparameters for every method are now listed in Table 1 and Table S5, including the eight equal-budget development trials for HD-CC-VAE and scVI. (ii) All compared methods use identical cells, raw-count requirements, 2,000 HVGs, cell order, evaluation scripts, clustering settings, and random seeds where applicable. Both variational models use 20 latent dimensions, ZINB, the same KL warmup, and validation-ELBO checkpoint selection. (iii) Three-seed component ablations are reported in Table S3 and Figure 2, and real-data ablations in Table S8 and Figure 4. The complete model did not exceed matched scVI on broad ARI (both 1.0000). It had higher rare recall (0.8066 versus 0.6753) and logFC correlation (0.9947 versus 0.9661), but lower rare isolated F1 (0.2320 versus 0.4074) and iLISI (0.2093 versus 0.2845). Removing the combined adversarial/retention module increased the shared sample probe from 0.4045 to 0.9585; removing cross-branch invariance increased the z_sample-to-cancer probe from 0.4905 to 0.7913; removing retention reduced sample-branch retention from 0.9828 to 0.4376; and removing residual decoding reduced rare recall to 0.4862. Structure and orthogonality removal did not consistently reduce performance, so no independent benefit is claimed for them. In real validation, split-only also exceeded the complete model on biological score (0.4662 versus 0.4344).", original_grid_response], ["mm.ctrl.1", "mm.ctrl.2", "mm.ctrl.3", "res.sim.1", "res.sim.2", "res.grid.1", "res.grid.2", "res.grid.3", "res.abl.1", "res.real.1"]),
    "Major concern 3 — real-data benchmarking and stronger baselines": (["Both real cohorts now have scIB-style metrics, class recall, donor-transfer balanced accuracy, latent probes, and within-sample logFC preservation. Eight additional methods were rerun on the ZINB-valid cells. Five-seed donor-held-out and transductive comparisons use equally tuned scVI; grouped test cells do not contribute to training, early stopping, or neighbour loss."], ["mm.ctrl.1", "mm.real.1", "res.real.2", "res.trans.2"]),
    "Minor concern 1 — references and GEO accessions": (["References and accessions were rechecked. The count audit additionally showed that six CRC samples contained continuous after_QC values; GEO's RAW archive contained the same matrices, not raw UMI counts. These samples were excluded without rounding. The ZINB-valid validation cohort and full provenance are documented in Table S1."], ["mm.data.1", "data"]),
    "Minor concern 2 — data leakage and cohort independence": (["Known technical replicates were merged into donors. Development used validation donor split 0, locked validation used untouched split 1, and discovery did not participate in tuning. Test donors were excluded from fitting, early stopping, and structure edges. We explicitly disclose that HVG selection is fixed transductively, so this is not a fully inductive preprocessing pipeline."], ["mm.real.1", "disc.3"]),
    "Minor concern 3 — clustering nomenclature and reproducibility": ([f"We have removed the earlier Cc_C/Har_C labels as biological nomenclature and now treat numeric cluster IDs as arbitrary evaluation labels. For the original Figure 2 evaluation, neighbourhood graphs use k = 15, Leiden resolution is 1.0, and random_state is 0 under the recorded Scanpy defaults. The scIB and spatial implementations additionally record igraph, two iterations, directed = False, k = 15, and seed 0. Model seeds are 0/1/2 in the original grid and are distinguished from the downstream clustering seed. Real and spatial analyses use 2,000 HVGs; the original simulation retains all 2,000 simulated genes without method-specific HVG optimization. KMeans class recall is reported separately from Leiden clustering. We also completed 128 resolution evaluations over 0.2–2.0 for original CC-VAE, default scVI, Harmony, and HD-CC-VAE in four representative conditions. Median adjacent-resolution ARI was {f(RESOLUTION_METHOD.loc['HD-CC-VAE','adjacent_ARI_median'])}, {f(RESOLUTION_METHOD.loc['Original CC-VAE','adjacent_ARI_median'])}, {f(RESOLUTION_METHOD.loc['Default scVI','adjacent_ARI_median'])}, and {f(RESOLUTION_METHOD.loc['Harmony','adjacent_ARI_median'])}, respectively. Cluster counts nevertheless varied with resolution (HD-CC-VAE {RESOLUTION_METHOD.loc['HD-CC-VAE','n_clusters_min']:.0f}–{RESOLUTION_METHOD.loc['HD-CC-VAE','n_clusters_max']:.0f}; original CC-VAE {RESOLUTION_METHOD.loc['Original CC-VAE','n_clusters_min']:.0f}–{RESOLUTION_METHOD.loc['Original CC-VAE','n_clusters_max']:.0f}; default scVI {RESOLUTION_METHOD.loc['Default scVI','n_clusters_min']:.0f}–{RESOLUTION_METHOD.loc['Default scVI','n_clusters_max']:.0f}; Harmony {RESOLUTION_METHOD.loc['Harmony','n_clusters_min']:.0f}–{RESOLUTION_METHOD.loc['Harmony','n_clusters_max']:.0f}), so we do not interpret these partitions as stable biological subtypes. Complete results are provided in Figure S10 and Table S3."], ["mm.stats.3", "mm.stats.4", "res.cluster.1", "code"]),
    "Minor concern 4 — statistical reporting and over-claiming": (["Three-seed simulations and five-seed real comparisons are reported descriptively with mean/SD; underpowered significance tests were not added. Spatial Moran tests use 199 permutations and BH correction. Claims of comprehensive superiority were removed, and all negative trade-offs are stated in Results and Discussion."], ["mm.stats.1", "res.sim.1", "disc.2"]),
    "Minor concern 5 — figure quality and labeling": (["Figure 1 was redrawn as a high-resolution PNG and SVG architecture diagram. Result figures are generated from saved tables, with shared-only and joint embeddings distinguished and negative panels retained. Figure and supplementary numbering is checked programmatically."], ["res.arch.1", "res.sim.1", "res.spatial.1"]),
    "Minor concern 6 — scalability": (["A new isolated-process benchmark measures HD-CC-VAE and tuned scVI on identical 10,000, 25,000, 50,000, 100,000, and 200,000-cell integer-count subsets using a fixed five-epoch budget. Wall time and peak CPU/GPU memory are reported separately from final model performance."], ["mm.stats.2", "res.scal.1"]),
    "Comment 1 — spatial transcriptomics": (["All eight HEST slides were reanalysed by leave-one-slide-out training. HD-CC-VAE did not outperform scVI on mean transfer or coherence, and this negative result is retained. Only CAF_Remodelling had enough HVG markers for corrected Moran analysis; we therefore do not claim four-programme validation.", spatial_all_response], ["mm.real.2", "res.spatial.1", "res.spatial.2", "res.spatial.3", "disc.3"]),
    "Comment 2 — other modalities and clinical covariates": (["No unsupported multi-omic or clinical extension was added. The present revision is limited to transcriptomic counts, sample/cancer labels, and spatial coordinates. Clinical-covariate and multi-modal hierarchical priors remain future work requiring suitable data and validation."], ["disc.3", "disc.4"]),
    "Comment 3 — dominant biology, confounding, and 20-dimensional latent space": (["The total remains 20 dimensions but is allocated as 14 shared, 3 cancer, and 3 sample dimensions after fixed-capacity sensitivity analysis. Biological-dominant, technical-dominant, and 0–100% confounding experiments are included. Complete confounding is explicitly non-identifiable even when broad clustering remains high."], ["mm.model.1", "mm.sim.1", "res.sim.3"]),
    "Comment 4 — experimental validation": (["No wet-lab validation was performed or implied. Rare-state evidence comes from an explicitly simulated approximately 2% programme and marker-based real evaluations; its limitations are stated. Experimental validation of newly hypothesized states remains necessary and is not replaced by computational metrics."], ["mm.sim.1", "disc.3", "disc.4"]),
    "Comment 1 — formal mathematical formulation": (["The Methods now specify the factorized Gaussian posterior, hierarchical sample prior, reparameterized ZINB generative model, KL schedule, residual correction, and complete modular loss in Equations 1–5. The prior mean and variance, decoder inputs, and correction operation are all defined."], ["mm.model.h", "EQ1", "EQ2", "EQ3", "EQ4", "EQ5"]),
    "Comment 2 — multi-level confounding": (["The sample prior is conditioned on sample and cancer embeddings with sample-specific variance. Adversarial sample invariance is evaluated within cancer, while cancer and cross-branch leakage have separate probes. Confounding sensitivity includes a 100% negative control for which no identifiable decomposition is claimed."], ["mm.model.2", "mm.obj.1", "res.sim.3"]),
    "Comment 3 — additional baselines and scIB metrics": (["Matched/tuned scVI, scANVI, scPoli, Harmony, BBKNN, Scanorama, Seurat RPCA, and uncorrected PCA are included where applicable. The original-style grid now includes two, three, and four organs. Figure S8a–d provides cell-type- and patient-coloured UMAPs for 4-organs/FC2.0, 3-organs/FC2.0, 3-organs/FC1.5, and 4-organs/FC1.5 across all displayed models. Metrics distinguish biological conservation, within-stratum mixing, class/rare recovery, donor transfer, and latent leakage; no single composite or UMAP is used as sole evidence."], ["mm.ctrl.1", "mm.ctrl.3", "mm.stats.1", "res.grid.3", "res.trans.2"]),
    "Comment 4 — training and hyperparameter details": (["We report 14+3+3 latent dimensions, 128-unit two-layer encoders, batch normalization, dropout 0.1, ZINB likelihood, batch size 128, Adam settings, 400-epoch KL warmup, component warmups, validation-ELBO selection, early stopping, equal eight-trial tuning budgets, and locked five-seed evaluation."], ["mm.model.1", "mm.obj.3", "mm.ctrl.1"]),
}

line_defaults = {
    "E0 — Method article format": ["title", "abstract", "data", "code"],
    "E1": ["authors", "corr"], "E2": ["credit"], "E3": ["orcid"], "E4": ["intro.1"], "E5": ["data"],
    "E6": ["mm.data.1", "data"], "E7": ["data", "code"], "E8": ["authors", "credit"],
    "E9": ["authors", "credit"], "E10": ["credit"], "E11": ["title", "ack"], "E12": ["intro.3", "results.h"],
    "E13": ["abstract", "intro.1"], "E14": ["title", "results.h"], "E15": ["mm.stats.1", "EQ1"],
    "E16": ["abstract", "keywords"], "E17": ["title", "authors", "stats"], "E18": ["title", "results.h", "disc.h"],
    "E19": ["mm.stats.1"], "E20": ["disc.h", "ethics.h", "data.h", "code.h"], "E21": ["ethics"],
    "E22": ["mm.data.1", "data"], "E23": ["coi"], "E24": ["ack"], "E25": ["ai"], "E26": ["orcid"],
    "E27": ["intro.1", "mm.data.1"], "E28": ["res.arch.1", "res.spatial.1"],
    "E29": ["res.sim.2", "res.spatial.1"], "E30": ["mm.real.1", "res.spatial.1"],
    "E31": ["res.arch.1", "res.spatial.1"], "E32": ["res.sim.1", "res.real.2"],
    "E33": ["res.arch.1", "res.sim.1", "res.spatial.1"], "E34": ["code"],
}

editorial_overrides = {
    "E0 — Method article format": "The article is formatted as a Method paper with HD-CC-VAE in the title and running title, a project URL at the end of the Abstract, and Data/Code availability sections. Title-page counts are computed from final content.",
    "E6": "Public input provenance is verified in Methods and Table S1. New metrics, annotations, assignments, and run manifests are supplied in Tables S1–S9 and the reproducibility archive. No unavailable reviewer link is invented.",
    "E7": "No new raw sequencing data were generated, so new GSA/GWH deposition is not applicable. The new HD-CC-VAE code is supplied in the reproducibility archive; we do not claim that the public GitHub repository or BioCode has already been updated. Author-account actions remain mandatory and no accession is claimed.",
    "E12": "Every review item appears in black with its response in blue. Locations use actual marked-manuscript line numbers extracted after Word rendering; no response-only figure or estimated line-number fallback is used.",
    "E16": "Abbreviations were checked at first use in the Abstract, main text, legends, and table notes. No separate Abbreviations section is introduced.",
    "E17": "The original author order and affiliations are retained. Title/running-title characters, word/reference/figure/table counts, supplementary counts, and abstract words are computed from final content.",
    "E20": "Methods, Results, Discussion, declarations, References, legends, and Supplementary material are ordered explicitly for this Method article; Ethical statement, Data/Code availability, CRediT, Competing interests, Acknowledgments, AI declaration, and ORCID are separate sections.",
    "E22": "Data availability lists generated metrics, annotations, donor assignments, and output manifests. Input accessions and the CRC count exclusion are documented in Methods and Table S1.",
    "E29": "The Supplementary material section lists File S1, Figures S1–S11, and Tables S1–S9 using the actual revision-2 files.",
    "E30": "File S1 contains supplementary methods; Figures S1–S11 and Tables S1–S9 are independent files. Numbering follows first citation in the revised main text and is programmatically checked.",
    "E31": "The architecture was redrawn and result figures are generated from revision-2 outputs as high-resolution PNG/SVG files; the four-condition UMAP summaries are additionally supplied as PNG and three-page PDF files. No obsolete CC-VAE panels or third-party figure reuse are introduced.",
}

items = []
for item in OLD["items"]:
    new = {"section": item["section"], "id": item["id"], "comment": item["comment"],
           "quote": None, "figure": None}
    if item["section"].startswith("Reviewer"):
        response, lines = review[item["id"]]
        new["response"], new["lines"] = response, lines
    else:
        response = editorial_overrides.get(item["id"], " ".join(item["response"]))
        new["response"] = [response]
        new["lines"] = line_defaults[item["id"]]
    items.append(new)

D = {
    "manuscript": "Hierarchical disentangled CC-VAE for interpretable cross-cancer single-cell and spatial integration",
    "title": "Point-by-point response to editors and reviewers — GPB-D-26-00334",
    "date": date.today().strftime("%d %B %Y"),
    "intro": "We thank the editors and reviewers for their detailed assessment. The revision implements a new hierarchical disentangled architecture and repeats the analysis with matched tuning, controlled truth, donor/slide holdouts, and negative controls. All 53 comments are addressed below. Numerical claims derive from saved revision-2 outputs; author-specific Editorial Manager actions, ORCID validation, signatures, external uploads, and database-account submissions are not represented as completed. Locations refer to actual lines in the marked revised manuscript.",
    "items": items,
}
(HERE / "response_content.json").write_text(json.dumps(D, indent=2, ensure_ascii=False))
print(f"WROTE {len(items)} response items")
