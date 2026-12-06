"""Build a fully result-derived revision-2 manuscript content JSON."""
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OLD = ROOT.parent / "一返" / "final_docgen" / "manuscript_content.json"
R = json.loads((ROOT / "results" / "results_summary.json").read_text())
SCALABILITY = pd.read_csv(ROOT / "tables" / "scalability.csv")
ORIGINAL_GRID = pd.read_csv(ROOT / "results" / "median_grid" / "ablation_all_metrics.csv")
ORIGINAL_BASELINE = pd.read_csv(ROOT / "results" / "median_grid" / "baseline_all_metrics.csv")
ORIGINAL_RANK = pd.read_csv(ROOT / "results" / "median_grid" / "ablation_ranking_medians.csv").set_index("variant")
BASELINE_RANK = pd.read_csv(ROOT / "results" / "median_grid" / "baseline_ranking_medians.csv").set_index("variant")
SPATIAL_ALL = pd.read_csv(ROOT / "results" / "spatial" / "all_models_method_summary.csv").set_index("method")
RESOLUTION_METHOD = pd.read_csv(ROOT / "results" / "resolution_stability" / "resolution_stability_method_summary.csv").set_index("method_label")
OLD_C = json.loads(OLD.read_text())
P = []


def add(id, text, style="Body", changed=True):
    if style == "H2" and text.startswith("H2 "):
        text = text[3:]
    P.append({"id": id, "text": text, "style": style, "changed": changed})


def val(cohort, mode, embedding, model, metric):
    return R["real"][cohort][mode][embedding][model][f"{metric}_mean"]


def sim(variant, metric):
    return R["simulation"]["ablation"][variant][f"{metric}_mean"]


def f(x):
    return f"{x:.4f}"


def scal(model):
    return SCALABILITY[(SCALABILITY.model == model) & (SCALABILITY.cells == 200000)].iloc[0]


def grid(variant, metric):
    return ORIGINAL_GRID.loc[ORIGINAL_GRID.variant == variant, metric].median()


def baseline_metric(variant, metric):
    return ORIGINAL_BASELINE.loc[ORIGINAL_BASELINE.variant == variant, metric].median()


def grank(method):
    return ORIGINAL_RANK.loc[method, "Overall"]


def baseline_rank(method):
    return BASELINE_RANK.loc[method, "Overall"]


def oldpara(id):
    return next(x["text"] for x in OLD_C["paragraphs"] if x["id"] == id)


TITLE = "Hierarchical disentangled CC-VAE for interpretable cross-cancer single-cell and spatial integration"
RUNNING = "Hierarchical disentangled CC-VAE"
add("title", TITLE, "Title")
add("authors", oldpara("authors"), "Authors", False)
for key in ["aff1", "aff2", "aff3", "aff4", "corr"]:
    add(key, oldpara(key), "Affiliation", False)
add("running", f"Running title: {RUNNING}", "Meta", False)

abstract = (
    "Cross-cancer single-cell integration must remove sample effects without discarding lineage, rare-state, and cancer-associated programmes. "
    "We replaced the previous conditional scVI configuration with a custom hierarchical disentangled CC-VAE (HD-CC-VAE). "
    "Separate encoders represent shared biological, cancer-associated, and sample-residual states (14, 3, and 3 dimensions). "
    "A sample-conditional hierarchical prior, bottlenecked residual ZINB decoder, within-cancer adversarial invariance, retention classifiers, expression-neighbour preservation, and cross-covariance penalties are independently ablatable. "
    f"In three controlled simulations, broad-state ARI was {f(sim('full','ARI_broad'))}; corrected-expression log-fold-change correlation was {f(sim('full','logfc_pearson'))} for HD-CC-VAE and {f(sim('matched_scVI','logfc_pearson'))} for matched scVI, whereas rare isolated F1 and batch mixing were less favourable. "
    f"Using the biologically decoded shared+cancer embedding, five-seed donor-held-out validation gave mean (ARI+NMI)/2 values of {f(val('validation','grouped','joint','hd','bio_primary'))} and {f(val('validation','grouped','shared','scvi','bio_primary'))} for HD-CC-VAE and tuned scVI; donor-transfer accuracy remained lower. "
    "Discovery and spatial analyses showed dataset-dependent trade-offs rather than uniform superiority. "
    "HD-CC-VAE therefore provides an interpretable factorization with competitive performance in selected settings, while its negative controls, leakage, rare-state limitations, and non-identifiability under complete confounding are explicitly reported. "
    "Project page: https://github.com/minibelfast/Cross-Cancer-Variational-Autoencoder."
)
add("stats", "Title characters: TITLE_CHARS | Running-title characters: RUNNING_CHARS | Word count: WORD_COUNT | Abstract words: ABSTRACT_WORDS | Keywords: 6 | Figures: 5 | Tables: 2 | Supplementary figures: 11 | Supplementary tables: 9 | References: REF_COUNT", "Meta", False)
add("abstract.h", "Abstract", "H1", False)
add("abstract", abstract)
add("keywords.h", "Keywords", "H1", False)
add("keywords", "single-cell transcriptomics; disentangled variational autoencoder; hierarchical prior; batch integration; tumour microenvironment; spatial transcriptomics")

add("intro.h", "Introduction", "H1", False)
add("intro.1", "Single-cell and spatial transcriptomics now permit direct comparison of tumour ecosystems across cancers, donors, and studies. The resulting analytical problem is not merely to remove technical variation: an integration method must retain cell lineage, state, and cancer-associated programmes while avoiding donor-dominated neighbourhoods. Variational autoencoders provide a probabilistic framework for this task, but a single latent vector does not identify which variation is shared, cancer-associated, or sample-specific {{scvi,scvitools}}.")
add("intro.2", "Disentangled representation learning offers a route to separate these sources of variation, while gradient-reversal domain adaptation provides a mechanism for label-conditional invariance {{gronbech,higgins,ganin}}. However, architectural naming alone is insufficient evidence of disentanglement. Posterior collapse, residual-decoder bypass, adversarial/retention conflict, and non-identifiability under perfect batch–biology confounding can all produce misleadingly simple or irreproducible representations. These failure modes require explicit probes, ablations, and negative controls.")
add("intro.3", "Here we replace the earlier conditional-scVI CC-VAE with a custom hierarchical disentangled model, HD-CC-VAE. The revision makes five changes: separate branch encoders; a sample-conditional hierarchical prior; a bottlenecked additive residual ZINB decoder; modular invariance and retention objectives; and donor/slide-held-out validation with matched tuning budgets. We evaluate both the shared branch and the shared+cancer biological embedding used by the decoder. The study is designed as a falsifiable methods comparison, not as a claim that every component or every dataset must favour the new model.")

add("mm.h", "Material and methods", "H1", False)
add("mm.data.h", "H2 Cohorts, count integrity, and independent reference labels", "H2")
add("mm.data.1", "Two fixed single-cell cohorts were reused for cell selection only. After detecting continuous after_QC values in six CRC samples, we excluded those samples from new ZINB fitting rather than rounding them into counts. The ZINB-valid validation cohort contained 43,716 cells, 21 GBM/NSCLC/PDAC samples, and 2,000 reselected HVGs; discovery contained 50,000 integer-count cells from four cancers. Eight HEST Visium slides supplied the spatial benchmark {{ccrcc,blca,hcc,brca,nsclc,gbm,pdac,hest}}. Dataset provenance and count checks are summarized in Table S1.")
add("mm.data.2", "Reference cell types were assigned independently of every integration embedding using raw log-normalized expression and predefined marker modules. High-confidence assignments and margins were retained for evaluation; cycling was treated as a state rather than a lineage. No marker or cell-type label entered model training. Known technical replicates were merged into donor groups before partitioning.")
add("mm.model.h", "H2 Hierarchical disentangled generative model", "H2")
add("mm.model.1", "HD-CC-VAE uses three branch-specific two-layer encoders (128 hidden units, batch normalization, ReLU, dropout 0.1) for z_shared, z_cancer, and z_sample. Their dimensions are 14, 3, and 3, giving the same total latent dimension as the 20-dimensional scVI controls. The factorized Gaussian posterior is")
add("EQ1", "EQ1", "Equation")
add("mm.model.2", "The shared and cancer branches use standard normal priors. The sample branch uses partial pooling across samples within a cancer through a learned sample-and-cancer embedding product and sample-specific prior variance:")
add("EQ2", "EQ2", "Equation")
add("mm.model.3", "The biological decoder receives z_shared and z_cancer but not sample ID. The residual mean decoder receives only z_sample, has no output bias, and therefore cannot bypass the sample latent through a one-hot sample input. With observed library size ℓ and gene-wise ZINB dispersion, the mean rate is")
add("EQ3", "EQ3", "Equation")
add("mm.model.4", "Corrected expression omits the residual term. Consequently, changing only the supplied sample ID leaves corrected expression unchanged. Zero-inflation logits receive all latents and sample ID. The KL contribution follows the installed scVI trajectory min[1,(epoch−1)/400], and the variational objective is")
add("EQ4", "EQ4", "Equation")
add("mm.obj.h", "H2 Modular invariance, retention, structure, and orthogonality", "H2")
add("mm.obj.1", "Gradient reversal enforces sample invariance of z_shared within each cancer and cancer invariance of z_shared. Cross-branch de-leakage applies sample invariance to z_cancer after within-cancer centring and cancer invariance to z_sample. Retention classifiers predict sample from both sample posterior and prior means and cancer from z_cancer. These objectives use only sample and cancer labels {{ganin}}.")
add("mm.obj.2", "Expression-neighbour preservation penalizes z_shared distances for within-sample neighbours in raw log-expression PCA space. In grouped analyses, any edge touching a validation or test cell is removed from training. Pairwise normalized cross-covariances provide the orthogonality penalty. The complete objective is")
add("EQ5", "EQ5", "Equation")
add("mm.obj.3", "The residual, adversarial, and structure components start after 20, 5, and 10 epochs, respectively. Checkpoints are eligible only after all active scheduled components have started. Both HD-CC-VAE and scVI select checkpoints by validation ELBO. Training uses Adam, batch size 128, and early-stopping patience 20.")
add("mm.compare.h", "Direct architectural comparison with scVI", "H2")
add("mm.compare.1", "In the matched scVI configuration used here, a single encoder maps each cell to one 20-dimensional latent vector z_i with a standard normal prior {{scvi,scvitools}}. The ZINB decoder receives the sample covariate b_i directly, such that log μ_i = log ℓ_i + log-softmax[h_η(z_i,b_i)]. Thus, sample-dependent expression is generated through the same decoder used for biological reconstruction, and the single latent vector has no explicitly designated shared, cancer, or sample subspaces. The scVI objective is the ZINB ELBO with KL scheduling; it contains no hierarchical sample prior, branch-specific retention classifier, expression-neighbour term, or cross-branch covariance penalty. Its integration output is the single latent vector, whereas normalized expression can be generated for an observed or common reference batch.")
add("mm.compare.2", "HD-CC-VAE differs at the posterior, prior, decoder, correction, and optimization levels. Equation 1 factorizes the posterior into z_shared, z_cancer, and z_sample using separate encoders. Equation 2 gives z_sample a sample-and-cancer-conditional hierarchical prior rather than a global standard normal. Equation 3 restricts biological mean decoding to f_sc(z_shared,z_cancer) and routes sample residuals through f_b(z_sample), whose input contains neither sample one-hot IDs nor a global output bias. Corrected expression is obtained by deleting this residual, rather than merely changing the decoder covariate. Equation 5 further introduces within-cancer sample invariance, cancer invariance, cross-branch de-leakage, posterior/prior retention, expression-neighbour preservation, orthogonality, and residual regularization. The primary biological representation for downstream integration is [z_shared,z_cancer], because both branches enter the biological decoder; z_shared alone is reported separately as a branch-sensitivity analysis.")
add("mm.compare.3", "The comparison is otherwise deliberately matched. Both models use 20 total latent dimensions, two-layer 128-unit encoders with batch normalization and dropout 0.1, observed library size, gene-wise ZINB dispersion, batch size 128, Adam optimization, the same 400-epoch KL warmup, validation-ELBO checkpoint selection, and equal development-tuning budgets. Therefore, novelty is not attributed to using a VAE, reparameterization, batch normalization, ZINB, or sample-conditioned decoding individually. It resides specifically in the hierarchical factorization, the non-bypassable residual generative path, residual-free correction, and explicit information-allocation objectives. These mechanisms impose testable inductive biases but do not guarantee a unique biological decomposition, especially when sample and biology are completely confounded.")
add("mm.ctrl.h", "H2 Matched comparisons, ablations, and negative controls", "H2")
add("mm.ctrl.1", "Default scVI, matched scVI, tuned scVI, scANVI, scPoli, Harmony, BBKNN, Scanorama, Seurat RPCA, and uncorrected PCA were evaluated where applicable {{scvi,scanvi,scpoli,harmony,bbknn,scanorama,seurat}}. Real development used eight trials for each of HD-CC-VAE and scVI on the same donor fold. The predeclared rule maximized (ARI+NMI)/2 subject to iLISI and rare-recall non-inferiority. The selected real configuration used weights 1, 1, 1, and 5 for shared, cross, cancer, and retention objectives; tuned scVI used learning rate 0.002. The simulation default used 5, 5, 5, and 20. Table 1 summarizes the architecture, likelihood/objective, optimization, epoch budget, and seed for all 14 non-ablation spatial models.")
add("mm.ctrl.2", "One-component-at-a-time ablations removed total adversarial loss, cross-branch invariance, shared-cancer invariance, retention, structure, orthogonality, hierarchical prior, or residual mean decoding. Split-only and shuffled-sample-ID controls were included. At complete confounding, no factor-identifiability claim is made.")
add("mm.ctrl.3", "Seurat v5 RPCA, scANVI, and scPoli were included as additional integration baselines. The official continual-pretrained scGPT checkpoint and Geneformer V2-104M checkpoint were used for zero-shot embedding with their official tokenization and embedding functions; no fine-tuning was performed. For these foundation models, the arbitrary simulated Gene_i labels were consistently mapped to shared Ensembl identifiers required by the model vocabularies. This mapping is an implementation requirement, not evidence of biologically meaningful marker identity, and is disclosed as a limitation. The same scIB implementation computed kBET, iLISI/cLISI, graph connectivity, ASW-batch, ASW-label, and a 0.6 biological-conservation/0.4 batch-removal trade-off score for every model. For real spatial inputs, exact gene symbols were matched separately to shared scGPT/Geneformer vocabularies, retaining 1,931 of 2,000 genes and excluding 69 unmatched genes; no arbitrary simulation mapping was reused. The original-style grid covered two, three, and four organs, five FC values, and three replicates. UMAPs for 4-organs/FC2.0, 3-organs/FC2.0, 3-organs/FC1.5, and 4-organs/FC1.5 used saved replicate-0 embeddings, 15 neighbours, and random seed 0; BBKNN retained its native-graph UMAP.")
add("mm.sim.h", "H2 Controlled and independent simulations", "H2")
add("mm.sim.1", "The latent simulator generated known shared, cancer, sample, and nonlinear technical effects. A separate expression programme defined a genuinely rare state in approximately 2% of cells. Confounding levels were 0%, 50%, 70%, 90%, and 100%, with linear, biological-dominant, and technical-dominant sensitivity analyses. A second simulator used empirical expression margins, gene-set programmes, and negative-binomial sampling rather than latent-linear generation.")
add("mm.sim.2", "Evaluation included broad ARI/NMI, rare recall, isolated-label F1, AUROC, average precision, latent sample/cancer probes, corrected biological log-fold-change correlation, and scIB-derived mixing metrics. scVI expression was decoded to a common reference batch, not its observed-batch output.")
add("mm.real.h", "H2 Real and spatial validation", "H2")
add("mm.real.1", "Development used validation donor split 0; locked validation used untouched donor split 1, and discovery was not used for tuning. Final grouped and transductive analyses used five model seeds. Donor test cells did not contribute to fitting, early stopping, or neighbour loss. The fixed HVG space defines a donor-held-out model evaluation in a transductive feature space, not a fully inductive preprocessing pipeline. Donor allocations are shown in Figure S1.")
add("mm.real.2", "Spatial validation left out each target slide, retained its same-cancer paired slide in training, and selected an early-stopping slide from another cancer. Target-only categories were retained. Evaluation used cross-slide balanced accuracy, target label silhouette, spatial-domain coherence, and permutation Moran's I for corrected programmes with sufficient HVG markers (Figure S2). A separate unified transductive-expression track compared 18 models on all spots with identical random train/validation indices. scANVI was refit per target with that target's labels set to Unknown; other integrations did not use cell labels. This track was not pooled with the strict target-held-out comparison. Corrected Moran's I was computed only for models yielding a common-reference or residual-free expression matrix; other models were recorded as not applicable. Target-specific Leiden partitions were additionally rendered in tissue coordinates for every model and slide using the same k, resolution, and seed as the coherence analysis; cluster IDs were treated as arbitrary and were not matched across methods. A complete cluster-ID/RGB colour key was supplied for every method-target pair.")
add("mm.stats.h", "H2 Statistical and computational analysis", "H2")
add("mm.stats.1", "Five-seed results are summarized by mean and SD; three-seed simulations are descriptive and are not subjected to underpowered significance testing. Spatial permutation P values use 199 permutations and Benjamini–Hochberg correction. Analyses used Python 3.10, PyTorch 2.4.1, scvi-tools 1.3.3, Scanpy 1.11.5, and matched RTX 3090 GPUs {{scanpy,scvitools}}.")
add("mm.stats.2", "Scalability used identical 10,000, 25,000, 50,000, 100,000, and 200,000-cell integer-count subsets. HD-CC-VAE and tuned scVI ran in isolated processes with the same five-epoch budget; wall time and peak CPU/GPU memory were recorded independently of final integration performance.")
add("mm.stats.3", "For the original-grid evaluation, neighbourhood graphs used 15 nearest neighbours and Leiden clustering used resolution 1.0 and random_state 0 under Scanpy 1.11.5 defaults (leidenalg flavor). The scIB and spatial implementations explicitly used igraph, two iterations, directed = False, k = 15, and seed 0; six spatial neighbours were used only for domain coherence. Real and spatial analyses retained 2,000 HVGs. The original simulation retained all 2,000 simulated genes for model input; the 1,000-HVG flag was computed once and was not separately optimized for any model. Model seeds were 0/1/2 in the original grid, while the downstream clustering seed was fixed at 0. KMeans class recall used the known class count and n_init = 10 and was not conflated with Leiden clustering. The earlier Cc_C and Har_C labels were removed as biological nomenclature; numeric cluster IDs are treated as arbitrary evaluation labels.")
add("mm.stats.4", "Resolution stability was assessed without retraining by clustering the saved original CC-VAE, default-scVI, Harmony, and HD-CC-VAE embeddings for 4-organs/FC2.0, 3-organs/FC2.0, 3-organs/FC1.5, and 4-organs/FC1.5. Resolutions were 0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.5, and 2.0, with k = 15 and seed 0. We recorded cluster count, ARI/NMI to the reference subtype, ARI between adjacent resolutions, and ARI to the resolution-1.0 partition. This 128-row analysis uses replicate 0 and is descriptive for four representative conditions rather than a claim of universal resolution robustness.")

add("results.h", "Results", "H1", False)
add("res.arch.h", "H2 A custom, non-collapsed hierarchical architecture", "H2")
add("res.arch.1", "Figure 1 summarizes the generative model and evaluation design. The implementation passed forward/backward, zero-weight ablation, pure-structure-objective, train-only-neighbour, KL-warmup, corrected-expression batch-independence, shuffled-label, empty-edge, short-training, and 128-cell overfitting tests. The overfitting run reduced ELBO to 59.7% of its initial value (Table S2). The final real model had 1,372,992 parameters, close to the matched scVI backbone rather than orders of magnitude larger.")
add("res.sim.h", "H2 Controlled recovery with explicit trade-offs", "H2")
add("res.sim.1", f"In the three true-rare ablation series (48–55 rare cells per 2,400), the complete model achieved broad ARI {f(sim('full','ARI_broad'))}, rare recall {f(sim('full','rare_recall'))}, and corrected logFC correlation {f(sim('full','logfc_pearson'))}. Matched scVI had broad ARI {f(sim('matched_scVI','ARI_broad'))}, rare recall {f(sim('matched_scVI','rare_recall'))}, and logFC correlation {f(sim('matched_scVI','logfc_pearson'))}. However, rare isolated F1 was {f(sim('full','rare_isolated_f1'))} versus {f(sim('matched_scVI','rare_isolated_f1'))}, and iLISI was {f(sim('full','iLISI'))} versus {f(sim('matched_scVI','iLISI'))} (Table S3 and Figure 2).")
add("res.sim.2", f"Removing all adversarial/retention objectives increased shared sample and cancer probes to {f(sim('no_adv','shared_sample_probe'))} and {f(sim('no_adv','shared_cancer_probe'))}. Removing cross-branch invariance increased z_sample-to-cancer probe accuracy to {f(sim('no_cross_adv','sample_cancer_probe'))}; removing retention reduced cancer- and sample-branch retention probes. Residual ablation reduced rare recall and mixing. Structure and orthogonality ablations did not yield consistent independent gains, so their separate contributions remain uncertain (Figure S3 and Table S3).")
add("res.sim.3", "Across 24 additional matrix jobs, the empirical negative-binomial generator favoured HD-CC-VAE for broad structure but not rare average precision or logFC correlation. High technical dominance and 90% confounding reduced biological or mixing performance. At 100% confounding, no within-cancer sample-mixing strata were available and factor allocation was treated as non-identifiable, despite high broad-state clustering (Figure S4, Figure S5, Figure S6, and Table S4).")
tradeoff_labels = {"scvi_default": "default scVI", "seurat_v5": "Seurat v5", "scANVI": "scANVI",
                   "scPoli": "scPoli", "scgpt": "scGPT", "geneformer": "Geneformer"}
higher_tradeoff = [label for method, label in tradeoff_labels.items()
                   if grid(method, "scib_Overall_score") > grid("full", "scib_Overall_score")]
tradeoff_comparison = (", ".join(higher_tradeoff) + " had higher biological/batch trade-off scores than HD-CC-VAE"
                       if higher_tradeoff else "no included method had a higher biological/batch trade-off score than HD-CC-VAE")

add("res.grid.h", "H2 Direct reproduction of the original Figure 2 metrics", "H2")
add("res.grid.1", f"We first reproduced the original baseline with the original CC-VAE wrapper and default scVI implementation. Across three replicates per original FC/organ condition (two, three, or four organs), median ARI was {f(baseline_metric('original_ccvae','ARI'))} for the original CC-VAE and {f(baseline_metric('scvi_default','ARI'))} for default scVI; median ASW was {f(baseline_metric('original_ccvae','Silhouette_Bio'))} and {f(baseline_metric('scvi_default','Silhouette_Bio'))}, and median DEG-F1 was {f(baseline_metric('original_ccvae','F1_DEG'))} and {f(baseline_metric('scvi_default','F1_DEG'))}. The original-definition Overall ranks were {baseline_rank('original_ccvae'):.0f} and {baseline_rank('scvi_default'):.0f}, reproducing the close baseline rather than an artificial capacity-controlled gain. The uncorrected, Harmony, and BBKNN baselines were also rerun with the original settings.")
add("res.grid.2", f"With the original backbone/training schedule and only four ablations, complete CC-VAE had median ARI {f(grid('full','ARI'))}, ASW {f(grid('full','Silhouette_Bio'))}, and F1 {f(grid('full','F1_DEG'))}; default scVI had {f(grid('scvi_default','ARI'))}, {f(grid('scvi_default','Silhouette_Bio'))}, and {f(grid('scvi_default','F1_DEG'))}. Median ARI values for no-adversarial, no-hierarchy, no-residual, and no-structure were {f(grid('no_adv','ARI'))}, {f(grid('no_hierarchy','ARI'))}, {f(grid('no_residual','ARI'))}, and {f(grid('no_struct','ARI'))}, respectively; these descriptive comparisons do not presuppose a component benefit. Overall ranks were full model {grank('full'):.0f}, no-structure {grank('no_struct'):.0f}, scANVI {grank('scANVI'):.0f}, Seurat v5 {grank('seurat_v5'):.0f}, scPoli {grank('scPoli'):.0f}, and scVI {grank('scvi_default'):.0f}. scGPT and Geneformer had Overall rank {grank('scgpt'):.0f} and {grank('geneformer'):.0f}, respectively. These are median values without error intervals (Figure 2 and Table S3).")
add("res.grid.3", f"The complete scIB analysis showed that {tradeoff_comparison}. scGPT and Geneformer had median ARI {f(grid('scgpt','ARI'))} and {f(grid('geneformer','ARI'))}, compared with {f(grid('scvi_default','ARI'))} for default scVI. kBET, iLISI/cLISI, graph connectivity, ASW-batch, ASW-label, and the biological-conservation/batch-removal score are reported for every model in Figure S7 and Table S3. UMAPs for 4-organs/FC2.0, 3-organs/FC2.0, 3-organs/FC1.5, and 4-organs/FC1.5 visualize all original baselines, the complete model and four ablations, and the additional deep-learning and foundation models, coloured by cell type and patient batch (Figure S8a–d). These visualizations complement rather than replace the quantitative metrics. Foundation-model outputs were generated from the official continual-pretrained scGPT checkpoint and Geneformer V2-104M checkpoint, not random initialization.")
add("res.real.h", "H2 Donor-held-out real-data validation", "H2")
add("res.real.1", "The predeclared shared-only development comparison was negative: the selected HD configuration did not exceed tuned scVI on biological score or donor transfer. Because the decoder uses both biological branches, shared+cancer was then evaluated as a declared secondary embedding; this analysis did not erase the shared-only result and both are reported (Table S5).")
add("res.real.2", f"In five-seed locked validation, shared+cancer HD-CC-VAE and tuned scVI had biological scores {f(val('validation','grouped','joint','hd','bio_primary'))} and {f(val('validation','grouped','shared','scvi','bio_primary'))}, and donor-transfer balanced accuracies {f(val('validation','grouped','joint','hd','donor_transfer_balanced_accuracy'))} and {f(val('validation','grouped','shared','scvi','donor_transfer_balanced_accuracy'))}. iLISI was higher for HD-CC-VAE ({f(val('validation','grouped','joint','hd','iLISI'))} versus {f(val('validation','grouped','shared','scvi','iLISI'))}), whereas rare recall was lower. The shared-only biological score was {f(val('validation','grouped','shared','hd','bio_primary'))} (Table 2 and Figure 3).")
add("res.real.3", f"Discovery grouped results were similar in magnitude: joint HD and scVI biological scores were {f(val('discovery','grouped','joint','hd','bio_primary'))} and {f(val('discovery','grouped','shared','scvi','bio_primary'))}; transfer accuracies were {f(val('discovery','grouped','joint','hd','donor_transfer_balanced_accuracy'))} and {f(val('discovery','grouped','shared','scvi','donor_transfer_balanced_accuracy'))}. HD-CC-VAE had higher within-sample logFC correlation ({f(val('discovery','grouped','joint','hd','within_sample_logfc_pearson'))} versus {f(val('discovery','grouped','shared','scvi','within_sample_logfc_pearson'))}) and lower shared sample-probe accuracy.")
add("res.trans.h", "H2 Transductive performance and baseline context", "H2")
add("res.trans.1", f"Validation transductive analysis showed near-identical biological scores for joint HD-CC-VAE and scVI ({f(val('validation','transductive','joint','hd','bio_primary'))} and {f(val('validation','transductive','shared','scvi','bio_primary'))}). Rare recall was {f(val('validation','transductive','joint','hd','rare_recall'))} versus {f(val('validation','transductive','shared','scvi','rare_recall'))}, while logFC correlation and iLISI favoured scVI. The corresponding overall scores were {f(val('validation','transductive','joint','hd','Overall_score'))} and {f(val('validation','transductive','shared','scvi','Overall_score'))}.")
add("res.trans.2", f"Discovery transductive performance was weaker for joint HD-CC-VAE ({f(val('discovery','transductive','joint','hd','bio_primary'))} versus {f(val('discovery','transductive','shared','scvi','bio_primary'))}), although logFC correlation was higher ({f(val('discovery','transductive','joint','hd','within_sample_logfc_pearson'))} versus {f(val('discovery','transductive','shared','scvi','within_sample_logfc_pearson'))}). Eight additional baselines provide context but do not change this negative dataset-specific result (Table S6 and Table S7).")
add("res.abl.h", "H2 Real-data ablations and shuffled controls", "H2")
add("res.abl.1", "Real ablations were not uniformly beneficial for the biological score. Split-only and no-residual models could exceed the complete model on that metric, while full adversarial removal markedly reduced rare recall. Cross, cancer, structure, orthogonality, and hierarchy ablations showed heterogeneous effects across cohorts. Shuffled IDs changed mixing and branch-retention profiles, with heterogeneous effects across cohorts. These findings support the modular interpretation but do not justify claiming that every component improves every real-data endpoint (Figure 4 and Table S8).")
add("res.scal.h", "H2 Fixed-budget scalability", "H2")
add("res.scal.1", f"Both implementations completed all five size levels. At 200,000 cells, HD-CC-VAE required {scal('hd').seconds:.1f} s and tuned scVI {scal('scvi').seconds:.1f} s for five epochs; peak CPU memory was {scal('hd').peak_cpu_gb:.2f} and {scal('scvi').peak_cpu_gb:.2f} GB, and peak GPU memory was {scal('hd').peak_gpu_gb:.2f} and {scal('scvi').peak_gpu_gb:.2f} GB. These are fixed-budget throughput measurements, not quality rankings (Table S9).")
def spatial_best(metric):
    values = SPATIAL_ALL[metric].dropna()
    method = values.idxmax()
    return SPATIAL_ALL.loc[method, "method_label"], values.max()


best_spatial_ba, best_spatial_ba_value = spatial_best("cross_slide_balanced_accuracy")
best_spatial_coherence, best_spatial_coherence_value = spatial_best("spatial_coherence")
add("res.spatial.h", "H2 Spatial leave-one-slide-out validation", "H2")
add("res.spatial.1", f"HD-CC-VAE and scVI achieved mean cross-slide balanced accuracies {f(R['spatial']['hd']['cross_slide_balanced_accuracy'])} and {f(R['spatial']['scvi']['cross_slide_balanced_accuracy'])}; spatial coherence was {f(R['spatial']['hd']['spatial_coherence'])} and {f(R['spatial']['scvi']['spatial_coherence'])}. Thus HD-CC-VAE did not outperform scVI on the spatial endpoints (Figure 5). Only CAF_Remodeling retained enough HVG markers for corrected-expression Moran analysis. Its eight slide-specific tests were BH-significant, but this is spatial-consistency evidence, not proof of four-programme biological validity (Table S9).")
add("res.spatial.2", f"In the separate 18-model transductive-expression track, mean balanced accuracy was {f(SPATIAL_ALL.loc['full','cross_slide_balanced_accuracy'])} for the HD shared embedding, {f(SPATIAL_ALL.loc['original_ccvae','cross_slide_balanced_accuracy'])} for original CC-VAE, {f(SPATIAL_ALL.loc['scvi_default','cross_slide_balanced_accuracy'])} for default scVI, {f(SPATIAL_ALL.loc['scvi_matched','cross_slide_balanced_accuracy'])} for matched scVI, and {f(SPATIAL_ALL.loc['scvi_tuned','cross_slide_balanced_accuracy'])} for tuned scVI; the highest value was {f(best_spatial_ba_value)} for {best_spatial_ba}. Mean spatial coherence for HD was {f(SPATIAL_ALL.loc['full','spatial_coherence'])}, while the highest was {f(best_spatial_coherence_value)} for {best_spatial_coherence}. These transductive estimates do not replace the target-held-out findings. Corrected CAF-remodelling Moran's I was computed for ten models with compatible corrected-expression outputs and marked not applicable for the other eight. All 144 model-target results, class recalls, target-only outcomes, and Moran tests are reported in Figure S9 and Table S9.")

add("res.cluster.h", "H2 Cluster nomenclature and resolution stability", "H2")
add("res.cluster.1", f"Across the four representative conditions, median ARI between adjacent resolutions was {f(RESOLUTION_METHOD.loc['HD-CC-VAE','adjacent_ARI_median'])} for HD-CC-VAE, {f(RESOLUTION_METHOD.loc['Original CC-VAE','adjacent_ARI_median'])} for original CC-VAE, {f(RESOLUTION_METHOD.loc['Default scVI','adjacent_ARI_median'])} for default scVI, and {f(RESOLUTION_METHOD.loc['Harmony','adjacent_ARI_median'])} for Harmony. Nevertheless, cluster counts ranged from {RESOLUTION_METHOD.loc['HD-CC-VAE','n_clusters_min']:.0f} to {RESOLUTION_METHOD.loc['HD-CC-VAE','n_clusters_max']:.0f} for HD-CC-VAE, {RESOLUTION_METHOD.loc['Original CC-VAE','n_clusters_min']:.0f} to {RESOLUTION_METHOD.loc['Original CC-VAE','n_clusters_max']:.0f} for original CC-VAE, {RESOLUTION_METHOD.loc['Default scVI','n_clusters_min']:.0f} to {RESOLUTION_METHOD.loc['Default scVI','n_clusters_max']:.0f} for default scVI, and {RESOLUTION_METHOD.loc['Harmony','n_clusters_min']:.0f} to {RESOLUTION_METHOD.loc['Harmony','n_clusters_max']:.0f} for Harmony. Thus, adjacent-partition similarity does not justify treating cluster IDs as stable biological subtypes. All 128 resolution evaluations are reported in Figure S10 and Table S3, and the previous Cc_C/Har_C subtype narrative has been removed.")
add("res.spatial.3", "Target-specific spatial-domain maps for all 18 models and all eight slides are provided in Figure S11, with reference marker compartments and the number of Leiden domains displayed for each method. These maps visualize the same partitions used for spatial-coherence calculations and are not independent evidence of integration quality. Spot-level labels, cluster counts, complete cluster-ID/RGB colour keys, embedding hashes, and exact reproduction of the coherence values are supplied in Figure S11, Table S9 and the reproducibility archive.")

add("disc.h", "Discussion", "H1", False)
add("disc.1", "HD-CC-VAE is a genuine architectural departure from conditional scVI: it introduces separate branch encoders, a hierarchical sample prior, bottlenecked residual decoding, and independently ablatable information-allocation objectives. The joint biological embedding can approach tuned scVI while exposing shared, cancer, and sample states for inspection. This interpretability, rather than universal metric dominance, is the principal supported contribution.")
add("disc.2", "The negative findings are equally important. Shared-only real development did not outperform scVI; donor transfer remained lower across locked validation seeds; discovery transductive integration and average spatial endpoints were weaker; rare isolated F1/AP and mixing often showed trade-offs. Sample-to-cancer leakage persisted, and structure and orthogonality terms lacked stable independent contributions. The method should therefore not be described as comprehensively superior.")
add("disc.3", "The study also has design limitations. CRC was excluded because valid integer counts were unavailable. Feature selection was fixed transductively, and grouped analyses evaluate model transfer within that feature space. Rare-state simulation is not a substitute for experimentally validated rare populations. Complete batch–biology confounding remains non-identifiable, and only one spatial programme had sufficient markers for corrected Moran analysis.")
add("disc.4", "The foundation-model comparison also has a specific limitation: because the original simulator uses arbitrary Gene_i identifiers, a consistent Ensembl mapping was required for scGPT and Geneformer. Their scores therefore test whether the pretrained representations preserve simulated integration structure, not biological marker validity or disease-specific transfer. No claim is made that these artificial genes recapitulate real regulatory programs.")
add("disc.5", "Future work should test branch-specific capacity on additional raw-count atlases, develop target-only spatial evaluation with complete gene panels, and use biologically independent rare-state references. Extensions must preserve the present negative controls and matched tuning protocol rather than selecting only favourable datasets or seeds.")
add("concl.h", "Conclusions", "H1", False)
add("concl", "HD-CC-VAE provides an interpretable hierarchical factorization with residual ZINB decoding and explicit invariance/retention controls. It achieves near-comparable integration in several validation settings and favourable corrected-expression or rare-recall outcomes in selected analyses, but does not uniformly improve biological clustering, donor transfer, mixing, or spatial transfer. The complete negative and ablation evidence defines the conditions under which the architecture may be useful.")

for key, title in [("ethics.h", "Ethical statement"), ("data.h", "Data availability"), ("code.h", "Code availability"),
                   ("credit.h", "CRediT author statement"), ("coi.h", "Competing interests"),
                   ("ack.h", "Acknowledgments"), ("ai.h", "Declaration of AI and AI-assisted technologies in the writing process"),
                   ("orcid.h", "ORCID")]:
    add(key, title, "H1", False)
add("ethics", oldpara("ethics"), changed=False)
add("data", "No new raw sequencing data were generated. All source datasets and count-integrity decisions are listed in Table S1. Revision outputs, donor assignments, result tables, and run manifests are included in the supplementary reproducibility archive. No GSA, GWH, BioCode, or other accession is claimed for third-party raw data.")
add("code", "The original project repository is https://github.com/minibelfast/Cross-Cancer-Variational-Autoencoder. The new HD-CC-VAE implementation and all revision-2 analysis scripts are supplied in the reproducibility archive; no claim is made that the public repository has already been updated. The archive includes configurations, environment exports, test reports, and SHA-256 manifests.")
for key in ["credit", "coi", "ack", "ai", "orcid"]:
    add(key, oldpara(key), changed=False)

used_refs = set()
for p in P:
    for token in re.findall(r"\{\{([^}]+)\}\}", p["text"]):
        used_refs.update(token.split(","))
new_refs = {
    "higgins": "Higgins I, Matthey L, Pal A, et al. beta-VAE: Learning basic visual concepts with a constrained variational framework. International Conference on Learning Representations. 2017.",
    "ganin": "Ganin Y, Lempitsky V. Unsupervised domain adaptation by backpropagation. Proceedings of the 32nd International Conference on Machine Learning. 2015;37:1180–1189.",
}
references = {k: new_refs.get(k, OLD_C["references"].get(k)) for k in sorted(used_refs)}
if any(v is None for v in references.values()):
    raise ValueError("Missing reference")

word_count = sum(len(re.sub(r"\{\{|\}\}", "", p["text"]).split()) for p in P if p["style"] == "Body")
abstract_words = len(abstract.split())
for p in P:
    if p["id"] == "stats":
        p["text"] = (p["text"].replace("WORD_COUNT", str(word_count))
                     .replace("ABSTRACT_WORDS", str(abstract_words))
                     .replace("TITLE_CHARS", str(len(TITLE)))
                     .replace("RUNNING_CHARS", str(len(RUNNING))))

C = {
    "title": TITLE, "running_title": RUNNING, "paragraphs": P, "references": references,
    "statistics": {"abstract_words": abstract_words, "word_count": word_count},
    "figure_legends": [
        ["Figure 1. HD-CC-VAE architecture and falsification design.", "Separate shared, cancer, and sample encoders feed a hierarchical residual ZINB decoder. Modular invariance, retention, neighbour, and orthogonality objectives are independently ablatable. Marker labels are used only for evaluation; complete confounding is treated as non-identifiable."],
        ["Figure 2. Median original-style FC-grid benchmarking and four ablations.", "Panels a–c show median ARI, ASW, and DEG-identification F1 (Recall@50) across FC 1.2–2.0 for two, three, and four organs, using three replicates per condition and no error intervals. The complete model, four ablations, default scVI, scGPT, Geneformer, Seurat v5, scANVI, and scPoli are included. Panel d reproduces the original rank-based Overall: median ARI/ASW/F1 are ranked, and their mean rank is ranked again; this is distinct from the scIB Overall score."],
        ["Figure 3. Locked real-data validation.", "Five-seed grouped and transductive results compare shared-only and shared+cancer HD embeddings with equally tuned scVI. Donor transfer and negative outcomes are displayed alongside biological and mixing metrics."],
        ["Figure 4. Real-data component sensitivity and negative controls.", "One-seed validation and discovery ablations show heterogeneous effects of each model component and shuffled sample IDs. No panel is interpreted as proof that all components improve all endpoints."],
        ["Figure 5. Leave-one-slide-out spatial evaluation.", "Target-specific cross-slide transfer, domain coherence, and corrected CAF-remodelling autocorrelation are reported for eight HEST slides. Raw Moran's I is shown only as a spatial reference, not as direct model-validity evidence."],
    ],
    "table_legends": [
        ["Table 1. Architecture, likelihood/objective, optimization, training budget, and random seeds for the 14 non-ablation models in the unified spatial benchmark."],
        ["Table 2. Five-seed real-data comparison of HD-CC-VAE and tuned scVI."],
    ],
    "supplements": [
        "Figure S1. Donor assignments, development/locked folds, known replicate merging, and evaluation-cell counts for both real cohorts.",
        "Figure S2. Per-target spatial transfer and coherence results for all eight leave-one-slide-out partitions, including heterogeneous target-specific outcomes.",
        "Figure S3. Training diagnostics and component-wise true-rare simulation outcomes, including cases where structure or orthogonality removal does not reduce performance.",
        "Figure S4. Confounding sensitivity from 0% to 100%, with undefined within-cancer mixing explicitly marked under complete confounding rather than imputed.",
        "Figure S5. Linear, biological-dominant, and technical-dominant sensitivity analyses showing dataset-regime-dependent biological and mixing trade-offs.",
        "Figure S6. Independent empirical negative-binomial simulations comparing complete, split-only, shuffled-ID, and matched-scVI models across three seeds.",
        "Figure S7. Complete scIB comparison for original baselines, the complete model and four ablations, scGPT, Geneformer, Seurat v5, scANVI, and scPoli. Median kBET, iLISI/cLISI, graph connectivity, ASW-batch, ASW-label, and biological/batch trade-off scores are shown without error intervals.",
        "Figure S8. Saved-embedding UMAPs for four prespecified original-grid conditions. (a) Four organs, FC 2.0; (b) three organs, FC 2.0; (c) three organs, FC 1.5; (d) four organs, FC 1.5. Replicate 0 is shown for the original CC-VAE, default scVI, uncorrected PCA, Harmony, BBKNN, complete HD-CC-VAE, four ablations, Seurat v5, scANVI, scPoli, scGPT, and Geneformer. Summary panels are coloured by broad cell type and patient batch; per-method files additionally show Leiden clusters, detailed subtype, state, and organ. BBKNN uses its native-graph UMAP; all other UMAPs use 15 neighbours and seed 0.",
        "Figure S9. Unified 18-model transductive-expression spatial comparison. Panel A summarizes cross-slide balanced accuracy, target-label ASW, spatial coherence, macro and target-only recall, and corrected CAF-remodelling Moran's I. Panels B and C show all target-specific balanced accuracies and corrected Moran values. scANVI target labels are hidden separately for each target. Methods without compatible corrected-expression outputs have missing, rather than zero, corrected-Moran entries. This track is distinct from the strict target-held-out analysis in Figure 5.",
        "Figure S10. Leiden-resolution stability of saved embeddings. Original CC-VAE, default scVI, Harmony, and HD-CC-VAE were evaluated at resolutions 0.2–2.0 for four representative conditions using k = 15 and seed 0. Cluster count, reference-subtype ARI/NMI, adjacent-resolution ARI, and agreement with resolution 1.0 are reported for 128 clustering evaluations without retraining. Cluster IDs are not assigned biological names.",
        "Figure S11. Target-specific spatial-domain maps for all 18 models and eight HEST Visium slides. Panels a–h show INT21, INT23, NCBI600, NCBI601, NCBI642, NCBI643, TENX39, and TENX53, respectively. Each slide includes reference marker compartments and all model-specific Leiden domains with cluster counts. Each slide PDF contains a second page listing every cluster ID and its corresponding colour for all methods; separate colour-key PNG files are also provided. Leiden uses k = 15, resolution 1.0, and seed 0. Cluster IDs are arbitrary within each method and target and are not matched across methods. Maps visualize the partitions underlying the coherence metrics and are not independent performance evidence.",
        "Table S1. Dataset provenance, integer-count checks, CRC exclusion rationale, HVG overlap, and spatial source/license metadata.",
        "Table S2. Unit, numerical, batch-independence, train-only-neighbour, KL-schedule, and small-set-overfitting test reports.",
        "Table S3. Complete three-seed true-rare metrics, component deltas, original-style FC/organ grid results, ARI/ASW/F1 rankings, and 128 Leiden-resolution stability evaluations.",
        "Table S4. Complete confounding, regime, and empirical negative-binomial simulation matrix with rare prevalence and valid-stratum counts.",
        "Table S5. Complete method hyperparameters, equal-budget HD-CC-VAE and scVI development trials, feasibility constraints, selected configurations, and shared+cancer secondary analysis.",
        "Table S6. Five-seed shared-only and shared+cancer grouped/transductive results for validation and discovery, with mean and SD values.",
        "Table S7. Eight-method transductive baseline results and class-recall tables for the ZINB-valid validation and discovery cohorts.",
        "Table S8. Validation and discovery real-data component ablations, split-only models, and shuffled-sample-ID negative controls.",
        "Table S9. Fixed-budget scalability, per-slide spatial transfer, domain coherence, class recall, corrected Moran statistics, runtime, and environment metadata.",
    ],
}
(HERE / "manuscript_content.json").write_text(json.dumps(C, indent=2, ensure_ascii=False))
print(f"WROTE manuscript content: {word_count} body words, {abstract_words} abstract words, {len(references)} references")
