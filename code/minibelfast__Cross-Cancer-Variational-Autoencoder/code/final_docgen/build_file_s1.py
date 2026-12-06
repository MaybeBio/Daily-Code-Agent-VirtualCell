"""Create supplementary methods content for File S1."""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
R = json.loads((HERE.parent / "results" / "results_summary.json").read_text())

paragraphs = []


def add(text, style="Body"):
    paragraphs.append({"text": text, "style": style})


add("S1.1 | Model implementation", "H1")
add("HD-CC-VAE is implemented directly in PyTorch. The 20-dimensional latent representation comprises 14 shared, 3 cancer, and 3 sample dimensions. Each branch has an independent two-layer encoder with 128 hidden units, batch normalization, ReLU, and dropout 0.1. The posterior over each branch is diagonal Gaussian and uses reparameterized sampling.")
add("EQ1", "Equation")
add("z_shared and z_cancer have standard normal priors. The sample prior is conditioned on sample b and cancer c through embedding products and a learned projection; its variance is sample-specific.")
add("EQ2", "Equation")
add("The shared biological decoder receives z_shared and z_cancer. The residual decoder receives only z_sample and has no output bias. The ZINB mean uses observed library size, a log-softmax biological rate, and a bounded residual. Zero-inflation logits use all branches and sample ID. Corrected expression removes the residual term.")
add("EQ3", "Equation")
add("The KL weight is min[1,(epoch−1)/400]. The residual, adversarial/retention, and structure schedules begin after 20, 5, and 10 epochs. Checkpoint eligibility begins after all active schedules; model selection uses validation ELBO for both HD-CC-VAE and scVI.")
add("EQ4", "Equation")
add("S1.2 | Auxiliary objectives", "H1")
add("Shared sample invariance uses gradient reversal within cancer. Shared cancer invariance uses a separate gradient-reversed classifier. Cross-branch de-leakage applies sample invariance to z_cancer after subtracting its within-cancer minibatch mean and cancer invariance to z_sample. Retention predicts sample from z_sample and its prior mean, and cancer from z_cancer. No marker/cell-type supervision is used.")
add("Raw-expression neighbours are computed within sample from log-normalized PCA space. In grouped analyses, edges touching validation/test cells are removed. The structure-only optimization step has zero ELBO, adversarial, orthogonality, and residual-L2 weights. Cross-covariance losses are calculated between each pair of posterior means.")
add("EQ5", "Equation")
add("S1.3 | Development and locked configurations", "H1")
add("Simulation defaults are shared/cross/cancer/retention weights 5/5/5/20. Real development evaluates eight HD and eight scVI trials on validation donor split 0. Feasibility requires iLISI no more than 0.02 below default matched scVI and rare recall no more than 0.05 below it, when defined. The primary criterion is mean ARI/NMI. The selected real weights are 1/1/1/5 and tuned scVI learning rate is 0.002. Locked validation uses split 1; discovery is not used for tuning. Final real analyses use five seeds.")
add("S1.4 | Count integrity and donor partitions", "H1")
add("The six CRC samples in the former validation cohort contain continuous after_QC values. The GEO RAW manifest provides the same continuous matrices, not integer UMI counts. These samples are excluded without rounding. Validation therefore contains 43,716 cells, 21 samples, and three cancers; discovery contains 50,000 integer-count cells and four cancers. HVGs are reselected after CRC exclusion.")
add("Known technical replicates are merged into donor groups. Donor train/validation/test assignments are stratified within cancer. Grouped test cells do not enter fitting, early stopping, or structure loss. The fixed HVG space makes this a donor-held-out model evaluation in a transductive feature space.")
add("S1.5 | Simulators and evaluation", "H1")
add("The latent simulator uses known shared/cancer/sample effects and linear or nonlinear technical effects. A separate 100-gene programme defines a rare state in 20% of sample-2 T-cell cells, yielding approximately 2% prevalence. Confounding levels are 0%, 50%, 70%, 90%, and 100%. Sensitivity regimes include linear, technical-dominant, and biological-dominant generation.")
add("The independent simulator uses empirical expression margins from discovery, random gene-set programmes, empirical library sizes, and gene-wise negative-binomial sampling. It does not use the latent-linear generative matrix. Clean and observed counts are generated separately and stored for evaluation.")
add("Biological evaluation uses ARI/NMI, silhouette, class recall, rare recall, isolated-label F1, AUROC, and average precision. Sample/cancer probes use held-out logistic-regression cells within cancer where appropriate. Corrected logFC uses clean simulated counts or within-sample real comparisons. scVI normalized expression is decoded to a common training reference batch.")
add("S1.6 | Real and spatial comparisons", "H1")
add("Default scVI, matched scVI, tuned scVI, scANVI, scPoli, Harmony, BBKNN, Scanorama, Seurat RPCA, and uncorrected PCA use identical cells and genes. Grouped primary comparisons use external donor indices for both HD and scVI. Shared-only results are retained as sensitivity analyses; shared+cancer is evaluated because it is the biological input to the decoder.")
add("For each spatial target, the target slide is excluded, the paired same-cancer slide remains in training, and a slide from another cancer is used for early stopping. Target-only classes are retained. Cross-slide KNN uses balanced accuracy. Domain coherence uses six spatial nearest neighbours. Corrected Moran's I uses 199 permutations and BH correction; only programmes with at least two HVG markers are evaluable.")
add("A separate 18-model transductive-expression spatial track uses all spots with identical random train/validation indices. It includes original CC-VAE, default/matched/tuned scVI, HD-CC-VAE and four ablations, Uncorrected, Harmony, BBKNN, Scanorama, Seurat v5, scANVI, scPoli, scGPT, and Geneformer. scANVI is refit for every target with target labels set to Unknown. The same transfer, ASW, coherence, class/target-only recall, and Moran protocols are used. Ten models with compatible corrected-expression outputs have Moran tests; the other eight are explicitly not applicable. Strict target-held-out and transductive results are reported separately. Target-specific Leiden partitions are also plotted in tissue coordinates for all models and slides using k = 15, resolution 1.0, and seed 0 (Figure S11). Cluster IDs are arbitrary within each method and target; spot-level labels, cluster counts, complete cluster-ID/RGB colour keys, and input/embedding hashes are saved.")
add("S1.7 | Foundation models, original-style grid, scIB, and UMAP evaluation", "H1")
add("The original CC-VAE wrapper and default scVI were first evaluated with their original configurations. Only four ablations were subsequently used: no adversarial, no hierarchical prior, no residual decoder, and no expression-neighbour structure loss. The grid comprised two, three, and four organs, FC 1.2/1.3/1.4/1.5/2.0, and three replicates per condition. Original ARI, ASW, and DEG-F1 were summarized by medians without error intervals. Overall was computed exactly as the original rank of mean rank and is distinct from the scIB Overall score.")
add("scGPT used the continual-pretrained official checkpoint with the official embed_data implementation. Geneformer V2-104M used the official TranscriptomeTokenizer and second-last-layer EmbExtractor. Simulated Gene_i labels were consistently mapped to shared Ensembl identifiers required by the model vocabularies; this does not establish biological marker validity. Seurat v5 RPCA, scANVI, and scPoli used the same input cells and original labels. For real spatial data, exact gene symbols were mapped independently to shared official tokens, retaining 1,931/2,000 genes; 69 unmatched genes were excluded and the simulation mapping was not reused.")
add("For all models, the same scIB implementation computed kBET, iLISI/cLISI, graph connectivity, ASW-batch, ASW-label, and a 0.6 biological-conservation/0.4 batch-removal score. Median values and the original rank-based Overall are provided separately. Complete scIB results are in Figure S7 and Table S3.")
add("Figure S8a–d shows UMAPs for 4-organs/FC2.0, 3-organs/FC2.0, 3-organs/FC1.5, and 4-organs/FC1.5 using replicate 0 and the saved biological embeddings. Except for BBKNN, whose saved native-graph UMAP is retained, UMAP uses 15 nearest neighbours and random seed 0. Summary plots show broad cell type and patient batch; individual method plots additionally show Leiden clusters, detailed subtype, state, and organ. UMAP coordinates, input/embedding hashes, and plotting code are supplied for reproduction.")
add("S1.8 | Scalability and reproducibility", "H1")
add("Scalability uses identical 10,000, 25,000, 50,000, 100,000, and 200,000-cell subsets with five training epochs. Wall time and peak CPU/GPU memory are measured in isolated processes. These data quantify computational throughput, not integration quality.")
add("Original Figure 2 clustering uses k = 15, Leiden resolution 1.0, and random_state 0 under Scanpy defaults; scIB and spatial evaluations explicitly use igraph, two iterations, directed = False, k = 15, and seed 0. Model seeds are distinguished from clustering seeds. The original simulation retains all 2,000 genes without method-specific HVG optimization; real and spatial analyses use 2,000 HVGs. Earlier Cc_C/Har_C labels are removed as biological nomenclature. Resolution stability uses saved embeddings, four representative conditions, four methods, resolutions 0.2/0.4/0.6/0.8/1.0/1.2/1.5/2.0, and records 128 results including cluster counts, ARI/NMI, adjacent-resolution ARI, and agreement with resolution 1.0 (Figure S10 and Table S3).")
add("The reproducibility archive includes source scripts, configurations, unit/regression tests, environment exports, run metadata, donor assignments, all final tables, and SHA-256 checksums. No external manuscript submission, preprint posting, raw-data upload, or database accession is claimed.")

C = {
    "paragraphs": paragraphs,
    "tables": [
        {"title": "Table S1-A | Core configuration", "headers": ["Component", "Value"],
         "rows": [["Latent dimensions", "14 shared + 3 cancer + 3 sample"], ["Encoder", "Three branches; two layers; 128 hidden; batch normalization"], ["Likelihood", "ZINB; observed library size; gene-wise dispersion"], ["Optimizer", "Adam; batch size 128; early-stopping patience 20"], ["KL schedule", "min[1,(epoch−1)/400]"], ["Real selected weights", "shared 1; cross 1; cancer 1; retention 5"], ["Simulation weights", "shared 5; cross 5; cancer 5; retention 20"]]},
        {"title": "Table S1-B | Required controls", "headers": ["Control", "Purpose"],
         "rows": [["Matched/tuned scVI", "Equal capacity/budget comparison"], ["Split-only", "Separate architectural splitting from auxiliary objectives"], ["No residual", "Test residual mean decoding"], ["Shuffled sample IDs", "Negative control for label-conditioned objectives"], ["100% confounding", "Non-identifiability control"], ["Donor/slide holdout", "Model transfer without random-cell splitting"]]},
    ],
}
(HERE / "file_s1_content.json").write_text(json.dumps(C, indent=2, ensure_ascii=False))
print("WROTE File S1 content")
