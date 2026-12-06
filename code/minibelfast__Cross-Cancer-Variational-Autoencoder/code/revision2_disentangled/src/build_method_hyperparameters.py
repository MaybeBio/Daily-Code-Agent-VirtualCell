"""Build the verified non-ablation method hyperparameter table for the spatial benchmark."""
import json
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
RUNS = pd.read_csv(ROOT / "results" / "spatial" / "all_models_run_metadata.csv")
NON_ABLATION = ["Uncorrected", "Harmony", "BBKNN", "Scanorama", "Seurat_v5",
                "original_ccvae", "scvi_default", "scvi_matched", "scvi_tuned",
                "full", "scANVI", "scPoli", "scgpt", "geneformer"]
assert set(RUNS["method"]) == set(NON_ABLATION) | {"no_adv", "no_hierarchy", "no_residual", "no_struct"}
assert len(NON_ABLATION) == 14

columns = ["Method", "Architecture / representation", "Likelihood / objective",
           "Optimization / integration settings", "Epoch budget", "Seed"]
rows = [
    ["HD-CC-VAE (full)",
     "Custom three-branch VAE; 14 shared + 3 cancer + 3 sample = 20 latent; two 128-unit layers per branch; batch normalization; dropout 0.1; hierarchical sample–cancer prior; residual decoder",
     "ZINB; observed library size; gene-wise dispersion; ELBO plus invariance, retention, structure, orthogonality, and residual regularization",
     "Adam; lr 10−3; weight decay 10−5; batch 128; KL warm-up 400; validation-ELBO checkpoint; patience 20; spatial weights 1/1/1/5, structure 0.1, orthogonality 0.01",
     "Maximum 100 epochs", "0"],
    ["Original CC-VAE",
     "Conditional scVI wrapper; 20 latent; two layers; 128 hidden units; dropout 0.1; sample-conditioned decoder",
     "ZINB; observed library size; gene-wise dispersion",
     "Adam; lr 10−3; weight decay 10−5; batch 128; KL warm-up 400; early-stopping patience 20",
     "Maximum 150 epochs", "0"],
    ["Default scVI",
     "scVI defaults; 10 latent; one layer; 128 hidden units; dropout 0.1; batch-conditioned decoder",
     "ZINB; observed library size; gene-wise dispersion",
     "Adam; lr 10−3; weight decay 10−6; batch 128; KL warm-up 400; default early-stopping patience 45",
     "Maximum 200 epochs", "0"],
    ["Matched scVI",
     "20 latent; two layers; 128 hidden units; dropout 0.1; matched backbone and observed library size",
     "ZINB; gene-wise dispersion; ELBO with KL warm-up 400",
     "Adam; lr 10−3; weight decay 10−5; batch 128; validation-ELBO selection; patience 20",
     "Maximum 100 epochs", "0"],
    ["Tuned scVI",
     "Matched-scVI backbone; 20 latent; two layers; 128 hidden units; dropout 0.1",
     "ZINB; gene-wise dispersion; ELBO with KL warm-up 400",
     "Adam; selected lr 2×10−3; weight decay 10−5; batch 128; validation-ELBO selection; patience 20",
     "Maximum 100 epochs", "0"],
    ["scANVI",
     "Semi-supervised scANVI defaults; 10 latent; one layer; 128 hidden units; dropout 0.1; target labels set to Unknown",
     "ZINB ELBO plus label-classification objective; observed library size; gene-wise dispersion",
     "Adam; lr 10−3; weight decay 10−6; batch 128; patience 20; eight target-specific fits; labels only from other slides",
     "Maximum 100 epochs per target", "0 for all eight fits"],
    ["scPoli",
     "Conditional scPoli; 10 latent; one 45-unit hidden layer (ceil √2,000); condition embedding 10; layer normalization",
     "NB reconstruction; no cell-type prototypes; use_mmd = False",
     "Adam; lr 10−3; eps 0.01; weight decay 0.04; batch 128; patience 20; LR-reduction patience 13 and factor 0.1",
     "Maximum 100 epochs", "0"],
    ["Seurat v5 RPCA",
     "PCA 50; reciprocal-PCA anchor integration; 30 integration dimensions",
     "No probabilistic likelihood; LogNormalize and anchor-based integration",
     "2,000 variable features; ScaleData; PCA 50; RPCA dimensions 1–30; k.anchor 20; k.weight 100; sequential future execution",
     "No iterative model training", "0"],
    ["Harmony",
     "50 PCA components followed by Harmony batch-corrected principal components",
     "No probabilistic likelihood; iterative clustering and linear batch correction",
     "PCA and Harmony random state 0; Harmony maximum 20 iterations",
     "Maximum 20 Harmony iterations", "0"],
    ["BBKNN",
     "50 PCA components; batch-balanced neighbourhood graph; 50-dimensional UMAP representation",
     "No probabilistic likelihood; neighbourhood-graph construction",
     "15 neighbours within each batch; Scanpy UMAP defaults; graph-based integration",
     "No neural training; default UMAP schedule", "0"],
    ["Scanorama",
     "50-dimensional Scanorama integrated representation",
     "No probabilistic likelihood; nearest-neighbour matching and SVD-based integration",
     "Per-slide integration; dimred = 50; Scanorama seed 0",
     "No iterative model training", "0"],
    ["Uncorrected",
     "50 PCA components of log-normalized expression; no batch correction",
     "None",
     "PCA with random state 0; no integration optimization",
     "No iterative model training", "0"],
    ["scGPT",
     "Official continual-pretrained Transformer; 12 layers; 8 heads; hidden/embedding 512; 51 expression bins; maximum sequence 1,200; 512-dimensional CLS embedding",
     "Pretrained masked/generative objectives are not refit; no benchmark-specific likelihood",
     "Zero-shot official embed_data; no fine-tuning; inference batch 64; exact real-gene mapping retained 1,931/2,000 spatial genes",
     "0 training epochs", "0"],
    ["Geneformer V2-104M",
     "Official BERT model; 12 layers; 12 heads; hidden 768; intermediate 3,072; maximum positions 4,096; second-last-layer CLS embedding",
     "Masked-language pretraining is not refit; no benchmark-specific likelihood",
     "Zero-shot official TranscriptomeTokenizer and EmbExtractor; forward batch 8; exact real-gene mapping retained 1,931/2,000 spatial genes",
     "0 training epochs", "0"],
]
frame = pd.DataFrame(rows, columns=columns)
assert len(frame) == 14 and frame["Method"].is_unique
assert not frame["Method"].str.contains("No adversarial|No hierarchy|No residual|No structure").any()
frame.to_csv(ROOT / "tables" / "Table1_method_hyperparameters.csv", index=False)
with pd.ExcelWriter(ROOT / "tables" / "Table1_method_hyperparameters.xlsx", engine="openpyxl") as writer:
    frame.to_excel(writer, sheet_name="Non_ablation_methods", index=False)
    pd.DataFrame({"Setting": ["Spatial train/validation split", "Spatial-coordinate input", "Ablations", "Foundation models"],
                  "Value": ["21,321 train + 2,368 validation spots; identical indices",
                            "Coordinates are used for evaluation, not model inputs",
                            "Excluded; complete HD-CC-VAE retained",
                            "Zero-shot; 0 training epochs"]}).to_excel(writer, sheet_name="Protocol_notes", index=False)
(ROOT / "results" / "method_hyperparameters.json").write_text(json.dumps({"columns": columns, "rows": rows}, indent=2, ensure_ascii=False))
print("WROTE 14-method non-ablation hyperparameter table")
