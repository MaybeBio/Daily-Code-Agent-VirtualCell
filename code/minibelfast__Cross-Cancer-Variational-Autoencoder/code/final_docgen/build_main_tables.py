"""Build main-table content from final result CSVs."""
import json
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent


def ms(row, metric, digits=3):
    mean, sd = row[f"{metric}_mean"], row[f"{metric}_SD"]
    if pd.isna(mean):
        return "Not evaluable"
    return f"{mean:.{digits}f} ± {sd:.{digits}f}" if pd.notna(sd) else f"{mean:.{digits}f}"


method_table = json.loads((ROOT / "results" / "method_hyperparameters.json").read_text())
rows1 = method_table["rows"]

real = pd.read_csv(ROOT / "tables" / "real_five_seed_summary.csv")
rows2 = []
for _, r in real.iterrows():
    embedding = "shared+cancer" if r.embedding == "shared_plus_cancer" else "shared only" if r.embedding == "shared_only" else "single latent"
    rows2.append([r.cohort, r["mode"], "HD-CC-VAE" if r.method == "hd" else "tuned scVI", embedding,
                  ms(r, "bio_primary"), ms(r, "donor_transfer_balanced_accuracy"),
                  ms(r, "rare_recall"), ms(r, "iLISI"), ms(r, "within_sample_logfc_pearson")])

C = {
    "table1": {
        "title": "Table 1 | Architecture, likelihood, optimization, training budget, and random seeds for 14 non-ablation models in the spatial benchmark.",
        "headers": method_table["columns"],
        "rows": rows1,
        "note": "Settings refer to the unified spatial benchmark. All neural models used seed 0 and the identical 21,321-training/2,368-validation spot indices. Zero-shot foundation models were not trained. Non-generative or non-iterative methods are explicitly marked rather than assigned a neural epoch budget. The four HD ablations are excluded; the complete model is retained. Spatial coordinates were used only for evaluation. The previous three-seed ablation table is retained in Table S3. Full run-specific metadata are provided in Table S9 and the reproducibility archive.",
    },
    "table2": {
        "title": "Table 2 | Five-seed real-data comparison of HD-CC-VAE and equally tuned scVI (mean ± SD).",
        "headers": ["Cohort", "Mode", "Model", "Embedding", "Biology (ARI+NMI)/2", "Donor transfer", "Rare recall", "iLISI", "Within-sample logFC r"],
        "rows": rows2,
        "note": "HD-CC-VAE, hierarchical disentangled cross-cancer variational autoencoder; ARI, adjusted Rand index; NMI, normalized mutual information; iLISI, scaled integration local inverse Simpson index. Donor transfer is balanced accuracy from training donors to held-out donors and is not evaluable in transductive mode. Discovery rare recall is not evaluable where no class met the prevalence criterion. Shared-only and shared+cancer results are both shown to avoid hiding the negative shared-only sensitivity analysis.",
    },
}
(HERE / "tables_content.json").write_text(json.dumps(C, indent=2, ensure_ascii=False))
print("WROTE main table content")
