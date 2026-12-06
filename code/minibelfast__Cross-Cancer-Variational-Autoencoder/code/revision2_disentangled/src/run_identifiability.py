"""Controlled identifiability benchmark for the hierarchical disentangled CC-VAE."""
import argparse
import json
import os
import subprocess
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score, confusion_matrix
from sklearn.model_selection import StratifiedShuffleSplit

BASE = Path("/mnt/data3/STrnaseq/script/SCbatch/revision2_disentangled")
SRC = BASE / "src"
COMMON = Path("/mnt/data3/STrnaseq/script/SCbatch/revision1_final/scripts")


def generate(confound=0.7, seed=0, cells_per_sample=200, n_genes=2000, regime="nonlinear"):
    rng = np.random.default_rng(seed)
    n_cancers, n_samples = 4, 3
    broad_types = ["T_cell", "Macrophage", "Fibroblast", "Endothelial"]
    latent_dim = 10
    Ws = rng.normal(0, 0.16, (latent_dim, n_genes))
    Wc = rng.normal(0, 0.16, (5, n_genes))
    Wb = rng.normal(0, 0.16, (5, n_genes))
    if regime == "technical_dominant":
        Ws *= 0.5
        Wb *= 2.0
    elif regime == "bio_dominant":
        Ws *= 2.0
        Wb *= 0.5
    rare_program = np.zeros(n_genes)
    rare_genes = rng.choice(n_genes, size=100, replace=False)
    rare_program[rare_genes] = rng.normal(1.5, 0.2, len(rare_genes))
    centers = rng.normal(0, 3.0, (len(broad_types), latent_dim))
    cancer_shifts = rng.normal(0, 1.2, (n_cancers, len(broad_types), 5))
    tech_shifts = rng.normal(0, 1.0, (n_cancers, n_samples, 5))
    records, clean_logmu, observed_logmu = [], [], []
    for cancer in range(n_cancers):
        for sample in range(n_samples):
            n = cells_per_sample
            broad = rng.choice(len(broad_types), n, p=[0.35, 0.35, 0.2, 0.1])
            zs = centers[broad] + rng.normal(0, 0.55, (n, latent_dim))
            zc = cancer_shifts[cancer, broad] + rng.normal(0, 0.45, (n, 5))
            # At confound=1 every cancer maps to one sample, a negative control.
            if rng.random() < confound:
                assigned = np.zeros(n, dtype=int)
            else:
                assigned = rng.integers(0, n_samples, n)
            tech = tech_shifts[cancer, assigned] + rng.normal(0, 0.2, (n, 5))
            clean = zs @ Ws + zc @ Wc
            rare_mask = (sample == 2) & (broad == 0) & (rng.random(n) < 0.20)
            clean[rare_mask] += rare_program
            sample_effect = tech @ Wb
            if regime == "nonlinear":
                sample_effect = sample_effect + 0.35 * np.sin(sample_effect)
            observed = clean + sample_effect
            clean_logmu.append(clean)
            observed_logmu.append(observed)
            for i in range(n):
                state = "Rare" if rare_mask[i] else "Common"
                records.append((cancer, sample, assigned[i], broad_types[broad[i]], state))
    clean_logmu = np.concatenate(clean_logmu)
    observed_logmu = np.concatenate(observed_logmu)
    library = rng.lognormal(8.5, 0.35, clean_logmu.shape[0])
    clean_counts = rng.poisson(np.exp(np.clip(clean_logmu, -10, 10)) * library[:, None])
    observed_counts = rng.poisson(np.exp(np.clip(observed_logmu, -10, 10)) * library[:, None])
    dropout = rng.uniform(0.1, 0.35, observed_counts.shape)
    observed_counts[rng.random(observed_counts.shape) < dropout] = 0
    obs = pd.DataFrame(records, columns=["Cancer", "Sample_Rep", "Assigned_Rep", "BroadType", "State"])
    obs["Cancer_Type"] = [f"Cancer_{x}" for x in obs["Cancer"]]
    obs["Batch"] = [f"Sample_{c}_{r}" for c, r in zip(obs["Cancer"], obs["Assigned_Rep"])]
    obs["BroadType"] = obs["BroadType"].astype(str)
    obs["State"] = obs["State"].astype(str)
    obs["Reference_CellType"] = obs["BroadType"]
    obs.index = [f"Cell_{i}" for i in range(len(obs))]
    var = pd.DataFrame(index=[f"Gene_{i}" for i in range(n_genes)])
    a = ad.AnnData(X=observed_counts.astype(np.float32), obs=obs, var=var)
    a.layers["counts"] = a.X.copy()
    a.layers["clean_counts"] = clean_counts.astype(np.float32)
    a.obs["confound"] = confound
    a.obs["regime"] = regime
    return a


def generate_empirical(confound=0.7, seed=0, cells_per_sample=200):
    """Real-data-driven NB benchmark with gene-set effects, not a latent-linear simulator."""
    rng = np.random.default_rng(seed)
    template_path = (BASE.parent / "revision1_final" / "real50k" / "discovery" /
                     "discovery_50k.h5ad")
    template = ad.read_h5ad(template_path, backed="r")
    counts = template.layers["counts"][:2000].toarray()
    library = np.asarray(counts.sum(1))
    base = np.asarray(counts.mean(0)) + 1e-3
    base /= base.sum()
    n_genes = len(base)
    n_cancers, n_samples = 4, 3
    broad_types = ["T_cell", "Macrophage", "Fibroblast", "Endothelial"]
    broad_programs = []
    for i in range(len(broad_types)):
        effect = np.zeros(n_genes)
        idx = rng.choice(n_genes, size=120, replace=False)
        effect[idx] = rng.normal(1.4 if i < 2 else 1.1, 0.25, len(idx))
        broad_programs.append(effect)
    broad_programs = np.asarray(broad_programs)
    cancer_programs = np.zeros((n_cancers, n_genes))
    tech_programs = np.zeros((n_cancers, n_samples, n_genes))
    for c in range(n_cancers):
        idx = rng.choice(n_genes, size=150, replace=False)
        cancer_programs[c, idx] = rng.normal(0, 0.8, len(idx))
        for s in range(n_samples):
            idx = rng.choice(n_genes, size=180, replace=False)
            tech_programs[c, s, idx] = rng.normal(0, 0.65, len(idx))
    theta = np.exp(rng.normal(np.log(8), 0.5, n_genes))
    rare_program = np.zeros(n_genes)
    rare_genes = rng.choice(n_genes, size=100, replace=False)
    rare_program[rare_genes] = rng.normal(1.6, 0.2, len(rare_genes))
    records, clean_counts, observed_counts = [], [], []
    for cancer in range(n_cancers):
        for sample in range(n_samples):
            n = cells_per_sample
            broad = rng.choice(len(broad_types), n, p=[0.35, 0.35, 0.2, 0.1])
            assigned = (np.zeros(n, dtype=int) if rng.random() < confound else
                        rng.integers(0, n_samples, n))
            lib = rng.choice(library, size=n, replace=True)
            clean_rate = base[None, :] * np.exp(broad_programs[broad] + cancer_programs[cancer])
            rare_mask = (sample == 2) & (broad == 0) & (rng.random(n) < 0.20)
            clean_rate[rare_mask] *= np.exp(rare_program)
            observed_rate = clean_rate * np.exp(tech_programs[cancer, assigned])
            clean_mu = clean_rate * lib[:, None]
            observed_mu = observed_rate * lib[:, None]
            clean = rng.negative_binomial(theta[None, :], theta[None, :] / (theta[None, :] + clean_mu))
            observed = rng.negative_binomial(theta[None, :], theta[None, :] / (theta[None, :] + observed_mu))
            observed[rng.random(observed.shape) < rng.uniform(0.05, 0.2, observed.shape)] = 0
            clean_counts.append(clean)
            observed_counts.append(observed)
            for i in range(n):
                state = "Rare" if rare_mask[i] else "Common"
                records.append((cancer, sample, assigned[i], broad_types[broad[i]], state))
    obs = pd.DataFrame(records, columns=["Cancer", "Sample_Rep", "Assigned_Rep", "BroadType", "State"])
    obs["Cancer_Type"] = [f"Cancer_{x}" for x in obs["Cancer"]]
    obs["Batch"] = [f"Sample_{c}_{r}" for c, r in zip(obs["Cancer"], obs["Assigned_Rep"])]
    obs["Reference_CellType"] = obs["BroadType"].astype(str)
    obs.index = [f"Cell_{i}" for i in range(len(obs))]
    var = pd.DataFrame(index=[f"Gene_{i}" for i in range(n_genes)])
    a = ad.AnnData(X=np.asarray(np.concatenate(observed_counts), dtype=np.float32), obs=obs, var=var)
    a.layers["counts"] = a.X.copy()
    a.layers["clean_counts"] = np.asarray(np.concatenate(clean_counts), dtype=np.float32)
    a.obs["confound"] = confound
    a.obs["regime"] = "empirical_gene_set_NB"
    return a


def probe(z, labels, cancers, within_cancer=True):
    values, baseline = [], []
    for c in np.unique(cancers) if within_cancer else [None]:
        mask = np.ones(len(labels), bool) if c is None else cancers == c
        if len(np.unique(labels[mask])) < 2:
            continue
        x, y = z[mask], labels[mask]
        counts = pd.Series(y).value_counts()
        baseline.append(counts.max() / counts.sum())
        split = StratifiedShuffleSplit(n_splits=1, test_size=0.35, random_state=0)
        train, test = next(split.split(x, y))
        clf = LogisticRegression(max_iter=500, class_weight="balanced")
        clf.fit(x[train], y[train])
        values.append(clf.score(x[test], y[test]))
    return float(np.mean(values)) if values else np.nan, float(np.mean(baseline)) if baseline else np.nan


def safe_evaluate_embedding(z, obs, cohort="simulation", method="HD", k=15):
    """scIB evaluation with explicit valid-stratum handling under strong confounding."""
    import scib_metrics.metrics as scib_module
    sys.path.insert(0, str(COMMON))
    from rigorous_common import evaluate_embedding
    original = scib_module.silhouette_batch
    batch = obs["Batch"].astype(str).values
    strata = pd.Series(obs["Cancer_Type"].astype(str)).str.cat(
        pd.Series(obs["Reference_CellType"].astype(str)), sep="|").values
    valid = np.asarray([len(np.unique(batch[strata == s])) >= 2 for s in np.unique(strata)])
    valid_names = np.unique(strata)[valid]

    def safe_silhouette(x, labels, batches):
        mask = np.isin(labels, valid_names)
        if not valid_names.size:
            return float("nan")
        return original(x[mask], labels[mask], batches[mask])

    scib_module.silhouette_batch = safe_silhouette
    try:
        metrics, per = evaluate_embedding(z, obs, cohort, method, k=k)
    finally:
        scib_module.silhouette_batch = original
    metrics["ASW_batch_valid_strata"] = len(valid_names)
    metrics["ASW_batch_total_strata"] = len(np.unique(strata))
    return metrics, per


def evaluate(a, z, corrected, clean, seed=0):
    from sklearn.cluster import KMeans
    from sklearn.metrics import silhouette_score
    from scipy.optimize import linear_sum_assignment
    from scipy.stats import pearsonr
    obs = a.obs.copy()
    obs["Batch"] = obs["Batch"].astype(str)
    obs["Cancer_Type"] = obs["Cancer_Type"].astype(str)
    obs["Reference_CellType"] = obs["BroadType"].astype(str)
    metrics, _ = safe_evaluate_embedding(z, obs, "simulation", "HD", k=15)
    labels = obs["BroadType"].astype(str).values
    clusters = KMeans(n_clusters=len(np.unique(labels)), random_state=seed, n_init=10).fit_predict(z)
    metrics["ARI_broad"] = adjusted_rand_score(labels, clusters)
    metrics["NMI_broad"] = normalized_mutual_info_score(labels, clusters)
    metrics["ASW_broad"] = silhouette_score(z, labels)
    rare = (obs["State"].values == "Rare").astype(int)
    if rare.sum() > 0:
        rare_clusters = KMeans(n_clusters=max(8, 2 * len(np.unique(labels))),
                               random_state=seed, n_init=10).fit_predict(z)
        cm = confusion_matrix(rare, rare_clusters)
        ri, ci = linear_sum_assignment(-cm)
        metrics["rare_recall"] = cm[1, ci[ri == 1]].sum() / max(rare.sum(), 1)
        candidate_rows = []
        for cluster in range(cm.shape[1]):
            tp = float(cm[1, cluster])
            precision = tp / max(float(cm[:, cluster].sum()), 1.0)
            recall = tp / max(float(rare.sum()), 1.0)
            f1 = 2 * precision * recall / max(precision + recall, 1e-12)
            candidate_rows.append((f1, recall, precision, cluster))
        best_rare = max(candidate_rows)
        metrics["rare_isolated_f1"] = best_rare[0]
        metrics["rare_isolated_f1_recall"] = best_rare[1]
        metrics["rare_isolated_f1_precision"] = best_rare[2]
        pure = [j for j in range(cm.shape[1]) if cm[:, j].sum() >= 5 and
                cm[1, j] / cm[:, j].sum() >= 0.5]
        metrics["rare_purity50_recall"] = float(cm[1, pure].sum() / max(rare.sum(), 1)) if pure else 0.0
        metrics["rare_ASW"] = silhouette_score(z, rare)
        split = StratifiedShuffleSplit(n_splits=1, test_size=0.35, random_state=0)
        train, test = next(split.split(z, rare))
        clf = LogisticRegression(max_iter=500, class_weight="balanced").fit(z[train], rare[train])
        probability = clf.predict_proba(z[test])[:, 1]
        from sklearn.metrics import roc_auc_score, average_precision_score
        metrics["rare_AUROC"] = roc_auc_score(rare[test], probability)
        metrics["rare_average_precision"] = average_precision_score(rare[test], probability)
    else:
        metrics["rare_recall"] = np.nan
    sample_acc, sample_base = probe(z, obs["Batch"].values, obs["Cancer_Type"].values)
    cancer_acc, cancer_base = probe(z, obs["Cancer_Type"].values, obs["Cancer_Type"].values, within_cancer=False)
    metrics["shared_sample_probe"] = sample_acc
    metrics["shared_sample_baseline"] = sample_base
    metrics["shared_cancer_probe"] = cancer_acc
    metrics["shared_cancer_baseline"] = cancer_base
    # Compare gene-wise biological log-fold changes with clean expression.
    clean = clean / clean.sum(1, keepdims=True) * 1e4
    corrected = corrected / corrected.sum(1, keepdims=True) * 1e4
    clean_log = np.log1p(clean)
    corrected_log = np.log1p(corrected)
    fc_clean, fc_corrected = [], []
    for lineage in np.unique(labels):
        mask = labels == lineage
        if mask.sum() < 2:
            continue
        fc_clean.append(clean_log[mask].mean(0) - clean_log[~mask].mean(0))
        fc_corrected.append(corrected_log[mask].mean(0) - corrected_log[~mask].mean(0))
    fc_clean, fc_corrected = np.asarray(fc_clean), np.asarray(fc_corrected)
    correlations = [pearsonr(x, y)[0] for x, y in zip(fc_clean, fc_corrected)
                    if np.std(x) > 0 and np.std(y) > 0]
    metrics["logfc_pearson"] = float(np.mean(correlations)) if correlations else np.nan
    metrics["logfc_valid_comparisons"] = len(correlations)
    metrics["logfc_rmse"] = float(np.sqrt(np.mean((fc_clean - fc_corrected) ** 2)))
    return metrics


def run_variant(a, variant, seed, epochs, outbase, residual_scale, residual_l2_weight, residual_warmup_epochs,
                adv_weight, struct_weight, orth_weight, cancer_adv_weight, retention_weight,
                cross_adv_weight, latent_dims):
    work = outbase / variant
    work.mkdir(parents=True, exist_ok=True)
    cmd = [sys.executable, str(SRC / "run_hd_model.py"), str(outbase / "simulated.h5ad"),
           "--variant", variant, "--seed", str(seed), "--epochs", str(epochs),
           "--patience", "15", "--residual-scale", str(residual_scale),
           "--residual-l2-weight", str(residual_l2_weight),
           "--residual-warmup-epochs", str(residual_warmup_epochs),
           "--adv-weight", str(adv_weight), "--cross-adv-weight", str(cross_adv_weight),
           "--struct-weight", str(struct_weight),
           "--cancer-adv-weight", str(cancer_adv_weight), "--retention-weight", str(retention_weight),
           "--orth-weight", str(orth_weight),
           "--shared-dim", str(latent_dims[0]), "--cancer-dim", str(latent_dims[1]),
           "--sample-dim", str(latent_dims[2]), "--output", str(work)]
    subprocess.run(cmd, check=True)
    latents = np.load(work / "shared.npy")
    corrected = np.load(work / "corrected_expression.npy")
    corrected = corrected / corrected.sum(1, keepdims=True) * 1e4
    metadata = json.loads((work / "run_metadata.json").read_text())
    return latents, corrected, metadata


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--confound", type=float, default=0.7)
    p.add_argument("--simulator", choices=["latent", "empirical"], default="latent")
    p.add_argument("--regime", choices=["nonlinear", "linear", "technical_dominant", "bio_dominant"], default="nonlinear")
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--epochs", type=int, default=60)
    p.add_argument("--shared-dim", type=int, default=14)
    p.add_argument("--cancer-dim", type=int, default=3)
    p.add_argument("--sample-dim", type=int, default=3)
    p.add_argument("--variants", default="full,no_adv,no_cross_adv,no_cancer_adv,no_retention,no_struct,no_orth,no_hierarchy,no_residual,split_only,shuffle")
    p.add_argument("--skip-hd", action="store_true")
    p.add_argument("--residual-scale", type=float, default=0.2)
    p.add_argument("--residual-l2-weight", type=float, default=0.0001)
    p.add_argument("--residual-warmup-epochs", type=int, default=20)
    p.add_argument("--adv-weight", type=float, default=5.0)
    p.add_argument("--cross-adv-weight", type=float, default=5.0)
    p.add_argument("--cancer-adv-weight", type=float, default=5.0)
    p.add_argument("--retention-weight", type=float, default=20.0)
    p.add_argument("--struct-weight", type=float, default=0.1)
    p.add_argument("--orth-weight", type=float, default=0.01)
    p.add_argument("--run-name", default="")
    args = p.parse_args()
    outbase = BASE / "results" / (args.run_name or f"confound_{args.confound:.1f}_seed_{args.seed}")
    outbase.mkdir(parents=True, exist_ok=True)
    a = (generate_empirical(args.confound, args.seed) if args.simulator == "empirical" else
         generate(args.confound, args.seed, regime=args.regime))
    a.write_h5ad(outbase / "simulated.h5ad", compression="gzip")
    clean = a.layers["clean_counts"]
    variants = [] if args.skip_hd else [v for v in args.variants.split(",") if v]
    rows = (pd.read_csv(outbase / "metrics.csv").to_dict("records")
            if args.skip_hd and (outbase / "metrics.csv").exists() else [])
    for variant in variants:
        z, corrected, metadata = run_variant(a, variant, args.seed, args.epochs, outbase,
                                            args.residual_scale, args.residual_l2_weight,
                                            args.residual_warmup_epochs, args.adv_weight,
                                            args.struct_weight, args.orth_weight, args.cancer_adv_weight,
                                            args.retention_weight, args.cross_adv_weight,
                                            (args.shared_dim, args.cancer_dim, args.sample_dim))
        row = evaluate(a, z, corrected, clean, args.seed)
        for branch in ["shared", "cancer", "sample"]:
            branch_z = np.load(outbase / variant / f"{branch}.npy")
            for target, key, within in [
                ("Batch", "sample", True), ("Cancer_Type", "cancer", False),
                ("BroadType", "broad", False),
            ]:
                accuracy, baseline = probe(branch_z, a.obs[target].values,
                                           a.obs["Cancer_Type"].values, within_cancer=within)
                row[f"{branch}_{key}_probe"] = accuracy
                row[f"{branch}_{key}_baseline"] = baseline
        row.update({"variant": variant, "confound": args.confound, "seed": args.seed,
                    "simulator": args.simulator, "regime": args.regime,
                    "seconds": metadata["seconds"], "best_epoch": metadata["best"]["epoch"]})
        rows.append(row)
        print(json.dumps(row, indent=2), flush=True)
        pd.DataFrame(rows).to_csv(outbase / "metrics.csv", index=False)
    # A matched scVI control uses the same backbone and optimization budget.
    sys.path.insert(0, str(COMMON))
    from rigorous_common import run_ccvae
    z_scvi, model = run_ccvae(a.copy(), "Batch", epochs=args.epochs, n_latent=20,
                             n_layers=2, gene_likelihood="zinb", seed=args.seed)
    reference_batch = sorted(a.obs["Batch"].astype(str).unique())[0]
    den = np.asarray(model.get_normalized_expression(library_size=1e4,
                                                    transform_batch=reference_batch))
    scvi_out = outbase / "matched_scVI"
    scvi_out.mkdir(exist_ok=True)
    np.save(scvi_out / "shared.npy", z_scvi)
    np.save(scvi_out / "corrected_expression.npy", den)
    row = evaluate(a, z_scvi, den, clean, args.seed)
    row.update({"variant": "matched_scVI", "confound": args.confound, "seed": args.seed,
                "simulator": args.simulator, "regime": args.regime,
                "seconds": np.nan, "best_epoch": np.nan})
    rows.append(row)
    pd.DataFrame(rows).to_csv(outbase / "metrics.csv", index=False)
    print(json.dumps(row, indent=2), flush=True)


if __name__ == "__main__":
    main()
