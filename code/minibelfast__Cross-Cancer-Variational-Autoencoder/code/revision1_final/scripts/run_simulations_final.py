"""Seeded simulation ablation, confounding stress tests, and latent-dimension sweep."""
import os
import sys
import json
import time
import traceback
from pathlib import Path

import numpy as np
import pandas as pd
import anndata as ad
import scanpy as sc
from scipy import sparse

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, "/mnt/data3/STrnaseq/script/SCbatch")
from rigorous_common import (set_seed, run_ccvae, run_scvi_default, run_harmony,
    run_bbknn, run_scanorama, pca_embedding, knn_graph, leiden_labels, peak_gb)
from simulation import generate_simulation_data

BASE = Path("/mnt/data3/STrnaseq/script/SCbatch/revision1_final/simulations")
BASE.mkdir(parents=True, exist_ok=True)
DIMS = [5, 10, 20, 30, 50]


def prep(adata):
    adata = adata.copy()
    adata.layers["counts"] = adata.X.copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    adata.obs["Evaluation_Subtype"] = (
        adata.obs["Detailed_Subtype"].astype(str) + "|" + adata.obs["State"].astype(str)
    )
    return adata


def truth_markers(rows):
    """Canonical injected markers; excludes the 200 diffuse CAF-background genes."""
    genes = set()
    broad = rows["BroadType"].astype(str).iloc[0]
    state = rows["State"].astype(str).iloc[0]
    subtype = rows["Detailed_Subtype"].astype(str).iloc[0]
    if "Liver_Macrophage_Kupffer" in subtype:
        genes.update(range(0, 5))
    if "Lung_Macrophage_Alveolar" in subtype:
        genes.update(range(5, 10))
    if "Kidney_Macrophage_Interstitial" in subtype:
        genes.update(range(10, 15))
    if state == "Tumor":
        genes.update(range(15, 25))
    if broad == "Macrophage":
        genes.update(range(25, 35))
    elif broad == "T_cell":
        genes.update(range(35, 45))
    elif broad == "Fibroblast":
        genes.update(range(45, 55))
    return {f"Gene_{i}" for i in genes}


def marker_f1(adata, denoised=None):
    work = adata.copy()
    if denoised is not None:
        work.X = np.log1p(np.asarray(denoised))
    sc.tl.rank_genes_groups(work, groupby="Evaluation_Subtype", method="wilcoxon",
                            key_added="markers")
    result = work.uns["markers"]
    per_group = []
    for group in result["names"].dtype.names:
        rows = work.obs[work.obs["Evaluation_Subtype"] == group]
        if len(rows) < 5:
            continue
        truth = truth_markers(rows)
        if not truth:
            continue
        pred = set(result["names"][group][:len(truth)])
        tp = len(pred & truth)
        f1 = 2 * tp / (len(pred) + len(truth)) if pred else 0.0
        per_group.append({"group": group, "n_true": len(truth), "tp": tp, "F1": f1})
    if not per_group:
        return np.nan, []
    return float(np.mean([x["F1"] for x in per_group])), per_group


def generate_stress(n_cells=2000, n_genes=2000, n_organs=4, fc=1.5,
                    design="confounded", seed=0):
    """Hierarchical simulator with explicit confounded, independent, or dominant designs."""
    rng = np.random.default_rng(seed)
    broad_types = ["Macrophage", "T_cell", "Fibroblast", "Endothelial"]
    organs = ["Liver", "Lung", "Kidney", "Bladder"][:n_organs]
    organ_ids = rng.integers(0, n_organs, n_cells)
    broad_ids = rng.choice(4, n_cells, p=[0.4, 0.3, 0.2, 0.1])
    latent_dim = 15
    centers = rng.normal(0, 5, (4, latent_dim))
    latent = np.zeros((n_cells, latent_dim))
    for i in range(n_cells):
        latent[i] = rng.multivariate_normal(centers[broad_ids[i]], np.eye(latent_dim) * 0.5)
    organ_scale = 5.0 if design == "biology-dominant" else 1.5
    organ_shifts = rng.normal(0, organ_scale, (n_organs, 4, latent_dim))
    for i in range(n_cells):
        latent[i] += organ_shifts[organ_ids[i], broad_ids[i]]

    batch_scale = {"confounded": 2.5, "tech-dominant": 5.0,
                   "biology-dominant": 0.5}[design]
    batch_ids = np.zeros(n_cells, dtype=int)
    for i in range(n_cells):
        if design == "confounded":
            batch_ids[i] = organ_ids[i] % 3 if rng.random() < 0.7 else (organ_ids[i] + 1) % 3
        else:
            batch_ids[i] = rng.integers(0, 3)  # genuinely independent technical assignment
    tech_shifts = rng.normal(0, batch_scale, (3, latent_dim))
    for i in range(n_cells):
        b = batch_ids[i]
        latent[i] += tech_shifts[b]
        latent[i] *= 1.0 + 0.2 * np.sin(tech_shifts[b])

    tumor_shift = rng.normal(1, 0.5, latent_dim)
    tumor_shift /= np.linalg.norm(tumor_shift)
    detailed, states = [], []
    for i in range(n_cells):
        organ, broad = organs[organ_ids[i]], broad_types[broad_ids[i]]
        subtype, state = f"{organ}_{broad}", "Normal"
        if broad == "Macrophage":
            tumor = rng.random() < 0.6
            if organ == "Liver":
                subtype, state = (("Liver_Macrophage_Mono_derived_TAM", "Tumor") if tumor
                                  else ("Liver_Macrophage_Kupffer", "Resident"))
            elif organ == "Lung":
                subtype, state = (("Lung_Macrophage_TAM", "Tumor") if tumor
                                  else ("Lung_Macrophage_Alveolar", "Resident"))
            elif organ == "Kidney":
                subtype, state = (("Kidney_Macrophage_Inflammatory", "Tumor") if tumor
                                  else ("Kidney_Macrophage_Interstitial", "Resident"))
            else:
                subtype, state = ((f"{organ}_Macrophage_TAM", "Tumor") if tumor
                                  else (f"{organ}_Macrophage", "Resident"))
        elif broad == "T_cell":
            subtype, state = ((f"{organ}_T_Exhausted", "Tumor") if rng.random() < 0.5
                              else (f"{organ}_T_Effector", "Resident"))
        elif broad == "Fibroblast":
            subtype, state = ((f"{organ}_CAF", "Tumor") if rng.random() < 0.4
                              else (f"{organ}_Fibroblast", "Resident"))
        detailed.append(subtype)
        states.append(state)
        if state == "Tumor":
            latent[i] += tumor_shift * fc * (3.0 if broad == "Fibroblast" else 1.0)

    W = rng.standard_normal((latent_dim, n_genes)) * 0.1
    W[:, :55] = 0.0
    X_log = latent @ W

    def add(mask, idx, fold):
        rows = np.where(mask)[0]
        if len(rows):
            X_log[np.ix_(rows, idx)] += np.log(fold)

    subtype_arr = np.asarray(detailed)
    state_arr = np.asarray(states)
    add(subtype_arr == "Liver_Macrophage_Kupffer", np.arange(0, 5), fc * 4)
    add(subtype_arr == "Lung_Macrophage_Alveolar", np.arange(5, 10), fc * 4)
    add(subtype_arr == "Kidney_Macrophage_Interstitial", np.arange(10, 15), fc * 4)
    add(state_arr == "Tumor", np.arange(15, 25), fc * 10)
    add(broad_ids == 0, np.arange(25, 35), 5)
    add(broad_ids == 1, np.arange(35, 45), 5)
    add(broad_ids == 2, np.arange(45, 55), 5)
    caf = (state_arr == "Tumor") & (broad_ids == 2)
    caf_genes = np.random.default_rng(42).choice(np.arange(55, n_genes), 200, replace=False)
    add(caf, caf_genes, fc * 2)

    X_exp = np.exp(X_log)
    probs = X_exp / X_exp.sum(1, keepdims=True)
    counts = rng.poisson(probs * rng.lognormal(9.5, 0.3, n_cells)[:, None])
    drop = rng.uniform(0.3, 0.7, counts.shape)
    counts[rng.random(counts.shape) < drop] = 0
    obs = pd.DataFrame(index=[f"Cell_{i}" for i in range(n_cells)])
    obs["Organ"] = [organs[i] for i in organ_ids]
    obs["BroadType"] = [broad_types[i] for i in broad_ids]
    obs["State"] = state_arr
    obs["Detailed_Subtype"] = detailed
    obs["Patient_Batch"] = [f"Patient_{i}" for i in batch_ids]
    var = pd.DataFrame(index=[f"Gene_{i}" for i in range(n_genes)])
    return ad.AnnData(X=counts, obs=obs, var=var)


def evaluate(adata, emb, den, method, design, rep, seconds):
    from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score, silhouette_score
    from scib_metrics.metrics import (ilisi_knn, clisi_knn, kbet, graph_connectivity,
                                      silhouette_label, silhouette_batch)
    from scib_metrics.nearest_neighbors import NeighborsResults
    label = adata.obs["Evaluation_Subtype"].astype(str).values
    batch = adata.obs["Patient_Batch"].astype(str).values
    organ = adata.obs["Organ"].astype(str).values
    pred = leiden_labels(emb, resolution=1.0, k=25)
    idx, dist = knn_graph(emb, k=25)
    nn = NeighborsResults(indices=idx, distances=dist)
    f1, _ = marker_f1(adata, den)
    kb = kbet(nn, batch)
    return {
        "Method": method, "Design": design, "Rep": rep, "ARI": adjusted_rand_score(label, pred),
        "NMI": normalized_mutual_info_score(label, pred),
        "ASW_label": float(silhouette_label(emb, label)),
        "ASW_organ_raw": float(silhouette_score(emb, organ)),
        "F1": f1, "iLISI": float(ilisi_knn(nn, batch)),
        "cLISI": float(clisi_knn(nn, label)),
        "kBET": float(kb[0] if isinstance(kb, tuple) else kb),
        "GraphConn": float(graph_connectivity(nn, label)),
        "ASW_batch": float(silhouette_batch(emb, label, batch)),
        "iLISI_organ": float(ilisi_knn(nn, organ)),
        "Time_s": seconds,
    }


def run_all_methods(adata, design, rep, latent_dim=None):
    methods = {}
    timings = {}
    start = time.time(); methods["Uncorrected"] = (pca_embedding(adata), None); timings["Uncorrected"] = time.time() - start
    start = time.time(); methods["Harmony"] = (run_harmony(adata, "Patient_Batch"), None); timings["Harmony"] = time.time() - start
    start = time.time(); methods["BBKNN"] = (run_bbknn(adata, "Patient_Batch")[0], None); timings["BBKNN"] = time.time() - start
    start = time.time(); methods["Scanorama"] = (run_scanorama(adata, "Patient_Batch"), None); timings["Scanorama"] = time.time() - start

    vae_specs = [
        ("scVI-default", lambda a: run_scvi_default(a, "Patient_Batch", epochs=150)),
        ("CC-VAE", lambda a: run_ccvae(a, "Patient_Batch", epochs=150,
                                      n_latent=latent_dim or 20)),
        ("CC-VAE-NB", lambda a: run_ccvae(a, "Patient_Batch", epochs=150,
                                         n_latent=latent_dim or 20, gene_likelihood="nb")),
        ("VAE-uncond", None),
        ("Cond-both", lambda a: run_ccvae(a, "Patient_Batch", epochs=150,
                                         n_latent=latent_dim or 20, encode_covariates=True)),
    ]
    for name, fn in vae_specs:
        start = time.time()
        try:
            if name == "VAE-uncond":
                import scvi
                work = adata.copy()
                set_seed(0)
                scvi.model.SCVI.setup_anndata(work, layer="counts")
                model = scvi.model.SCVI(work, n_latent=latent_dim or 20, n_layers=2,
                                        n_hidden=128, dropout_rate=0.1,
                                        dispersion="gene", gene_likelihood="zinb")
                model.train(max_epochs=150, batch_size=128, early_stopping=True,
                            early_stopping_patience=20, train_size=0.9,
                            plan_kwargs={"lr": 1e-3, "weight_decay": 1e-5})
                emb = model.get_latent_representation()
            else:
                work = adata.copy()
                emb, model = fn(work)
            den = np.asarray(model.get_normalized_expression(library_size=1e4))
            methods[name] = (np.asarray(emb), den)
            timings[name] = time.time() - start
            del model, work, den
        except Exception:
            print("FAILED", name, flush=True); traceback.print_exc()
    rows = []
    for name, (emb, den) in methods.items():
        rows.append(evaluate(adata.copy(), emb, den, name, design, rep, timings[name]))
        print(design, rep, name, "ARI", round(rows[-1]["ARI"], 3), "F1", round(rows[-1]["F1"], 3), flush=True)
    return rows


def paired_stats(df, path):
    from scipy.stats import wilcoxon
    comparisons = [("CC-VAE", "scVI-default"), ("CC-VAE", "VAE-uncond"),
                   ("CC-VAE", "Cond-both"), ("CC-VAE", "CC-VAE-NB")]
    metrics = ["ARI", "NMI", "F1", "ASW_label", "iLISI", "kBET", "ASW_batch"]
    rows = []
    for left, right in comparisons:
        for metric in metrics:
            wide = df[df["Method"].isin([left, right])].pivot_table(
                index=["Design", "Rep"], columns="Method", values=metric).dropna()
            if len(wide) < 5:
                continue
            delta = wide[left] - wide[right]
            p = wilcoxon(delta).pvalue if np.any(delta != 0) else 1.0
            rows.append({"left": left, "right": right, "metric": metric, "n_pairs": len(delta),
                         "mean_left": wide[left].mean(), "mean_right": wide[right].mean(),
                         "mean_delta": delta.mean(), "sd_delta": delta.std(),
                         "wilcoxon_p": p})
    out = pd.DataFrame(rows)
    if len(out):
        from statsmodels.stats.multitest import multipletests
        out["BH_q"] = multipletests(out["wilcoxon_p"], method="fdr_bh")[1]
    out.to_csv(path, index=False)


def main(mode, n_rep):
    rows = []
    if mode == "ablation":
        conditions = [(4, 1.2), (4, 1.5), (4, 2.0), (2, 1.5)]
        for organs, fc in conditions:
            for rep in range(n_rep):
                design = f"Org{organs}_FC{fc}"
                set_seed(1000 * rep + int(fc * 10) + organs)
                adata = prep(generate_simulation_data(n_cells=2000, n_organs=organs, fc=fc))
                rows.extend(run_all_methods(adata, design, rep))
                pd.DataFrame(rows).to_csv(BASE / "ablation_metrics.csv", index=False)
        paired_stats(pd.DataFrame(rows), BASE / "ablation_paired_stats.csv")
    elif mode == "confounded":
        for design in ["confounded", "tech-dominant", "biology-dominant"]:
            for rep in range(n_rep):
                fc = 1.2 if design != "confounded" else 1.5
                adata = prep(generate_stress(fc=fc, design=design, seed=100 * rep + len(design)))
                rows.extend(run_all_methods(adata, design, rep))
                pd.DataFrame(rows).to_csv(BASE / "confounded_metrics.csv", index=False)
    elif mode == "latentdim":
        for rep in range(n_rep):
            set_seed(2000 + rep)
            adata = prep(generate_simulation_data(n_cells=2000, n_organs=4, fc=1.5))
            for dim in DIMS:
                start = time.time()
                emb, model = run_ccvae(adata.copy(), "Patient_Batch", epochs=150, n_latent=dim)
                den = np.asarray(model.get_normalized_expression(library_size=1e4))
                rows.append(evaluate(adata.copy(), emb, den, "CC-VAE", "simulation", rep,
                                     time.time() - start))
                rows[-1]["n_latent"] = dim
                pd.DataFrame(rows).to_csv(BASE / "latentdim_simulation.csv", index=False)
                del model, den
    else:
        raise ValueError(mode)
    print("DONE", mode, len(rows), flush=True)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "ablation",
         int(sys.argv[2]) if len(sys.argv) > 2 else 5)
