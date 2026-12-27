"""Controlled input-layer perturbations using fixed Geneformer and scGPT weights."""

from __future__ import annotations

import gzip
import json
import pathlib
import pickle
import sys
import time

import numpy as np
import pandas as pd
import torch
from scipy.spatial import cKDTree
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score, balanced_accuracy_score, f1_score
from sklearn.model_selection import StratifiedKFold
from sklearn.neighbors import KNeighborsClassifier
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import Normalizer, StandardScaler
from transformers import BertForMaskedLM


ROOT = pathlib.Path(__file__).resolve().parents[2]
DATA = ROOT / "work/data"
WP1 = ROOT / "work/wp1"
OUT = ROOT / "work/wp6/controlled"
EMB = OUT / "embeddings"
EMB.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(ROOT / "work/scripts"))
from wp2_scgpt_embed import build_cells, instantiate_model  # noqa: E402


def load_inputs():
    counts = pd.read_csv(
        DATA / "GSE71982_RSEM_Counts_Matrix.txt.gz",
        sep="\t",
        index_col=0,
        low_memory=False,
    )
    counts.index = counts.index.astype(str).str.replace('"', "", regex=False)
    counts = counts.drop(index=[x for x in ["EGFP", "tdTom"] if x in counts.index])
    counts = counts.apply(pd.to_numeric, errors="coerce").fillna(0.0)
    phenos = []
    for path in sorted(DATA.glob("GSE71982_*PhenoData.txt.gz")):
        frame = pd.read_csv(path, sep="\t")
        name_col = "Short_Name" if "Short_Name" in frame.columns else "ShortSampleName"
        phenos.append(frame[[name_col, "GroupID"]].rename(columns={name_col: "cell"}))
    pheno = pd.concat(phenos, ignore_index=True).drop_duplicates("cell")
    cells = [c for c in pheno["cell"] if c in counts.columns]
    pheno = pheno.set_index("cell").loc[cells].reset_index()
    return counts[cells], pheno


def parse_biotypes():
    biotype = {}
    with gzip.open(DATA / "ncbi_mouse_gene_info.gz", "rt", errors="replace") as handle:
        header = [x.lstrip("#") for x in handle.readline().rstrip("\n").split("\t")]
        for line in handle:
            row = dict(zip(header, line.rstrip("\n").split("\t")))
            biotype[row["GeneID"]] = row.get("type_of_gene", "unknown")
    return biotype


def parse_hcop_best():
    hcop = pd.read_csv(
        DATA / "HCOP/human_mouse_hcop_fifteen_column.txt.gz",
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )
    candidates = {}
    for row in hcop.itertuples(index=False):
        gid = str(row.mouse_entrez_gene)
        ens = str(row.human_ensembl_gene)
        sym = str(row.human_symbol)
        if not gid or gid == "-" or not ens.startswith("ENSG"):
            continue
        support_count = len([s for s in str(row.support).split(",") if s and s != "-"])
        rec = (support_count, ens, sym)
        candidates.setdefault(gid, []).append(rec)
    best = {}
    for gid, recs in candidates.items():
        # Maximum number of supporting HCOP resources; deterministic lexical tie-break.
        recs = sorted(recs, key=lambda x: (-x[0], x[1], x[2]))
        best[gid] = recs[0]
    return best


def mapping_sets(counts, mapping_df, hcop_best, biotypes, gf_vocab, sc_vocab):
    gene_to_gid = mapping_df.set_index("mouse_symbol")["mouse_gene_id"].to_dict()
    ncbi_ens, ncbi_sym = {}, {}
    gorth_r = pd.read_csv(WP1 / "gorth_raw.tsv", sep="\t", keep_default_na=False, dtype=str)
    gorth_r = gorth_r.replace({"N/A": "", "nan": "", "": ""})
    gorth = {}
    for symbol, part in gorth_r.groupby("mouse_query"):
        ens = sorted(set(part.loc[part.human_ensembl.str.startswith("ENSG"), "human_ensembl"]))
        syms = sorted(set(part.loc[part.human_ensembl.str.startswith("ENSG"), "human_symbol"]))
        if len(ens) == 1 and len(syms) == 1:
            gorth[str(symbol)] = (ens[0], syms[0])
    hcop_single = {}
    for row in mapping_df.itertuples(index=False):
        if row.ncbi_state == "single_human_ortholog":
            ncbi_ens[str(row.mouse_symbol)] = str(row.human_ensembles)
            ncbi_sym[str(row.mouse_symbol)] = str(row.human_symbols)
        if hasattr(row, "hcop_state") and row.hcop_state == "single_hcop_human":
            hcop_single[str(row.mouse_symbol)] = (
                str(row.hcop_human_ensembles),
                str(row.hcop_human_symbols),
            )
    hcop_primary = {}
    for symbol in mapping_df.mouse_symbol.astype(str):
        gid = str(gene_to_gid.get(symbol, ""))
        if gid in hcop_best:
            _, ens, sym = hcop_best[gid]
            hcop_primary[symbol] = (ens, sym)

    mappings = {"ncbi_single": {}, "gorth_single": {}, "hcop_single": {}, "hcop_primary_supported": {}}
    for symbol, ens in ncbi_ens.items():
        mappings["ncbi_single"][symbol] = {"ensembl": ens, "symbol": ncbi_sym.get(symbol, "")}
    for symbol, (ens, sym) in gorth.items():
        mappings["gorth_single"][symbol] = {"ensembl": ens, "symbol": sym}
    for symbol, (ens, sym) in hcop_single.items():
        mappings["hcop_single"][symbol] = {"ensembl": ens, "symbol": sym}
    for symbol, (ens, sym) in hcop_primary.items():
        mappings["hcop_primary_supported"][symbol] = {"ensembl": ens, "symbol": sym}

    # Model-specific visibility and matched null controls.
    for model, key, vocab in [
        ("geneformer", "ensembl", gf_vocab),
        ("scgpt", "symbol", sc_vocab),
    ]:
        ncbi_vis = {
            m: v[key]
            for m, v in mappings["ncbi_single"].items()
            if v[key] in vocab
        }
        hcop_vis = {
            m: v[key]
            for m, v in mappings["hcop_single"].items()
            if v[key] in vocab
        }
        length = pd.read_csv(OUT / "mouse_gene_lengths.csv", dtype={"mouse_gene_id": str})
        length_map = length.set_index("mouse_gene_id")["gene_length_bp"].to_dict()
        expr = counts.mean(axis=1)
        genes = sorted(ncbi_vis)
        props = pd.DataFrame(index=genes)
        props["expr"] = np.log1p(expr.reindex(genes).to_numpy(float))
        props["length"] = np.log1p(
            pd.Series({g: length_map.get(str(gene_to_gid.get(g, "")), np.nan) for g in genes})
        )
        med_len = props["length"].median()
        props["length_z"] = ((props["length"].fillna(med_len) - props["length"].mean()) / props["length"].std()).fillna(0)
        props["expr_z"] = (props["expr"] - props["expr"].mean()) / props["expr"].std()
        props["biotype"] = [
            biotypes.get(str(gene_to_gid.get(g, "")), "unknown") for g in genes
        ]
        # 1) Actual HCOP-gap-sized random drop from NCBI, matched for expression,
        # gene length and biotype; these are controls, not the actually lost genes.
        lost = sorted(set(ncbi_vis) - set(hcop_vis))
        def greedy_kdtree_match(targets, pool):
            """Nearest unused control per biotype in two-dimensional property space."""
            targets = [x for x in targets if x in props.index]
            pool = [x for x in pool if x in props.index]
            chosen, used = [], set()
            for bt in sorted(set(props.loc[targets, "biotype"])):
                t = [x for x in targets if props.at[x, "biotype"] == bt]
                p = [x for x in pool if props.at[x, "biotype"] == bt and x not in used]
                if len(p) < len(t):
                    continue
                coords_p = props.loc[p, ["expr_z", "length_z"]].to_numpy()
                coords_t = props.loc[t, ["expr_z", "length_z"]].to_numpy()
                tree = cKDTree(coords_p)
                k = min(len(p), max(20, min(200, len(p))))
                distances, indices = tree.query(coords_t, k=k)
                if k == 1:
                    distances = distances[:, None]
                    indices = indices[:, None]
                for row, target in enumerate(t):
                    picked = None
                    for j in indices[row]:
                        candidate = p[int(j)]
                        if candidate not in used:
                            picked = candidate
                            break
                    if picked is None:
                        # Deterministic fallback for pathological ties.
                        remaining = [x for x in p if x not in used]
                        if not remaining:
                            break
                        d = (
                            (props.loc[remaining, "expr_z"].to_numpy() - props.at[target, "expr_z"]) ** 2
                            + (props.loc[remaining, "length_z"].to_numpy() - props.at[target, "length_z"]) ** 2
                        )
                        picked = remaining[int(np.argmin(d))]
                    chosen.append(picked)
                    used.add(picked)
            return chosen

        chosen_controls = greedy_kdtree_match(lost, sorted(set(ncbi_vis)))
        mappings.setdefault("nulls", {})[f"{model}_ncbi_matched_drop_hcop_gap"] = {
            g: v for g, v in mappings["ncbi_single"].items() if g not in set(chosen_controls)
        }

        # 2) Same token-count-sized NCBI subset with one-to-one greedy matching
        # to the expression/length/biotype distribution of HCOP-visible genes.
        targets = sorted(hcop_vis)
        subset = greedy_kdtree_match(targets, sorted(set(ncbi_vis)))
        mappings["nulls"][f"{model}_ncbi_token_count_matched"] = {
            g: mappings["ncbi_single"][g] for g in subset if g in mappings["ncbi_single"]
        }

        protein = {
            g: v
            for g, v in mappings["ncbi_single"].items()
            if biotypes.get(str(gene_to_gid.get(g, "")), "unknown") == "protein-coding"
        }
        mappings["nulls"][f"{model}_ncbi_protein_coding_only"] = protein
        hair = {"Myo6", "Myo7a", "Pou4f3", "Pvalb", "Cib2", "Atoh1", "Lhx3", "Barhl1", "Gfi1", "Tmc1"}
        mappings["nulls"][f"{model}_ncbi_hair_marker_ablated"] = {
            g: v for g, v in mappings["ncbi_single"].items() if g not in hair
        }
        # Record model-specific mapping counts and null-matching sets.
        report = []
        for name, mapping in mappings.items():
            if name == "nulls":
                continue
            report.append(
                {
                    "model": model,
                    "policy": name,
                    "mapped_mouse_genes": len(mapping),
                    "visible_tokens": len({v[key] for v in mapping.values() if v[key] in vocab}),
                    "vocab": "ensembl" if model == "geneformer" else "symbol",
                }
            )
        for name, mapping in mappings["nulls"].items():
            if name.startswith(model):
                report.append(
                    {
                        "model": model,
                        "policy": name.split(f"{model}_", 1)[1],
                        "mapped_mouse_genes": len(mapping),
                        "visible_tokens": len({v[key] for v in mapping.values() if v[key] in vocab}),
                        "vocab": "ensembl" if model == "geneformer" else "symbol",
                    }
                )
        (OUT / f"mapping_policy_counts_{model}.csv").write_text(
            pd.DataFrame(report).to_csv(index=False), encoding="utf-8"
        )
    return mappings


def gf_embeddings(counts, pheno, mapping, policy, max_genes=4094):
    token_dict = pickle.load(open(DATA / "Geneformer_gc104M_token_dictionary.pkl", "rb"))
    med = pickle.load(open(DATA / "Geneformer_gc104M_gene_median.pkl", "rb"))
    vocab = {k for k in token_dict if str(k).startswith("ENSG")}
    mouse_to_human = {
        m: v["ensembl"] for m, v in mapping.items() if v["ensembl"] in vocab
    }
    valid = pd.Series(mouse_to_human).reindex(counts.index)
    mask = valid.notna()
    table = counts.loc[mask].copy()
    table.index = valid.loc[mask].values
    table = table.groupby(level=0).sum()
    meds = pd.Series(med).reindex(table.index).astype(float)
    keep = meds.notna() & (meds > 0)
    table = table.loc[keep]
    meds = meds.loc[keep]
    totals = counts.sum(axis=0).astype(float)
    cls, eos = int(token_dict["<cls>"]), int(token_dict["<eos>"])
    seqs, meta = [], []
    for cell in pheno.cell:
        vals = table[cell].to_numpy(float)
        nz = np.flatnonzero(vals > 0)
        scaled = vals[nz] / totals[cell] * 10000 / meds.to_numpy()[nz]
        order = np.argsort(-scaled, kind="stable")[:max_genes]
        ids = [int(token_dict[x]) for x in table.index.to_numpy()[nz][order]]
        seqs.append([cls] + ids + [eos])
        meta.append(
            {
                "cell": cell,
                "mapped_genes_visible": len(nz),
                "sequence_tokens": len(ids) + 2,
                "visible_count_fraction": table[cell].sum() / totals[cell] if totals[cell] > 0 else np.nan,
                "top_gene_scaled_sum": float(scaled[order].sum()),
            }
        )
    model = BertForMaskedLM.from_pretrained(
        ROOT / "work/models/Geneformer-V2-104M", local_files_only=True
    ).eval()
    pad = int(token_dict["<pad>"])
    order = np.argsort([len(x) for x in seqs], kind="stable")
    inv = np.empty_like(order)
    inv[order] = np.arange(len(order))
    embs = []
    started = time.time()
    with torch.inference_mode():
        for start in range(0, len(order), 8):
            idx = order[start : start + 8]
            batch = [seqs[i] for i in idx]
            width = max(map(len, batch))
            ids = torch.full((len(batch), width), pad, dtype=torch.long)
            att = torch.zeros((len(batch), width), dtype=torch.long)
            pm = torch.zeros((len(batch), width), dtype=torch.float32)
            for j, seq in enumerate(batch):
                ids[j, : len(seq)] = torch.tensor(seq)
                att[j, : len(seq)] = 1
                pm[j, 1 : len(seq) - 1] = 1
            h = model(input_ids=ids, attention_mask=att, output_hidden_states=True).hidden_states[-1]
            pooled = (h * pm.unsqueeze(-1)).sum(1) / pm.sum(1, keepdim=True).clamp(min=1)
            embs.append(pooled.numpy().astype(np.float32))
            if start == 0 or (start // 8 + 1) % 10 == 0:
                print("GF", policy, start, len(order), round(time.time() - started, 1), flush=True)
    np.save(EMB / f"geneformer_{policy}.npy", np.vstack(embs)[inv])
    pd.DataFrame(meta).to_csv(OUT / f"geneformer_{policy}_sequence_metadata.csv", index=False)
    del model


def sc_embeddings(counts, pheno, mapping, policy):
    model_dir = ROOT / "work/models/scGPT_whole_human"
    vocab = json.load(open(model_dir / "vocab.json", encoding="utf-8"))
    mouse_to_human = {
        m: v["symbol"] for m, v in mapping.items() if v["symbol"] in vocab
    }
    cells, meta = build_cells(counts, pheno, vocab, mouse_to_human, max_length=1200, n_bins=51)
    meta.to_csv(OUT / f"scgpt_{policy}_sequence_metadata.csv", index=False)
    args = json.load(open(model_dir / "args.json", encoding="utf-8"))
    model = instantiate_model(vocab, args)
    pad = int(vocab[args["pad_token"]])
    pad_value = float(args["pad_value"])
    order = np.argsort([len(x[0]) for x in cells], kind="stable")
    inv = np.empty_like(order)
    inv[order] = np.arange(len(order))
    embs = []
    started = time.time()
    with torch.inference_mode():
        for start in range(0, len(order), 16):
            idx = order[start : start + 16]
            batch = [cells[i] for i in idx]
            width = max(len(x[0]) for x in batch)
            ids = torch.full((len(batch), width), pad, dtype=torch.long)
            vals = torch.full((len(batch), width), pad_value, dtype=torch.float32)
            for j, (g, v) in enumerate(batch):
                ids[j, : len(g)] = torch.tensor(g)
                vals[j, : len(v)] = torch.tensor(v)
            h = model._encode(ids, vals, src_key_padding_mask=ids.eq(pad))
            embs.append(h[:, 0, :].numpy().astype(np.float32))
            if start == 0 or (start // 16 + 1) % 10 == 0:
                print("scGPT", policy, start, len(order), round(time.time() - started, 1), flush=True)
    np.save(EMB / f"scgpt_{policy}.npy", np.vstack(embs)[inv])
    del model


def evaluate(model, policy):
    x = np.load(EMB / f"{model}_{policy}.npy")
    pheno = pd.read_csv(OUT / "_phenotype.csv")
    y = pheno["binary_label"].astype(str).to_numpy()
    rows, preds = [], []
    for seed in range(10):
        for clf_name, clf in [
            (
                "logreg_balanced",
                make_pipeline(
                    StandardScaler(),
                    LogisticRegression(C=1.0, max_iter=5000, class_weight="balanced"),
                ),
            ),
            (
                "knn5_cosine",
                make_pipeline(
                    Normalizer(norm="l2"),
                    KNeighborsClassifier(n_neighbors=5, metric="cosine", weights="distance"),
                ),
            ),
        ]:
            pred = np.empty(len(y), dtype=object)
            for tr, te in StratifiedKFold(
                5, shuffle=True, random_state=seed
            ).split(x, y):
                clf.fit(x[tr], y[tr])
                pred[te] = clf.predict(x[te])
            rows.append(
                {
                    "model": model,
                    "policy": policy,
                    "classifier": clf_name,
                    "seed": seed,
                    "n": len(y),
                    "accuracy": accuracy_score(y, pred),
                    "balanced_accuracy": balanced_accuracy_score(y, pred),
                    "macro_f1": f1_score(y, pred, average="macro"),
                }
            )
            if seed == 0:
                preds.append(
                    pd.DataFrame(
                        {
                            "model": model,
                            "policy": policy,
                            "classifier": clf_name,
                            "cell": pheno.cell,
                            "true_label": y,
                            "predicted_label": pred,
                            "correct": pred == y,
                        }
                    )
                )
    return rows, preds


def main():
    torch.set_num_threads(min(8, torch.get_num_threads()))
    counts, pheno = load_inputs()
    pheno["binary_label"] = np.where(
        pheno.GroupID.astype(str).str.startswith("HC"), "Hair_cell", "Non_hair"
    )
    pheno.to_csv(OUT / "_phenotype.csv", index=False)
    mapping = pd.read_csv(WP1 / "wp1_ncbi_mapping_by_gene.tsv", sep="\t", dtype=str, keep_default_na=False)
    hcop = pd.read_csv(WP1 / "wp1_hcop_mapping_by_gene.tsv", sep="\t", dtype=str, keep_default_na=False)
    mapping = mapping.merge(
        hcop[["mouse_symbol", "hcop_state", "hcop_human_ensembles", "hcop_human_symbols"]],
        on="mouse_symbol",
        how="left",
    )
    biotypes = parse_biotypes()
    gf_token = pickle.load(open(DATA / "Geneformer_gc104M_token_dictionary.pkl", "rb"))
    gf_vocab = {k for k in gf_token if str(k).startswith("ENSG")}
    sc_vocab = json.load(open(ROOT / "work/models/scGPT_whole_human/vocab.json", encoding="utf-8"))
    hcop_best = parse_hcop_best()
    mappings = mapping_sets(counts, mapping, hcop_best, biotypes, gf_vocab, sc_vocab)

    policies = ["ncbi_single", "gorth_single", "hcop_single", "hcop_primary_supported"]
    for model in ["geneformer", "scgpt"]:
        for name in mappings["nulls"]:
            if name.startswith(model + "_"):
                policies.append(name)
    # Policy set is model-specific for matched nulls.
    jobs = [(m, p) for m in ["geneformer", "scgpt"] for p in policies if not ("_ncbi_" in p and not p.startswith(m + "_"))]
    for model, policy in jobs:
        mapping_used = mappings["nulls"][policy] if policy in mappings["nulls"] else mappings[policy]
        if (EMB / f"{model}_{policy}.npy").exists():
            continue
        print("embedding", model, policy, len(mapping_used), flush=True)
        if model == "geneformer":
            gf_embeddings(counts, pheno, mapping_used, policy)
        else:
            sc_embeddings(counts, pheno, mapping_used, policy)

    all_rows, all_preds = [], []
    for model, policy in jobs:
        print("evaluate", model, policy, flush=True)
        rows, preds = evaluate(model, policy)
        all_rows.extend(rows)
        all_preds.extend(preds)
    metrics = pd.DataFrame(all_rows)
    preds = pd.concat(all_preds, ignore_index=True)
    metrics.to_csv(OUT / "controlled_intervention_metrics_by_seed.csv", index=False)
    preds.to_csv(OUT / "controlled_intervention_predictions_seed0.csv.gz", index=False)
    summary = (
        metrics.groupby(["model", "policy", "classifier"])
        .agg(
            n_seeds=("seed", "nunique"),
            balanced_accuracy_mean=("balanced_accuracy", "mean"),
            balanced_accuracy_sd=("balanced_accuracy", "std"),
            balanced_accuracy_min=("balanced_accuracy", "min"),
            balanced_accuracy_max=("balanced_accuracy", "max"),
            macro_f1_mean=("macro_f1", "mean"),
        )
        .reset_index()
    )
    summary.to_csv(OUT / "controlled_intervention_summary.csv", index=False)
    # Paired seed-level deltas relative to NCBI under the same fixed model/cells/splits.
    comps = []
    for (model, clf), part in metrics.groupby(["model", "classifier"]):
        base = part[part.policy == "ncbi_single"].set_index("seed")
        for policy, p in part.groupby("policy"):
            if policy == "ncbi_single":
                continue
            cur = p.set_index("seed")
            delta = cur.balanced_accuracy - base.balanced_accuracy
            comps.append(
                {
                    "model": model,
                    "classifier": clf,
                    "policy": policy,
                    "n_paired_seeds": len(delta),
                    "delta_mean": delta.mean(),
                    "delta_sd": delta.std(ddof=1),
                    "delta_min": delta.min(),
                    "delta_max": delta.max(),
                }
            )
    pd.DataFrame(comps).to_csv(OUT / "controlled_intervention_paired_seed_deltas.csv", index=False)
    meta = {
        "design": "Fixed model weights, fixed GSE71982 cells and labels, ten paired repeated stratified 5-fold splits",
        "models": {"Geneformer-V2-104M": 4096, "scGPT whole-human": 1200},
        "target_labels": pheno.binary_label.value_counts().to_dict(),
        "policies": jobs,
        "hcop_primary_rule": "maximum number of HCOP supporting resources; deterministic Ensembl/symbol lexical tie-break",
        "matched_nulls": "NCBI single mapping with model-specific gene drops/token subsets greedily matched for mean expression, log gene length and mouse gene biotype",
        "claim_boundary": "causal for model input under fixed weights, not a causal pretraining or architecture experiment",
    }
    (OUT / "metadata.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")
    print(summary.to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
