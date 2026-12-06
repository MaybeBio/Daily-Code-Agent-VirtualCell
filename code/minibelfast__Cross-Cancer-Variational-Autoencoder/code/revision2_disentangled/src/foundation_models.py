"""Official scGPT/Geneformer embedding utilities with shared gene mapping."""
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

BASE = Path("/mnt/data3/STrnaseq/script/SCbatch/revision2_disentangled")


def shared_mapping(var_names):
    info = pd.read_csv(BASE / "models" / "scgpt_continual" / "gene_info.csv")
    scgpt_vocab = json.loads((BASE / "models" / "scgpt_continual" / "vocab.json").read_text())
    import pickle
    gf = pickle.load((BASE / "models" / "geneformer_repo" / "geneformer" /
                      "token_dictionary_gc104M.pkl").open("rb"))
    info = info[info.feature_id.isin(gf) & info.feature_name.isin(scgpt_vocab)].drop_duplicates("feature_id")
    info = info.sort_values("feature_id").reset_index(drop=True)
    if len(info) < len(var_names):
        raise ValueError(f"Only {len(info)} shared genes for {len(var_names)} simulated genes")
    info = info.iloc[:len(var_names)].copy()
    info.insert(0, "simulated_gene", list(var_names))
    info["scgpt_token"] = info.feature_name.map(scgpt_vocab)
    info["geneformer_token"] = info.feature_id.map(gf)
    out = BASE / "models" / "simulated_gene_mapping.csv"
    info.to_csv(out, index=False)
    return info


def real_gene_mapping(var_names):
    """Map real gene symbols to exact shared Ensembl/scGPT/Geneformer identifiers."""
    info = pd.read_csv(BASE / "models" / "scgpt_continual" / "gene_info.csv")
    scgpt_vocab = json.loads((BASE / "models" / "scgpt_continual" / "vocab.json").read_text())
    import pickle
    gf = pickle.load((BASE / "models" / "geneformer_repo" / "geneformer" /
                      "token_dictionary_gc104M.pkl").open("rb"))
    available = set(map(str, var_names))
    info = info[info.feature_name.isin(available) & info.feature_id.isin(gf) &
                info.feature_name.isin(scgpt_vocab)].drop_duplicates("feature_name")
    matched = [gene for gene in map(str, var_names) if gene in set(info.feature_name)]
    info = info.set_index("feature_name").loc[matched].reset_index()
    info.insert(0, "input_gene", matched)
    info["scgpt_token"] = info.feature_name.map(scgpt_vocab)
    info["geneformer_token"] = info.feature_id.map(gf)
    info.to_csv(BASE / "models" / "real_gene_mapping.csv", index=False)
    summary = {"mapping": "exact real gene-symbol match", "n_input_genes": len(var_names),
               "n_matched_genes": len(matched), "n_excluded_genes": len(var_names) - len(matched),
               "excluded_genes": sorted(available - set(matched))}
    (BASE / "models" / "real_gene_mapping_summary.json").write_text(json.dumps(summary, indent=2))
    print(f"REAL_GENE_MAPPING {len(matched)}/{len(var_names)} exact shared matches", flush=True)
    return info


def prepare_adata(a):
    if all(re.fullmatch(r"Gene_\d+", str(gene)) for gene in a.var_names):
        mapping = shared_mapping(a.var_names)
        work = a.copy()
    else:
        mapping = real_gene_mapping(a.var_names)
        work = a[:, mapping.input_gene.tolist()].copy()
    work.var["ensembl_id"] = mapping.feature_id.values
    work.var["feature_name"] = mapping.feature_name.values
    work.obs["n_counts"] = np.asarray(work.layers["counts"].sum(axis=1)).ravel()
    return work


def scgpt_embedding(a, batch_size=64):
    import scgpt as scg
    work = prepare_adata(a)
    model_dir = BASE / "models" / "scgpt_continual"
    embedded = scg.tasks.embed_data(work, model_dir, gene_col="feature_name", batch_size=batch_size)
    return np.asarray(embedded.obsm["X_scGPT"])


def geneformer_embedding(a, output_dir, forward_batch_size=32):
    from geneformer import EmbExtractor, TranscriptomeTokenizer
    work = prepare_adata(a)
    work.X = work.layers["counts"].copy()
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    input_path = output_dir / "input.h5ad"
    work.write_h5ad(input_path)
    tokenizer = TranscriptomeTokenizer(nproc=1, model_version="V2")
    tokenizer.tokenize_data(output_dir, output_dir, "input", file_format="h5ad")
    embex = EmbExtractor(model_type="Pretrained", emb_mode="cls", max_ncells=None,
                         emb_layer=-1, forward_batch_size=forward_batch_size, nproc=1)
    result = embex.extract_embs(BASE / "models" / "geneformer_v2_104m",
                                output_dir / "input.dataset", output_dir, "embedding",
                                output_torch_embs=True)
    if isinstance(result, tuple):
        return result[1].detach().cpu().numpy()
    return np.asarray(result)


if __name__ == "__main__":
    import scanpy as sc
    a = sc.read_h5ad(BASE / "original_figure2_grid" / "data" / "organs_3_fc_1.2_rep_0.h5ad")[:32].copy()
    z1 = scgpt_embedding(a, batch_size=16)
    print("SCGPT_PASS", z1.shape, np.isfinite(z1).all(), np.std(z1))
    z2 = geneformer_embedding(a, BASE / "tests" / "geneformer_forward", forward_batch_size=16)
    print("GENEFORMER_PASS", z2.shape, np.isfinite(z2).all(), np.std(z2))
