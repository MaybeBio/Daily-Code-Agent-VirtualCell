#!/usr/bin/env python3
"""Extract one model's embeddings for one row-contiguous raw-count H5AD shard."""

from __future__ import annotations

import argparse
import json
import pickle
import sys
import tempfile
import hashlib
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from pipeline_lib import cuda_amp_policy


def symbols(data: ad.AnnData, uppercase: bool = False) -> np.ndarray:
    if "gene_symbol" in data.var:
        values = data.var["gene_symbol"].astype("string").fillna("").astype(str).to_numpy()
    else:
        values = data.var_names.astype(str).to_numpy()
    return np.char.upper(values.astype(str)) if uppercase else values


def align(data: ad.AnnData, target_genes: list[str], uppercase: bool = False, dtype=np.float32):
    source = symbols(data, uppercase=uppercase)
    targets = [gene.upper() for gene in target_genes] if uppercase else target_genes
    target_index = {gene: index for index, gene in enumerate(targets)}
    source_columns, target_columns = [], []
    for source_index, symbol in enumerate(source):
        target = target_index.get(str(symbol))
        if target is not None:
            source_columns.append(source_index)
            target_columns.append(target)
    mapping = sparse.csr_matrix(
        (np.ones(len(source_columns), dtype=dtype), (source_columns, target_columns)),
        shape=(data.n_vars, len(targets)),
    )
    matrix = (sparse.csr_matrix(data.X, dtype=dtype) @ mapping).tocsr()
    stats = {
        "matched_source_columns": len(source_columns),
        "matched_unique_target_genes": len(set(target_columns)),
        "target_genes": len(targets),
    }
    return matrix, stats


def scimilarity(args, data):
    sys.path.insert(0, str(args.source))
    from scimilarity import CellEmbedding

    wrapper = CellEmbedding(str(args.model_root / "checkpoints/model_v1.1"), use_gpu=True)
    matrix, stats = align(data, list(wrapper.gene_order))
    totals = np.asarray(matrix.sum(axis=1)).ravel()
    if np.any(totals <= 0):
        raise RuntimeError("SCimilarity alignment produced empty cells")
    matrix = (sparse.diags(1e4 / totals) @ matrix).tocsr()
    matrix.data = np.log1p(matrix.data)
    output = wrapper.get_embeddings(matrix, buffer_size=args.batch_size).astype(np.float32)
    return output, stats | {"normalization": "sum_10000_log1p", "checkpoint": "model_v1.1"}


def scgpt(args, data):
    from scgpt_arm import Encoder
    import torch

    encoder = Encoder(args.model_root, args.source, data)
    amp_dtype, precision, amp_enabled = cuda_amp_policy("cuda")
    parts = []
    with torch.inference_mode():
        for start in range(0, len(data), args.batch_size):
            rows = np.arange(start, min(start + args.batch_size, len(data)))
            with torch.autocast(device_type="cuda", dtype=amp_dtype, enabled=amp_enabled):
                embedded = encoder.encode(rows)
            parts.append(embedded.float().cpu().numpy())
    return np.concatenate(parts), encoder.audit | {"precision": precision}


def geneformer(args, data):
    sys.path.insert(0, str(args.source))
    from geneformer import EmbExtractor, TranscriptomeTokenizer

    with tempfile.TemporaryDirectory(prefix="geneformer_", dir=args.work_dir) as temporary:
        root = Path(temporary)
        input_dir = root / "input"
        output_dir = root / "output"
        input_dir.mkdir(); output_dir.mkdir()
        copy = data.copy()
        # Geneformer expects a non-colliding H5AD index and legacy string arrays.
        pd.options.future.infer_string = False
        copy.obs.index = pd.Index(np.asarray(copy.obs_names, dtype=object), name="_index", dtype=object)
        copy.var.index = pd.Index(np.asarray(copy.var_names, dtype=object), name=copy.var.index.name, dtype=object)
        for column in copy.var.columns:
            if isinstance(copy.var[column].dtype, pd.StringDtype):
                copy.var[column] = copy.var[column].astype(object)
        if hasattr(ad.settings, "allow_write_nullable_strings"):
            ad.settings.allow_write_nullable_strings = True
        copy.obs["n_counts"] = np.asarray(copy.X.sum(axis=1)).ravel().astype(np.int64)
        copy.obs["cell_id"] = np.asarray(copy.obs_names, dtype=object)
        copy.write_h5ad(input_dir / "shard.h5ad", compression="lzf")
        tokenizer = TranscriptomeTokenizer(
            custom_attr_name_dict={"cell_id": "cell_id"}, nproc=args.workers,
            chunk_size=512, model_input_size=4096, special_token=True,
            collapse_gene_ids=True, use_h5ad_index=False, model_version="V2",
        )
        tokenizer.tokenize_data(input_dir, output_dir, "shard", file_format="h5ad")
        extractor = EmbExtractor(
            model_type="Pretrained", num_classes=0, emb_mode="cls", max_ncells=None,
            emb_layer=-1, emb_label=["cell_id"], forward_batch_size=args.batch_size,
            nproc=args.workers, summary_stat=None, model_version="V2",
        )
        frame = extractor.extract_embs(
            args.model_root / "checkpoints/Geneformer-V2-104M",
            output_dir / "shard.dataset", output_dir, "embeddings",
        )
        frame["cell_id"] = frame["cell_id"].astype(str)
        frame = frame.set_index("cell_id").reindex(data.obs_names.astype(str))
        if frame.isna().any().any():
            raise RuntimeError("Geneformer output could not be restored to shard cell order")
        output = frame.to_numpy(dtype=np.float32)
    return output, {"max_length": 4096, "model_version": "V2", "embedding": "CLS_second_to_last"}


def scfoundation(args, data):
    import torch

    sys.path.insert(0, str(args.source))
    from load import gatherData, load_model_frommmf

    table = pd.read_csv(args.model_root / "checkpoints/OS_scRNA_gene_index.19264.tsv", sep="\t")
    matrix, stats = align(data, table["gene_name"].astype(str).tolist())
    totals = np.asarray(matrix.sum(axis=1)).ravel().astype(np.float32)
    if np.any(totals <= 0):
        raise RuntimeError("scFoundation alignment produced empty cells")
    matrix = (sparse.diags(1e4 / totals) @ matrix).tocsr()
    matrix.data = np.log1p(matrix.data)
    original_load = torch.load

    def compatible_load(*positional, **keywords):
        keywords["weights_only"] = False
        return original_load(*positional, **keywords)

    torch.load = compatible_load
    try:
        model, config = load_model_frommmf(args.model_root / "checkpoints/models.ckpt", "cell")
    finally:
        torch.load = original_load
    device = torch.device("cuda")
    model.to(device).eval()
    order = np.argsort(np.diff(matrix.indptr), kind="stable")
    output = np.empty((data.n_obs, int(config["encoder"]["hidden_dim"]) * 4), dtype=np.float32)
    amp_dtype, precision, amp_enabled = cuda_amp_policy(device)
    with torch.inference_mode():
        for start in range(0, data.n_obs, args.batch_size):
            rows = order[start:start + args.batch_size]
            values = torch.from_numpy(matrix[rows].toarray()).to(device=device, dtype=torch.float32)
            raw_totals = torch.from_numpy(totals[rows]).to(device=device, dtype=torch.float32)
            values = torch.cat([
                values, torch.full((len(rows), 1), 4.0, device=device),
                torch.log10(raw_totals)[:, None],
            ], dim=1)
            value_mask = values > 0
            value_mask[:, -2:] = True
            lengths = value_mask.sum(1)
            gathered, padding = gatherData(values, value_mask, config["pad_token_id"])
            gene_ids = torch.arange(values.shape[1], device=device).repeat(len(rows), 1)
            positions, _ = gatherData(gene_ids, value_mask, config["pad_token_id"])
            token_embeddings = model.token_emb(gathered.unsqueeze(2), output_weight=0)
            token_embeddings += model.pos_emb(positions)
            with torch.autocast(device_type="cuda", dtype=amp_dtype, enabled=amp_enabled):
                encoded = model.encoder(token_embeddings, padding)
            pooled = []
            for row, length in enumerate(lengths.tolist()):
                genes = encoded[row, :length - 2]
                pooled.append(torch.cat([
                    encoded[row, length - 1], encoded[row, length - 2],
                    genes.max(0).values, genes.mean(0),
                ]))
            output[rows] = torch.stack(pooled).float().cpu().numpy()
    return output, stats | {"normalization": "sum_10000_log1p", "pooling": "last2_max_mean",
                            "precision": precision}


def uce(args, data):
    import torch
    from torch import nn

    sys.path.insert(0, str(args.source))
    from model import TransformerModel

    checkpoints = args.model_root / "checkpoints"
    proteins = torch.load(
        checkpoints / "protein_embeddings/Homo_sapiens.GRCh38.gene_symbol_to_embedding_ESM2.pt",
        map_location="cpu", weights_only=False,
    )
    protein_genes = [str(gene).upper() for gene in proteins]
    protein_index = {gene: index for index, gene in enumerate(protein_genes)}
    with (checkpoints / "species_offsets.pkl").open("rb") as handle:
        human_offset = pickle.load(handle)["human"]
    chrom = pd.read_csv(checkpoints / "species_chrom.csv")
    chrom["gene_symbol"] = chrom["gene_symbol"].astype(str).str.upper()
    chrom["spec_chrom"] = pd.Categorical(chrom["species"].astype(str) + "_" + chrom["chromosome"].astype(str))
    human = chrom[chrom["species"].eq("human")].drop_duplicates("gene_symbol").set_index("gene_symbol")
    target_genes = sorted(set(symbols(data, uppercase=True)) & set(protein_index) & set(human.index))
    counts, stats = align(data, target_genes, uppercase=True)
    token_indices = np.asarray([protein_index[gene] + human_offset for gene in target_genes], dtype=np.int64)
    chrom_codes = human.loc[target_genes, "spec_chrom"].cat.codes.to_numpy(np.int64)
    starts = human.loc[target_genes, "start"].to_numpy(np.int64)

    def sentence(row_index: int):
        row = counts.getrow(row_index)
        weights = np.zeros(counts.shape[1], dtype=np.float64)
        weights[row.indices] = np.log1p(row.data)
        if weights.sum() <= 0:
            raise RuntimeError(f"UCE alignment produced empty cell {row_index}")
        weights /= weights.sum()
        row_seed = int.from_bytes(hashlib.sha256(str(data.obs_names[row_index]).encode()).digest()[:4], "little")
        rng = np.random.default_rng(row_seed)
        choice = rng.choice(len(weights), size=1024, p=weights, replace=True)
        choice = choice[np.argsort(chrom_codes[choice], kind="stable")]
        selected_chrom = chrom_codes[choice]
        values = np.full(1536, 3, dtype=np.int64)
        cursor = 1
        chromosome_order = np.unique(selected_chrom)
        rng.shuffle(chromosome_order)
        for chromosome in chromosome_order:
            values[cursor] = int(chromosome) + 143574
            cursor += 1
            positions = np.flatnonzero(selected_chrom == chromosome)
            ordered = choice[positions[np.argsort(starts[choice[positions]], kind="stable")]]
            values[cursor:cursor + len(ordered)] = token_indices[ordered]
            cursor += len(ordered)
            values[cursor] = 2
            cursor += 1
        values[cursor:] = 0
        mask = np.zeros(1536, dtype=np.float32)
        mask[:cursor] = 1
        return values, mask

    model = TransformerModel(
        token_dim=5120, d_model=1280, nhead=20, d_hid=5120,
        nlayers=33, dropout=0.05, output_dim=1280,
    )
    model.pe_embedding = nn.Embedding.from_pretrained(torch.empty((145469, 5120)), freeze=True)
    state = torch.load(checkpoints / "33layer_model.torch", map_location="cpu", weights_only=True)
    model.load_state_dict(state, strict=True)
    del state
    model.cuda().eval()
    output = np.empty((data.n_obs, 1280), dtype=np.float32)
    amp_dtype, precision, amp_enabled = cuda_amp_policy("cuda")
    with torch.inference_mode():
        for start in range(0, data.n_obs, args.batch_size):
            stop = min(start + args.batch_size, data.n_obs)
            pairs = [sentence(row) for row in range(start, stop)]
            max_length = max(int(mask.sum()) for _, mask in pairs)
            ids = torch.from_numpy(np.stack([values[:max_length] for values, _ in pairs])).cuda().T
            mask = torch.from_numpy(np.stack([mask[:max_length] for _, mask in pairs])).cuda()
            tokens = nn.functional.normalize(model.pe_embedding(ids).float(), dim=2)
            with torch.autocast(device_type="cuda", dtype=amp_dtype, enabled=amp_enabled):
                _, embedded = model(tokens, mask)
            output[start:stop] = embedded.float().cpu().numpy()
    return output, stats | {"sample_size": 1024, "seed_rule": "SHA256(cell_id) modulo 2**32",
                            "precision": precision}


def transcriptformer(args, data):
    sys.path.insert(0, str(args.source))
    from omegaconf import OmegaConf
    from transcriptformer.model.inference import run_inference

    checkpoint = args.model_root / "checkpoints/tf_sapiens"
    data.obs["assay"] = "unknown"
    data.obs["pipeline_cell_id"] = data.obs_names.astype(str).to_numpy()
    base = OmegaConf.create(json.loads((checkpoint / "config.json").read_text()))
    inference = OmegaConf.load(args.source / "transcriptformer/cli/conf/inference_config.yaml")
    config = OmegaConf.merge(base, inference)
    config.model.checkpoint_path = str(checkpoint)
    config.model.inference_config.load_checkpoint = str(checkpoint / "model_weights.pt")
    config.model.inference_config.data_files = []
    config.model.inference_config.output_keys = ["embeddings"]
    config.model.inference_config.obs_keys = ["all"]
    config.model.inference_config.batch_size = args.batch_size
    config.model.inference_config.device = "cuda"
    config.model.inference_config.num_gpus = 1
    _, precision, _ = cuda_amp_policy("cuda")
    config.model.inference_config.precision = precision
    config.model.inference_config.emb_type = "cell"
    import torch
    config.model.model_config.compile_block_mask = torch.cuda.get_device_capability()[0] >= 8
    config.model.data_config.aux_vocab_path = str(checkpoint / "vocabs")
    config.model.data_config.esm2_mappings_path = str(checkpoint / "vocabs")
    config.model.data_config.n_data_workers = args.workers
    config.model.data_config.use_raw = False
    config.model.data_config.remove_duplicate_genes = True
    embedded = run_inference(config, data_files=[data])
    if "pipeline_cell_id" not in embedded.obs:
        raise ValueError("TranscriptFormer discarded the explicit cell ID field")
    output_ids = pd.Index(embedded.obs["pipeline_cell_id"].astype(str))
    if not output_ids.is_unique or set(output_ids) != set(data.obs_names):
        raise ValueError("TranscriptFormer output IDs do not match input IDs")
    embedded.obs_names = output_ids
    embedded = embedded[data.obs_names]
    output = np.asarray(embedded.obsm["embeddings"], dtype=np.float32)
    return output, {"precision": precision, "assay_token": "unknown", "embedding": "cell"}


EXTRACTORS = {
    "scimilarity": scimilarity,
    "scgpt": scgpt,
    "geneformer": geneformer,
    "scfoundation": scfoundation,
    "uce": uce,
    "transcriptformer": transcriptformer,
}


def inference_eligibility(args, data):
    """Identify zero-count and zero-vocabulary cells before a model forward."""
    sys.path.insert(0, str(args.source))
    source = symbols(data)
    root = args.model_root / "checkpoints"
    if args.model == "scimilarity":
        genes = set((root / "model_v1.1/gene_order.tsv").read_text().splitlines())
    elif args.model == "scgpt":
        genes = set(json.loads((root / "whole-human/vocab.json").read_text()))
    elif args.model == "scfoundation":
        genes = set(pd.read_csv(root / "OS_scRNA_gene_index.19264.tsv", sep="\t").gene_name.astype(str))
    elif args.model == "geneformer":
        from geneformer import TranscriptomeTokenizer
        tokenizer = TranscriptomeTokenizer(nproc=1, model_version="V2", special_token=True,
                                            model_input_size=4096, collapse_gene_ids=True)
        source = data.var["ensembl_id"].astype(str).str.upper().to_numpy()
        genes = set(tokenizer.gene_mapping_dict) | set(tokenizer.gene_token_dict)
    elif args.model == "transcriptformer":
        import h5py
        with h5py.File(root / "tf_sapiens/vocabs/homo_sapiens_gene.h5") as handle:
            genes = set(handle["keys"].asstr()[:])
        source = np.array([s.split(".")[0] for s in data.var_names.astype(str)])
    else:
        import torch
        mapping = torch.load(root / "protein_embeddings/Homo_sapiens.GRCh38.gene_symbol_to_embedding_ESM2.pt",
                             map_location="cpu", weights_only=False)
        chrom = pd.read_csv(root / "species_chrom.csv")
        genes = set(str(key).upper() for key in mapping) & set(chrom.loc[chrom.species.eq("human"), "gene_symbol"].str.upper())
        source = symbols(data, uppercase=True)
    mapped = np.array([gene in genes for gene in source])
    matrix = sparse.csr_matrix(data.X)
    raw_nonempty = np.asarray(matrix.sum(1)).ravel() > 0
    supported = np.asarray(matrix[:, mapped].sum(1)).ravel() > 0
    status = np.where(~raw_nonempty, "unavailable_zero_counts", np.where(supported, "ok", "unavailable_no_model_genes"))
    return supported, status
