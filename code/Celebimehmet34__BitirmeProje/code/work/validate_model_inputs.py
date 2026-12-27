"""Validate the pilot's model inputs against upstream references on a few cells."""

import importlib.util
import io
import json
import os
import pickle
from pathlib import Path
import re
import sys
import types
from urllib.parse import urlencode
from urllib.request import urljoin
import urllib.request

ROOT = Path(__file__).resolve().parents[1]
WORK = ROOT / "work"
sys.path[:0] = [
    str(WORK / "gpu_deps"),
    str(WORK / "pilot_deps"),
    str(WORK / "scfoundation_deps"),
]

import anndata as ad
import h5py
import numpy as np
import pandas as pd


class RangeReader(io.RawIOBase):
    """Read selected HDF5 byte ranges without downloading the full remote file."""

    def __init__(self, url, size, block_size=1024 * 1024):
        self.url = url
        self.size = size
        self.block_size = block_size
        self.position = 0
        self.cache = {}

    def readable(self):
        return True

    def seekable(self):
        return True

    def tell(self):
        return self.position

    def seek(self, offset, whence=io.SEEK_SET):
        if whence == io.SEEK_SET:
            self.position = offset
        elif whence == io.SEEK_CUR:
            self.position += offset
        elif whence == io.SEEK_END:
            self.position = self.size + offset
        else:
            raise ValueError("Unknown seek mode")
        if not 0 <= self.position <= self.size:
            raise ValueError("Seek outside remote file")
        return self.position

    def readinto(self, buffer):
        requested = min(len(buffer), self.size - self.position)
        start = self.position
        end = start + requested
        written = 0
        while start < end:
            block_id = start // self.block_size
            block_start = block_id * self.block_size
            if block_id not in self.cache:
                block_end = min(block_start + self.block_size, self.size) - 1
                request = urllib.request.Request(
                    self.url,
                    headers={"Range": f"bytes={block_start}-{block_end}"},
                )
                with urllib.request.urlopen(request, timeout=60) as response:
                    if response.status != 206:
                        raise RuntimeError(f"Expected HTTP 206, got {response.status}")
                    self.cache[block_id] = response.read()
            chunk = self.cache[block_id]
            offset = start - block_start
            count = min(end - start, len(chunk) - offset)
            if count <= 0:
                raise IOError("Empty or incomplete range response")
            buffer[written : written + count] = chunk[offset : offset + count]
            start += count
            written += count
        self.position += written
        return written


def compare_geneformer(adata):
    model_root = WORK / "geneformer_v2_104m"
    geneformer_root = model_root / "geneformer"

    # Load the checked-in official tokenizer module with light dependency stubs;
    # its h5ad tokenizer implementation and dictionaries remain unmodified.
    scanpy = types.ModuleType("scanpy")
    scanpy.read_h5ad = ad.read_h5ad
    scanpy.AnnData = ad.AnnData
    scanpy.concat = ad.concat
    sys.modules.setdefault("scanpy", scanpy)
    datasets = types.ModuleType("datasets")
    datasets.Dataset = type("Dataset", (), {})
    sys.modules.setdefault("datasets", datasets)
    sys.modules.setdefault("loompy", types.ModuleType("loompy"))
    pkg = types.ModuleType("geneformer")
    pkg.__path__ = [str(geneformer_root)]
    pkg.GENE_MEDIAN_FILE = geneformer_root / "gene_median_dictionary_gc104M.pkl"
    pkg.TOKEN_DICTIONARY_FILE = geneformer_root / "token_dictionary_gc104M.pkl"
    pkg.ENSEMBL_MAPPING_FILE = geneformer_root / "ensembl_mapping_dict_gc104M.pkl"
    sys.modules["geneformer"] = pkg
    spec = importlib.util.spec_from_file_location(
        "geneformer.tokenizer", geneformer_root / "tokenizer.py"
    )
    official = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = official
    spec.loader.exec_module(official)
    upstream_sum_ids = official.sum_ensembl_ids

    def pandas_compatible_sum_ids(*args, **kwargs):
        result = upstream_sum_ids(*args, **kwargs)
        if "ensembl_id_collapsed" in result.var:
            result.var["ensembl_id_collapsed"] = result.var[
                "ensembl_id_collapsed"
            ].astype(object)
            # pandas 3 treats integer-array Series[...] as label lookup; older
            # pandas used positional lookup. A zero-based var index restores
            # the older behavior while preserving the matrix column order.
            result.var.index = pd.RangeIndex(len(result.var))
        return result

    # The V2 tokenizer indexes this series by NumPy integer positions. Convert
    # pandas' categorical result to object without changing any gene IDs.
    official.sum_ensembl_ids = pandas_compatible_sum_ids

    temp_path = WORK / "geneformer_official_tokenizer_check.h5ad"
    official_input = adata.copy()
    # AnnData serializes categorical Ensembl IDs; pandas 3's categorical series
    # rejects the NumPy positional indexing used by the official tokenizer.
    official_input.var["ensembl_id"] = official_input.var["ensembl_id"].astype(object)
    official_input.write_h5ad(temp_path)
    tokenizer = official.TranscriptomeTokenizer(
        nproc=1,
        model_input_size=4096,
        special_token=True,
        collapse_gene_ids=True,
        use_h5ad_index=False,
        model_version="V2",
        gene_median_file=geneformer_root / "gene_median_dictionary_gc104M.pkl",
        token_dictionary_file=geneformer_root / "token_dictionary_gc104M.pkl",
        gene_mapping_file=geneformer_root / "ensembl_mapping_dict_gc104M.pkl",
    )
    official_tokens, _, _ = tokenizer.tokenize_anndata(temp_path)

    spec_runner = importlib.util.spec_from_file_location(
        "geneformer_runner", WORK / "run_geneformer_local.py"
    )
    runner = importlib.util.module_from_spec(spec_runner)
    spec_runner.loader.exec_module(runner)
    local_tokens, stats = runner.prepare_tokens(adata, geneformer_root)
    matches = [
        np.array_equal(np.asarray(a, dtype=np.int64), b[1:-1])
        for a, b in zip(official_tokens, local_tokens)
    ]
    temp_path.unlink(missing_ok=True)
    mapping = pickle.load((geneformer_root / "ensembl_mapping_dict_gc104M.pkl").open("rb"))
    token_dict = pickle.load((geneformer_root / "token_dictionary_gc104M.pkl").open("rb"))
    median_dict = pickle.load((geneformer_root / "gene_median_dictionary_gc104M.pkl").open("rb"))
    source_ids = adata.var["ensembl_id"].tolist()
    canonical_ids = [mapping.get(gene) if isinstance(gene, str) else None for gene in source_ids]
    mapped_to_model = np.asarray(
        [gene in token_dict and gene in median_dict for gene in canonical_ids], dtype=bool
    )
    count_matrix = adata.X.tocsr()
    per_gene_counts = np.asarray(count_matrix.sum(axis=0)).ravel()
    return {
        "official_tokenizer_module": str(geneformer_root / "tokenizer.py"),
        "cells_compared": len(matches),
        "all_gene_token_sequences_match": all(matches),
        "matching_cells": int(sum(matches)),
        "gene_count_fraction_mapped_to_model": round(float(mapped_to_model.mean()), 4),
        "raw_count_fraction_mapped_to_model": round(
            float(per_gene_counts[mapped_to_model].sum() / per_gene_counts.sum()), 4
        ),
        "local_stats": stats,
    }


def get_official_google_drive_range_url(file_id):
    """Resolve the official Drive large-file warning and return its byte-range URL."""
    landing = f"https://drive.google.com/uc?export=download&id={file_id}"
    request = urllib.request.Request(landing, headers={"Range": "bytes=0-7"})
    with urllib.request.urlopen(request, timeout=60) as response:
        html = response.read().decode("utf-8", "replace")
        final_url = response.geturl()
        content_type = response.headers.get("Content-Type", "")
    if "text/html" not in content_type:
        raise RuntimeError("Expected the official Google Drive confirmation page")
    action_match = re.search(r'<form[^>]+action="([^"]+)"', html)
    if not action_match:
        raise RuntimeError("Could not find the Google Drive large-file form")
    fields = {
        key: value
        for key, value in re.findall(
            r'<input[^>]+name="([^"]+)"[^>]+value="([^"]*)"', html
        )
    }
    if not {"id", "export", "confirm", "uuid"} <= fields.keys():
        raise RuntimeError("Google Drive confirmation form fields are incomplete")
    direct = urljoin(final_url, action_match.group(1)) + "?" + urlencode(fields)
    request = urllib.request.Request(direct, headers={"Range": "bytes=0-7"})
    with urllib.request.urlopen(request, timeout=60) as response:
        if response.status != 206 or response.read(8) != b"\x89HDF\r\n\x1a\n":
            raise RuntimeError("Official Panglao link did not return an HDF5 byte range")
        match = re.fullmatch(r"bytes 0-7/(\d+)", response.headers.get("Content-Range", ""))
        if not match:
            raise RuntimeError("Could not read the official Panglao file size")
        return direct, int(match.group(1))


def main():
    pilot = ad.read_h5ad(ROOT / "data" / "kang_pilot_500.h5ad").copy()
    checks = {"cells_checked": pilot.n_obs}

    # Check fixed 19,264 gene alignment and numeric transformation against the
    # authors' own scFoundation helper and get_embedding.py formulas.
    scfoundation_model = WORK / "scFoundation_source" / "model"
    sf_genes = pd.read_csv(
        scfoundation_model / "OS_scRNA_gene_index.19264.tsv", sep="\t"
    )["gene_name"].tolist()
    sf_index = pd.Index(sf_genes)
    sf_pos = sf_index.get_indexer(pilot.var_names)
    sf_keep = sf_pos >= 0
    source = pilot.X.toarray() if hasattr(pilot.X, "toarray") else np.asarray(pilot.X)
    sf_aligned = np.zeros((pilot.n_obs, len(sf_genes)), dtype=np.float32)
    sf_aligned[:, sf_pos[sf_keep]] = source[:, sf_keep]
    sf_sums = sf_aligned.sum(axis=1)
    sf_norm_ours = np.log1p(sf_aligned / sf_sums[:, None] * 10000)
    all_gene_sums = np.asarray(source.sum(axis=1)).ravel()
    panel_fractions = sf_sums / all_gene_sums
    original_cwd = Path.cwd()
    original_argv = sys.argv[:]
    original_scanpy = sys.modules.get("scanpy")
    scanpy = types.ModuleType("scanpy")
    scanpy.read_h5ad = ad.read_h5ad
    scanpy.AnnData = ad.AnnData
    sys.modules["scanpy"] = scanpy
    sys.path.insert(0, str(scfoundation_model))
    try:
        os.chdir(scfoundation_model)
        sys.argv = ["get_embedding.py"]
        spec = importlib.util.spec_from_file_location(
            "scfoundation_official_get_embedding", scfoundation_model / "get_embedding.py"
        )
        official_sf = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(official_sf)
        input_df = pd.DataFrame(source, index=pilot.obs_names, columns=pilot.var_names)
        official_df, _, _ = official_sf.main_gene_selection(input_df, sf_genes)
        official_aligned = official_df.to_numpy(dtype=np.float32)
    finally:
        os.chdir(original_cwd)
        sys.argv = original_argv
        sys.path.remove(str(scfoundation_model))
        if original_scanpy is None:
            del sys.modules["scanpy"]
        else:
            sys.modules["scanpy"] = original_scanpy
    checks["scFoundation"] = {
        "gene_list_length": len(sf_genes),
        "unique_gene_names": len(set(sf_genes)),
        "matched_genes": int(sf_keep.sum()),
        "aligned_matrix_matches_official_helper": bool(np.array_equal(sf_aligned, official_aligned)),
        "source_raw_count_totals_match_obs_n_counts": bool(
            np.allclose(all_gene_sums, np.asarray(pilot.obs["n_counts"]), rtol=0, atol=1e-4)
        ),
        "normalization_matches_official_singlecell_formula": bool(
            np.allclose(
                sf_norm_ours,
                np.log1p(official_aligned / official_aligned.sum(axis=1, keepdims=True) * 10000),
                rtol=1e-6,
                atol=1e-7,
            )
        ),
        "official_normalization_denominator": "sum of counts after alignment to the fixed 19,264-gene panel",
        "panel_fraction_of_full_raw_counts_min_median_max": [
            round(float(np.min(panel_fractions)), 4),
            round(float(np.median(panel_fractions)), 4),
            round(float(np.max(panel_fractions)), 4),
        ],
        "log1p_normalization_finite": bool(np.isfinite(sf_norm_ours).all()),
        "selected_resolution": "t4, as in get_embedding.py",
        "checkpoint_byte_count_matches_official_shared_file": (WORK / "scFoundation_source" / "model" / "models" / "models.ckpt").stat().st_size == 1432587886,
    }

    # Cross-check the saved embeddings against the authors' unmodified CLI path
    # on the first ten cells. That CLI uses --demo to select ten records.
    model_file = scfoundation_model / "get_embedding.py"
    check_dir = WORK / "scfoundation_official_check"
    check_dir.mkdir(exist_ok=True)
    original_cwd = Path.cwd()
    original_argv = sys.argv[:]
    original_scanpy = sys.modules.get("scanpy")
    scanpy_stub = types.ModuleType("scanpy")
    scanpy_stub.read_h5ad = ad.read_h5ad
    scanpy_stub.AnnData = ad.AnnData
    sys.modules["scanpy"] = scanpy_stub
    try:
        os.chdir(scfoundation_model)
        sys.argv = [str(model_file)]
        spec = importlib.util.spec_from_file_location(
            "scfoundation_official_cli_check", model_file
        )
        official_cli = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(official_cli)
        official_cli.args.task_name = "upstream_check"
        official_cli.args.input_type = "singlecell"
        official_cli.args.output_type = "cell"
        official_cli.args.pool_type = "all"
        official_cli.args.tgthighres = "t4"
        official_cli.args.data_path = str(ROOT / "data" / "kang_pilot_500.h5ad")
        official_cli.args.save_path = str(check_dir) + os.sep
        official_cli.args.pre_normalized = "F"
        official_cli.args.version = "ce"
        official_cli.args.ckpt_name = "01B-resolution"
        official_cli.args.demo = True
        official_cli.main()
        official_output = check_dir / "upstream_check_01B-resolution_singlecell_cell_embedding_t4_resolution.npy"
        upstream_embs = np.load(official_output)
    finally:
        os.chdir(original_cwd)
        sys.argv = original_argv
        if original_scanpy is None:
            del sys.modules["scanpy"]
        else:
            sys.modules["scanpy"] = original_scanpy
    saved_sf = ad.read_h5ad(WORK / "scfoundation_local_500_embeddings.h5ad")
    sf_abs_diff = np.abs(upstream_embs - np.asarray(saved_sf.X[: len(upstream_embs)]))
    checks["scFoundation"]["official_cli_first_10_embeddings_match"] = bool(
        np.allclose(upstream_embs, saved_sf.X[: len(upstream_embs)], rtol=1e-4, atol=1e-4)
    )
    checks["scFoundation"]["official_cli_first_10_max_abs_difference"] = float(sf_abs_diff.max())

    # Read just the var index of the public Panglao H5AD using HTTP byte ranges.
    # The 12 GB matrix itself is never downloaded.
    panglao_url, panglao_size = get_official_google_drive_range_url(
        "1fNZbKx6LPeoS0hbVYJFI8jlDlNctZxlU"
    )
    remote = RangeReader(panglao_url, panglao_size)
    with h5py.File(remote, "r") as h5:
        panglao_genes = h5["var"][h5["var"].attrs["_index"]][:].astype(str)
    reusability = ad.read_h5ad(
        WORK / "scBERT_assets" / "Neurips_scbert_300.h5ad", backed="r"
    )
    reused_genes = reusability.var_names.astype(str).to_numpy()
    reusability.file.close()
    bert_pos = pd.Index(panglao_genes).get_indexer(pilot.var_names.astype(str))
    bert_keep = bert_pos >= 0
    bert_aligned = np.zeros((pilot.n_obs, len(panglao_genes)), dtype=np.float32)
    bert_aligned[:, bert_pos[bert_keep]] = source[:, bert_keep]
    bert_sums = bert_aligned.sum(axis=1, keepdims=True)
    bert_log2 = np.log1p(bert_aligned / bert_sums * 10000) / np.log(2)
    bert_bins = np.minimum(bert_log2, 5).astype(np.int64)
    import torch

    bert_checkpoint = torch.load(
        WORK / "scBERT_assets" / "panglao_pretrain.pth",
        map_location="cpu",
        weights_only=True,
    )
    bert_gene2vec = np.load(WORK / "scBERT_assets" / "gene2vec_16906.npy")
    bert_position_weights = bert_checkpoint["model_state_dict"]["pos_emb.emb.weight"].numpy()
    checks["scBERT"] = {
        "official_google_drive_file_bytes": panglao_size,
        "official_panglao_gene_count": len(panglao_genes),
        "pilot_reference_gene_count": len(reused_genes),
        "gene_order_matches_official_panglao": bool(np.array_equal(panglao_genes, reused_genes)),
        "matched_input_genes": int(np.isin(pilot.var_names.astype(str), panglao_genes).sum()),
        "aligned_matrix_shape": list(bert_aligned.shape),
        "normalization_finite": bool(np.isfinite(bert_log2).all()),
        "integer_bins_between_zero_and_five": bool(bert_bins.min() >= 0 and bert_bins.max() <= 5),
        "normalization_rule": "normalize_total(10000), log1p base 2, clip above 5, integer bins",
        "gene2vec_shape": list(bert_gene2vec.shape),
        "gene2vec_matches_checkpoint_position_weights": bool(
            bert_gene2vec.shape == (16906, 200)
            and np.array_equal(bert_position_weights[:-1], bert_gene2vec)
            and np.count_nonzero(bert_position_weights[-1]) == 0
        ),
        "checkpoint_byte_count_matches_official_share_size": (
            WORK / "scBERT_assets" / "panglao_pretrain.pth"
        ).stat().st_size == 87631538,
        "pooling_note": "Current pilot mean-pools all gene encodings; scBERT's upstream predict.py uses a fine-tuned classifier head rather than exporting a pooled cell vector.",
    }
    checks["Geneformer"] = compare_geneformer(pilot)

    # scGPT uses the official cell_emb.embed_data path. Confirm the local pilot
    # carries raw integer counts and that all tested genes are in its vocabulary.
    vocab_path = WORK / "scGPT_human" / "vocab.json"
    import json as json_module

    vocab = json_module.loads(vocab_path.read_text(encoding="utf-8"))
    raw = pilot.X.data if hasattr(pilot.X, "data") else np.asarray(pilot.X).ravel()
    pilot_csr = pilot.X.tocsr()
    checks["scGPT"] = {
        "vocabulary_genes_matched": int(sum(str(g) in vocab for g in pilot.var_names)),
        "source_counts_are_nonnegative_integers": bool(
            np.all(raw >= 0) and np.allclose(raw, np.floor(raw))
        ),
        "inference_path": "official scgpt.tasks.cell_emb.embed_data; CLS embedding and official binning",
        "cells_over_1200_nonzero_genes_randomly_sampled_by_official_collator": int(
            (np.diff(pilot_csr.indptr) > 1199).sum()
        ),
    }

    out = WORK / "model_input_validation.json"
    out.write_text(json.dumps(checks, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(checks, indent=2, ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()
