"""Tests for extract_background_genes.geneformer — the ORA background gene universe."""

import pickle

from datasets import Dataset

from extract_background_genes.geneformer import extract_background_genes


def _write_token_dict(path, mapping):
    with path.open("wb") as fh:
        pickle.dump(mapping, fh)
    return path


def test_extract_background_genes_excludes_special_tokens_and_dedupes(tmp_path):
    # token indices: 0=<pad>, 1=<mask>, 2=ENSG1, 3=ENSG2, 4=ENSG3 (never used)
    token_dict_path = _write_token_dict(
        tmp_path / "token_dict.pkl",
        {"<pad>": 0, "<mask>": 1, "ENSG1": 2, "ENSG2": 3, "ENSG3": 4},
    )
    dataset = Dataset.from_dict({"input_ids": [[0, 2, 3], [2, 2, 0]]})
    dataset_path = tmp_path / "tokens.dataset"
    dataset.save_to_disk(str(dataset_path))

    genes = extract_background_genes(dataset_path, token_dict_path)

    assert genes == ["ENSG1", "ENSG2"]  # ENSG3 never appears; <pad>/<mask> excluded
