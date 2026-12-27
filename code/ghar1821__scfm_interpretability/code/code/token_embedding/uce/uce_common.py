"""Pieces shared by token_embedding/uce/prepare.py and token_embedding/uce/get_token_embds.py.

UCE (snap-stanford/UCE) is not a pip package, only a folder of code. Every
script here therefore has to run with:
  - the UCE checkout on the import path (PYTHONPATH), and
  - the UCE checkout as the working directory, because UCE reads
    ./model_files/... relative to it, one file of it while being imported.
The PBS jobs and the tests set both. envs/uce/fetch_uce.sh makes the checkout.

Everything that touches UCE's data or model goes through UCE's own code:
AnndataProcessor (preprocessing), MultiDatasetSentences and
MultiDatasetSentenceCollator (building each cell's input), TransformerModel.
What is ours is only what UCE doesn't provide: a fixed random seed per cell, and
mapping each input position back to its gene.
"""

import argparse
import pickle
from pathlib import Path

import anndata as ad
import eval_data as uce_eval_data
import numpy as np
import torch

# Rows in UCE's token table: 143,574 genes (all species) + 1,895 chromosome
# tokens. Hard-coded in UCE's evaluate.run_eval; repeated here for the same uses.
N_UCE_TOKENS = 145469

MODEL_FILE_33_LAYERS = "33l_8ep_1024t_1280.torch"


# Subfolder of a dataset's prepared folder that UCE writes all its own files
# into, kept apart from our input .h5ad and prepare_params.json.
UCE_FILES_SUBDIR = "uce_files"


def build_uce_args(
    uce_dir: Path,
    prepared_dir: Path,
    dataset_name: str,
    nlayers: int = 33,
    model_file: str = MODEL_FILE_33_LAYERS,
) -> argparse.Namespace:
    """Build UCE's settings following its own eval_single_anndata.py.

    Unfortunately UCE does not exposes this as a function or variable we can infer
    from, so we have to duplicate it here.
    Refere to UCE's eval_single_anndata.py to learn more about
    what each of these parameters is for.

    prepared_dir is the folder for this dataset's prepared files, containing:
      <dataset_name>.h5ad    our input to UCE, written by prepare.py
      prepare_params.json    written last by prepare.py, once everything is done
      uce_files/              every file UCE makes from the input adata.

    filter=False turns off UCE's extra cell/gene filtering which uses scanpy filter_genes
    and filter_cells.
    If need be, this should be done prior to passing the h5ad file in, and should be
    done consistently for all models.
    """
    model_files = uce_dir / "model_files"
    return argparse.Namespace(
        adata_path=str(prepared_dir / f"{dataset_name}.h5ad"),
        # UCE builds file paths by adding strings to this, so it needs the slash.
        dir=str(prepared_dir / UCE_FILES_SUBDIR) + "/",
        species="human",
        filter=False,
        skip=False,
        model_loc=str(model_files / model_file),
        nlayers=nlayers,
        spec_chrom_csv_path=str(model_files / "species_chrom.csv"),
        token_file=str(model_files / "all_tokens.torch"),
        protein_embeddings_dir=str(model_files / "protein_embeddings") + "/",
        offset_pkl_path=str(model_files / "species_offsets.pkl"),
        sample_size=1024,
        pad_length=1536,
        pad_token_idx=0,
        chrom_token_left_idx=1,
        chrom_token_right_idx=2,
        cls_token_idx=3,
        CHROM_TOKEN_OFFSET=143574,
        token_dim=5120,
        d_hid=5120,
        output_dim=1280,
        multi_gpu=False,
    )


class SeededSentences(uce_eval_data.MultiDatasetSentences):
    """UCE's sentence builder, with a fixed random seed per cell.

    UCE builds each cell's input by drawing 1024 genes with numpy's global random
    generator but never set a seed for the random draw.
    Thus, the same cell can draw different set of genes in different runs.
    This object inherits UCE's MultiDatasetSentences
    but add a seed setting capability which will set a random set just before
    UCE's gene sampling runs.
    """

    def __init__(
        self, uce_files: dict, uce_args: argparse.Namespace, seed: int
    ) -> None:
        """uce_files: the paths of UCE's prepared files, from prepare_params.json."""
        # UCE's {dataset name: (n_cells, n_genes)} file, written by preprocess_anndata.
        with open(uce_files["shapes_dict_path"], "rb") as f:
            shapes = pickle.load(f)
        super().__init__(
            sorted_dataset_names=[uce_files["name"]],
            shapes_dict=shapes,
            args=uce_args,
            npzs_dir=uce_args.dir,
            dataset_to_protein_embeddings_path=uce_files["pe_idx_path"],
            datasets_to_chroms_path=uce_files["chroms_path"],
            datasets_to_starts_path=uce_files["starts_path"],
        )
        self.seed = seed

    def __getitem__(self, cell_index: int):
        np.random.seed([self.seed, cell_index])
        return super().__getitem__(cell_index)


class TokenCollator:
    """UCE's collator, plus each token's metadata.

    Calls UCE's MultiDatasetSentenceCollator then works out, for every
    token, whether it holds a gene (not CLS, a chromosome marker or padding)
    and, if so, what is this gene, and what cell and condition the token
    belongs to.
    Every copy of a repeated gene is its own token, so each copy will subsequently
    get its own row in the embedding zarr file.
    Used as the DataLoader's collate_fn, so the workers build the next batch
    while the GPU runs the current one.
    """

    def __init__(
        self, uce_args, token_to_gene_index, ensembl_ids, cell_ids, conditions
    ) -> None:
        self.uce_collator = uce_eval_data.MultiDatasetSentenceCollator(uce_args)
        self.token_to_gene_index = token_to_gene_index
        self.ensembl_ids = ensembl_ids
        self.cell_ids = cell_ids
        self.conditions = conditions

    def __call__(self, cells: list) -> dict:
        sentences, mask, cell_indices, _ = self.uce_collator(cells)
        sentences = sentences.long()
        cell_indices = cell_indices.long().numpy()

        # Gene index at every (cell, position), or -1 where the token isn't a gene.
        gene_index_per_position = self.token_to_gene_index[sentences.numpy()]
        is_gene = gene_index_per_position >= 0

        # np.nonzero walks (cell, position) in row-major order -- the same order in
        # which the extractor's layer_output[is_gene] picks embedding rows -- so
        # the metadata rows line up with the embedding rows.
        batch_row_of_each_gene_token, _ = np.nonzero(is_gene)
        cell_index_of_each_gene_token = cell_indices[batch_row_of_each_gene_token]
        return {
            "sentences": sentences,
            "mask": mask,
            "is_gene": torch.from_numpy(is_gene),
            "cell_ids": self.cell_ids[cell_index_of_each_gene_token].tolist(),
            "token_ensembl_ids": self.ensembl_ids[
                gene_index_per_position[is_gene]
            ].tolist(),
            "conditions": self.conditions[cell_index_of_each_gene_token].tolist(),
        }


def load_token_metadata(
    uce_files: dict,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Load each token's metadata which include which cell, gene and condition
    it belongs to.

    UCE's input for a cell is only a list of token numbers. The extractor
    (get_token_embds.py) uses these arrays to fill in embeddings.zarr's metadata
    columns (cell_id, token_ensembl_id and condition) for every embedding row.

    uce_files: the paths of UCE's prepared files, from prepare_params.json.

    Returns:
        token_to_gene_index: for each of UCE's N_UCE_TOKENS token numbers, the
            gene's position in UCE's processed gene list, or -1 if the token is
            not one of this dataset's genes (CLS, chromosome markers, padding).
        ensembl_ids: Ensembl id of each gene in UCE's processed gene list.
        cell_ids: id of each cell, in UCE's cell order.
        conditions: condition label of each cell, in UCE's cell order.
    """
    gene_tokens = torch.load(uce_files["pe_idx_path"])[uce_files["name"]].numpy()
    # backed="r" reads obs and var without loading the counts.
    processed = ad.read_h5ad(uce_files["proc_h5_path"], backed="r")

    token_to_gene_index = np.full(N_UCE_TOKENS, -1, dtype=np.int64)
    token_to_gene_index[gene_tokens] = np.arange(len(gene_tokens))

    ensembl_ids = processed.var["ensembl_id"].astype(str).to_numpy()
    cell_ids = processed.obs_names.astype(str).to_numpy()
    conditions = processed.obs["condition"].astype(str).to_numpy()
    processed.file.close()
    return token_to_gene_index, ensembl_ids, cell_ids, conditions
