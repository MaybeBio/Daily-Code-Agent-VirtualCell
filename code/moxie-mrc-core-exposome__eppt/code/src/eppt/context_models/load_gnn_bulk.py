import numpy as np
import pandas as pd
import torch
from dataclasses import dataclass
from typing import Dict


@dataclass
class GNNBundle:
    """Bundle of GNN embeddings and compound membership information.

    Attributes
    ----------
    embeddings : torch.Tensor
        GNN node embeddings for the full gene set across all GNNs, shape [Lk, D].
        Lk = number of distinct genes in the union of all GNN node sets.
    compound_mask : torch.Tensor
        Binary membership matrix, shape [Lk, N_compounds].
        compound_mask[i, j] = 1 if gene i belongs to compound j's gene list,
        else 0. Used to generate drug-specific logit bias in cross-attention.
    compound_names : list[str]
        Human-readable names for each compound, length N_compounds.
        Used for labeling SHAP attribution outputs.
    bulkformer_embeddings : Dict[str, torch.Tensor]
        Dict of Tissue / Cell line where
        Key: Tissue / Cell Line.
        Value: BulkFormer Tensor.
        - i.e.
        ```python
        {"A549": [Lk, 640],
        "MCF7": [Lk, 640],
        "K562": [Lk, 640]}
        ```
    """

    embeddings: torch.Tensor  # [Lk, D_gnn]
    compound_mask: torch.Tensor
    compound_names: list[str]
    bulkformer_embeddings: Dict[str, torch.Tensor]  # [Lk, 640]


@dataclass
class GNNBulkConfig:
    """Configuration for GNN embedding loading and bundling.

    Parameters
    ----------
    main_gnn_embeddings_paths : Dict[str, str]
        Paths to pre-trained GNN embedding files (.npz).
        Key: GNN label (e.g. "STRING GNN", "TRRUST GNN").
        Value: Path to .npz file.
    composite_exposure_dictionary : Dict[str, str]
        Composite exposure gene lists used to build compound_mask.
        Key: compound label (e.g. "Nicotine").
        Value: Path to CSV with 'Gene Symbol' column.
    bulkformer_embeddings_path : Dict[str, str]
        Paths to pre-trained bulk RNA-seq embedding files (.npz)
        Key: Tissue label ()
    """

    main_gnn_embeddings_paths: Dict[str, str]  # K: Label, V: Path
    composite_exposure_dictionary: Dict[str, str]  # K: Label, V: Path
    bulkformer_embeddings_paths: Dict[str, str] | None = None  # K: Tissue, V: Path


class GNNBulkEmbedding:
    """Loads and bundles pre-trained GNN embeddings without filtering.

    Concatenates all GNN embeddings on the full gene union (zero-padding where
    a GNN lacks a gene), and constructs a compound membership mask from the
    composite exposure gene lists. Returns a GNNBundle ready for downstream
    linear projection, cross-attention, and drug-specific logit bias.
    """

    def __init__(self, config: GNNBulkConfig):
        self.config = config
        self.comps_exposure_df_dict = {}  # K: Compound label, V: DataFrame with 'Gene Symbol' column
        self.all_gnn_genes = []  # Sorted union of all GNN gene sets
        self.bulkformer_emb = {}  # K: Tissue, V: BulkFormer embeddings tensor [Lk, D]

    def _load_gnn_embeddings(self):
        self.main_gnn_dict = {}  # Dictionary of GNNs where K: GNN label, V: GNN embeddings ({gene: embedding, ...})
        for label, gnn in self.config.main_gnn_embeddings_paths.items():
            obj = np.load(gnn, allow_pickle=False)
            self.main_gnn_dict[label] = {k.strip().lower(): obj[k] for k in obj.files}

    def _load_composite_genelists(self):
        """
        Load composite exposure gene lists (per-compound gene lists).
        These are used only to build compound_mask for logit bias, not for filtering.
        """
        for k, v in self.config.composite_exposure_dictionary.items():
            df = pd.read_csv(v)
            assert "Gene Symbol" in df.columns, f"Missing Gene Symbol in {v}"
            self.comps_exposure_df_dict[k] = df

    def _load_bulkformer_embeddings(self):
        """
        Load pre-computed BulkFormer gene embeddings from a .npz file.

        The .npz file maps gene symbols to contextualised gene-level
        embeddings produced by BulkFormer's final Performer layer.
        Genes absent from the GNN gene union (self.all_gnn_genes) are
        ignored; genes present in the union but absent from the file are
        zero-padded.
        """
        if self.config.bulkformer_embeddings_paths is None:
            self.bulkformer_emb = {}
            return

        for tissue, bulk_path in self.config.bulkformer_embeddings_paths.items():
            obj = np.load(bulk_path, allow_pickle=False)
            raw_dict = {k.strip().lower(): obj[k] for k in obj.files}
            emb_dim = next(iter(raw_dict.values())).shape[0]

            Lk = len(self.all_gnn_genes)
            emb_matrix = np.zeros((Lk, emb_dim), dtype=np.float32)
            for i, gene in enumerate(self.all_gnn_genes):
                if gene in raw_dict:
                    emb_matrix[i] = raw_dict[gene]

            self.bulkformer_emb[tissue] = torch.from_numpy(emb_matrix)

    def _build_full_gene_union(self):
        """
        Build the union of all genes across all GNNs.
        This becomes the shared gene ordering for concatenation.
        """
        all_genes = set()
        for gnn_dict in self.main_gnn_dict.values():
            all_genes.update(k.strip().lower() for k in gnn_dict.keys())
        self.all_gnn_genes = sorted(all_genes)

    def _print_stats(self):
        Lk = len(self.all_gnn_genes)
        print(f"Full GNN gene union: {Lk} genes\n")

        for label, gnn_dict in self.main_gnn_dict.items():
            present = sum(1 for g in self.all_gnn_genes if g in gnn_dict)
            padded = Lk - present
            print(f"  [{label}]")
            print(f"    Original nodes: {len(gnn_dict)}")
            print(f"    Present in union: {present}")
            print(f"    Zero-padded: {padded}")

        if self.bulkformer_emb:
            for tissue, bf_tensor in self.bulkformer_emb.items():
                present_bf = (bf_tensor.abs().sum(dim=-1) > 0).sum().item()
                padded_bf = Lk - present_bf
                print(f" {tissue}: BulkFormer Embeddings")
                print(f"    Present in union: {present_bf}")
                print(f"    Zero-padded: {padded_bf}")

    def _convert_to_tensor(self):
        """
        Zero-pad each GNN to [Lk, D_i], concatenate to [Lk, sum(D_i)],
        and build compound_mask [Lk, N_comps].
        """
        genes_list = self.all_gnn_genes
        Lk = len(genes_list)

        padded_embs = []
        for label, gnn_dict in self.main_gnn_dict.items():
            emb_dim = next(iter(gnn_dict.values())).shape[0]

            emb_matrix = np.zeros((Lk, emb_dim), dtype=np.float32)
            for i, gene in enumerate(genes_list):
                if gene in gnn_dict:
                    emb_matrix[i] = gnn_dict[gene]

            padded_embs.append(torch.from_numpy(emb_matrix))

        # Concatenate GNN along feature dim: [Lk, sum(D_i)]
        self.concat_emb = torch.cat(padded_embs, dim=-1)

        # # Concatenate BulkFormer embeddings if available - FOR NOW LEAVING AS DICT AND CONCAT AT RUNTIME
        # if self.bulkformer_emb:
        #     for tissue, bulk_embeddings in self.bulkformer_emb.items():
        #         self.concat_emb = torch.cat([self.concat_emb, bulk_embeddings], dim=-1)

        # Build compound_mask: [Lk, N_comps]
        self.comp_names = list(self.comps_exposure_df_dict.keys())
        self.compound_mask = torch.zeros(
            (Lk, len(self.comp_names)), dtype=torch.float32
        )
        for j, (comp_name, comp_df) in enumerate(self.comps_exposure_df_dict.items()):
            comp_genes = set(comp_df["Gene Symbol"].astype(str).str.strip().str.lower())
            for i, gene in enumerate(genes_list):
                if gene in comp_genes:
                    self.compound_mask[i, j] = 1.0

    def _build_bundle(self):
        """
        Assemble GNNBundle from concatenated embeddings [Lk, D],
        compound mask [Lk, N_comps], and compound names.
        """
        self.gnn_bundle = GNNBundle(
            embeddings=self.concat_emb,
            compound_mask=self.compound_mask,
            compound_names=self.comp_names,
            bulkformer_embeddings=self.bulkformer_emb,
        )

    def load_filter_gnn(self):
        self._load_gnn_embeddings()
        self._load_composite_genelists()
        self._build_full_gene_union()
        self._load_bulkformer_embeddings()
        self._print_stats()
        self._convert_to_tensor()
        self._build_bundle()
        return self.gnn_bundle
