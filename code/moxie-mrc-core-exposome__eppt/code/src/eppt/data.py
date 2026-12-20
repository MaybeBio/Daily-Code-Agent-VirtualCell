from dataclasses import dataclass
import os
import torch
import numpy as np
import pandas as pd
from torch.utils.data import DataLoader, TensorDataset


@dataclass
class LoaderConfig:
    pin_mem: bool = True
    num_workers: int = 4


@dataclass
class SplitConfig:
    train_split: float = 0.7
    batch_size: int = 4096
    seed: int = 42

    def __post_init__(self):
        self.test_split = (1.0 - self.train_split) / 2.0
        self.val_split = self.test_split
        self.rng = np.random.default_rng(self.seed)


def assign_splits(
    sample_ids: np.ndarray,
    split_config: SplitConfig,
    split_assignments: dict[str, str] | None = None,
    cell_split_labels: np.ndarray | None = None,
) -> np.ndarray:
    """Per-cell split labels ('train'/'val'/'test') for ``sample_ids``.

    With ``cell_split_labels`` the per-cell labels are used verbatim (e.g. from
    :func:`eppt.splits.build_perturbation_stratified_split`).  With
    ``split_assignments`` (sample ID -> split) the table is used verbatim,
    so any subset of a dataset receives the same assignment regardless of RNG
    state.  Without either the legacy seeded shuffle is replayed: unique IDs
    are shuffled and sliced 70/15/15 exactly as this loader always has.
    """
    sample_ids = np.asarray(sample_ids)

    if cell_split_labels is not None:
        labels = np.asarray(cell_split_labels, dtype="<U8")
        if labels.shape != (len(sample_ids),):
            raise ValueError(
                f"cell_split_labels has shape {labels.shape}, expected "
                f"({len(sample_ids)},) — one label per cell."
            )
        invalid = sorted(set(labels) - {"train", "val", "test"})
        if invalid:
            raise ValueError(f"cell_split_labels has invalid labels: {invalid}")
        empty = [s for s in ("train", "val", "test") if not (labels == s).any()]
        if empty:
            raise ValueError(
                f"cell_split_labels leaves empty splits for this subset: {empty}"
            )
        return labels

    unique_ids = np.unique(sample_ids)

    if split_assignments is not None:
        missing = sorted(set(unique_ids) - set(split_assignments))
        if missing:
            raise ValueError(
                f"split_assignments has no entry for {len(missing)} sample IDs "
                f"(e.g. {missing[:5]}); regenerate the table for this dataset."
            )
        labels = np.array([split_assignments[s] for s in unique_ids], dtype="<U8")
        invalid = sorted(set(labels) - {"train", "val", "test"})
        if invalid:
            raise ValueError(f"split_assignments has invalid labels: {invalid}")
        empty = [s for s in ("train", "val", "test") if not (labels == s).any()]
        if empty:
            raise ValueError(
                f"split_assignments leaves empty splits for this subset: {empty}"
            )
    else:
        split_config.rng.shuffle(unique_ids)
        n_donors = len(unique_ids)
        n_val = max(1, round(n_donors * split_config.val_split))
        n_test = max(1, round(n_donors * split_config.test_split))
        n_train = n_donors - n_val - n_test
        if n_train < 1:
            raise ValueError(
                f"Not enough unique donors ({n_donors}) to satisfy the requested splits. "
                "Provide more donors or adjust train_split."
            )
        labels = np.array(
            ["train"] * n_train + ["val"] * n_val + ["test"] * n_test, dtype="<U8"
        )

    label_of = dict(zip(unique_ids, labels))
    return np.array([label_of[s] for s in sample_ids], dtype="<U8")


class EPPTDataLoader:
    def __init__(
        self,
        cell_x: torch.Tensor,
        cell_y: torch.Tensor,
        perturb_idx: torch.Tensor,
        sample_ids: np.ndarray,
        split_config: SplitConfig,
        loader_config: LoaderConfig,
        metadata: dict[str, np.ndarray] | None = None,
        cell_line_idx: torch.Tensor | None = None,
        split_assignments: dict[str, str] | None = None,
        cell_split_labels: np.ndarray | None = None,
    ):
        """Creates Train, Val, and Test DataLoaders using strict OOD Donor splitting.

        Splits cells by unique donor/sample IDs so that no donor appears in more
        than one split.  Each split produces a :class:`TensorDataset` containing
        cell embeddings, LFC targets, perturbation indices, global indices, and
        optionally cell-line indices for BulkFormer routing.

        Parameters
        ----------
        cell_x : torch.Tensor
            Cell embeddings, shape ``[n_cells, embedding_dim]``.
        cell_y : torch.Tensor
            LFC target values, shape ``[n_cells, n_genes]``.
        perturb_idx : torch.Tensor
            Per-cell integer index into compound_mask columns indicating which
            perturbation each cell was exposed to.
        sample_ids : np.ndarray
            Donor/sample identifier for each cell, used for OOD splitting.
        split_config : SplitConfig
            Train/val/test ratios, batch size, and random seed.
        loader_config : LoaderConfig
            DataLoader settings (pin_memory, num_workers).
        metadata : dict[str, np.ndarray], optional
            Per-cell metadata arrays (e.g. ``{"perturbation": ..., "cell_type": ...}``).
            Used by :meth:`save_split_report` to log drug/cell-line coverage per split.
        cell_line_idx : torch.Tensor, optional
            Per-cell integer index encoding which cell line / tissue the cell
            belongs to.  When provided it is appended as the 5th element of
            every TensorDataset so that the Trainer can route each sub-batch
            to its tissue-matched BulkFormer embeddings.
        split_assignments : dict[str, str], optional
            Fixed sample-ID -> split table (e.g. ``SCIPLEX3_PLATE_SPLITS``).
            When given, the split is looked up instead of shuffled so every
            subset of a dataset receives the identical assignment.
        cell_split_labels : np.ndarray, optional
            Per-cell 'train'/'val'/'test' labels used verbatim (e.g. from
            :func:`eppt.splits.build_perturbation_stratified_split`).  Takes
            precedence over ``split_assignments`` and the seeded shuffle.
        """
        self.split_config = split_config
        self.loader_config = loader_config
        self.metadata = metadata or {}
        g = torch.Generator()
        g.manual_seed(self.split_config.seed)
        global_indices = torch.arange(len(cell_x))

        # Label every cell first so pre-built targets and this loader cannot
        # silently diverge (docs/issues/001_lfc_target_leakage.md).
        self._sample_split = assign_splits(
            sample_ids, split_config, split_assignments, cell_split_labels
        )
        train_mask = torch.from_numpy(self._sample_split == "train")
        val_mask = torch.from_numpy(self._sample_split == "val")
        test_mask = torch.from_numpy(self._sample_split == "test")

        def _make_dataset(mask):
            elems = [
                cell_x[mask],
                cell_y[mask],
                perturb_idx[mask],
                global_indices[mask],
            ]
            if cell_line_idx is not None:
                elems.append(cell_line_idx[mask])
            return TensorDataset(*elems)

        self.train_dataset = _make_dataset(train_mask)
        self.val_dataset = _make_dataset(val_mask)
        self.test_dataset = _make_dataset(test_mask)

        self.train_loader = DataLoader(
            self.train_dataset,
            batch_size=self.split_config.batch_size,
            shuffle=True,
            drop_last=True,
            num_workers=self.loader_config.num_workers,
            pin_memory=self.loader_config.pin_mem,
            generator=g,
        )
        self.val_loader = DataLoader(
            self.val_dataset,
            batch_size=self.split_config.batch_size,
            shuffle=False,
            num_workers=self.loader_config.num_workers,
            pin_memory=self.loader_config.pin_mem,
        )
        self.test_loader = DataLoader(
            self.test_dataset,
            batch_size=self.split_config.batch_size,
            shuffle=False,
            num_workers=self.loader_config.num_workers,
            pin_memory=self.loader_config.pin_mem,
        )

        # Store split donors for reporting
        sample_ids = np.asarray(sample_ids)
        self.train_donors = np.unique(sample_ids[train_mask.numpy()])
        self.val_donors = np.unique(sample_ids[val_mask.numpy()])
        self.test_donors = np.unique(sample_ids[test_mask.numpy()])

        self.full_dataset = _make_dataset(torch.ones(len(cell_x), dtype=torch.bool))
        self.inference_loader = DataLoader(
            self.full_dataset,
            batch_size=self.split_config.batch_size,
            shuffle=False,
            num_workers=self.loader_config.num_workers,
            pin_memory=self.loader_config.pin_mem,
        )

    def save_split_report(self, save_path: str) -> None:
        """
        Save a CSV report of which samples are in each split, plus a summary
        of drug/cell_line coverage per split.

        Creates two files:
          - split_assignments.csv: per-sample split assignment with metadata
          - split_summary.csv: aggregated counts per perturbation per split

        Parameters
        ----------
        save_path : str
            Directory to write the CSV files.
        """
        os.makedirs(save_path, exist_ok=True)

        # Per-sample assignments
        df = pd.DataFrame({"split": self._sample_split})
        for col_name, col_values in self.metadata.items():
            df[col_name] = col_values
        df.to_csv(os.path.join(save_path, "split_assignments.csv"), index=False)

        # Summary per perturbation (if perturbation metadata is available)
        if "perturbation" in self.metadata:
            summary = (
                df.groupby(["perturbation", "split"])
                .size()
                .unstack(fill_value=0)
                .reset_index()
            )
            # Ensure all split columns exist
            for col in ["train", "val", "test"]:
                if col not in summary.columns:
                    summary[col] = 0
            summary["total"] = summary["train"] + summary["val"] + summary["test"]
            summary["seen_in_train"] = summary["train"] > 0
            summary = summary.sort_values("perturbation").reset_index(drop=True)
            summary.to_csv(os.path.join(save_path, "split_summary.csv"), index=False)

            # Print warnings for perturbations missing from train
            missing = summary[~summary["seen_in_train"]]
            if len(missing) > 0:
                print(f"\n{len(missing)} perturbation(s) missing from training split:")
                for _, row in missing.iterrows():
                    print(
                        f"    {row['perturbation']}: val={row.get('val', 0)}, "
                        f"test={row.get('test', 0)}"
                    )
            else:
                print("\nAll perturbations present in training split")


@dataclass
class DomainBundle:
    """Bundles all tensors, loaders, and metadata for a single training domain.

    Attributes:
        name: Domain identifier (e.g. ``"sciplex3"``), used as the key into
            the model's ``ModuleDict`` output heads and for W&B logging.
        n_genes: Number of output genes for this domain's decoder head.
        gene_names: Ordered gene names matching the output columns, stored
            with the checkpoint for validation.
        dataloader: Train/val/test loaders with OOD donor splits.
        compound_mask: Perturbation gene-list mask, shape
            ``[n_gnn_nodes, n_perturbations + 1]``.  Last column is the
            zero-padded control column.
        gnn_x: Frozen GNN embeddings — a single tensor or a per-tissue dict
            when BulkFormer sub-batching is active.
        mi_weights: Optional per-gene mutual-information weights applied to
            the loss.  Shape ``[n_genes]``.
        idx_to_tissue: Maps cell-line integer indices to tissue names for
            BulkFormer sub-batching.  ``None`` when BulkFormer is not used.
        ctrl_matrix: Train-only per-cell-line control reference, shape
            ``[n_cell_lines, n_genes]``; row ``i`` matches ``cell_line_idx == i``.
            ``None`` disables the decoder's control conditioning.
    """

    name: str
    n_genes: int
    gene_names: list[str]
    dataloader: EPPTDataLoader
    compound_mask: torch.Tensor
    gnn_x: torch.Tensor | dict[str, torch.Tensor]
    gnn_concat_dim: int
    mi_weights: torch.Tensor | None = None
    idx_to_tissue: dict[int, str] | None = None
    ctrl_matrix: torch.Tensor | None = None
