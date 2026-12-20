import torch
import numpy as np
import scanpy as sc
import decoupler as dc
from typing import List
import os
from eppt.sc_model.gen_embeddings import ModelConfig, scGPTmodel


def map_predictions_to_anndata(adata, bundle, layer_name="predicted_lfc"):
    """
    Map a PredictionBundle onto an AnnData object.

    This function writes scGPT cell embeddings to adata.obsm and, if present,
    LFC predictions to a named layer in adata.layers.

    Parameters
    ----------
    adata : sc.AnnData
        The annotated data matrix to write results into. Cell order must match
        the bundle.
    bundle : PredictionBundle
        A populated PredictionBundle containing cell_embeddings and optionally
        pred_lfc.
    layer_name : str, optional
        Name of the layer in which to store predicted LFC values.
        Defaults to 'predicted_lfc'.

    Returns
    -------
    sc.AnnData
        The input AnnData with adata.obsm['X_scGPT'] populated and, if
        bundle.pred_lfc is not None, adata.layers[layer_name] populated.

    Raises
    ------
    ValueError
        If adata.obs_names and bundle.cell_ids do not match in order or content.
    """
    if not np.array_equal(adata.obs_names, bundle.cell_ids):
        raise ValueError("Cell ID order mismatch. Predictions cannot be mapped.")

    adata.obsm["X_scGPT"] = bundle.cell_embeddings

    if bundle.pred_lfc is not None:
        adata.layers[layer_name] = bundle.pred_lfc

    print(f"Successfully mapped bundle to AnnData. Layer created: {layer_name}")
    return adata


def compute_split_lfc_targets(
    adata: sc.AnnData,
    condition_col: str,
    control_value: str,
    perturbed_value: List[str],
    sample_col: str,
    celltype_col: str,
    split_masks: dict,
    return_control: bool = False,
    floor: float = 0.0324,
    cap: float = 2.5887,
) -> torch.Tensor:
    """Leakage-free pseudobulk LFC targets for a sample-held-out split.

    Uses the exact same estimator as :func:`compute_lfc_targets` —
    per-sample pseudobulk mean (``dc.pp.pseudobulk(sample_col=sample_col)``)
    then log2 fold-change of mean-pseudobulk expression — but confined to each
    split so no held-out sample enters a training target.

    Perturbed means are estimated per split (train/val/test) from that split's
    samples only.  The control reference is a single pseudobulk mean over
    **train-split** samples, shared across all splits — a fixed, train-only
    reference, so held-out measurements never enter a training target.

    Parameters
    ----------
    adata : sc.AnnData
        The annotated data matrix containing single-cell expression data.
    condition_col : str
        Column in adata.obs denoting the experimental condition.
    control_value : str
        The value in condition_col that identifies control cells.
    perturbed_value : List[str]
        Value(s) in condition_col identifying perturbed cells.
    sample_col : str
        Column in adata.obs denoting donor/sample ID used for pseudobulk
        aggregation (same role as in :func:`compute_lfc_targets`).
    celltype_col : str
        Column in adata.obs denoting cell type used for stratified LFC.
    split_masks : dict
        ``{"train": bool_mask, "test": ..., ...}`` over rows of ``adata``.
        Must contain a ``"train"`` key (used for the control reference).
    return_control
        Swithc to send control ten

    Returns
    -------
    torch.Tensor
        Cell-level LFC targets, shape ``[n_cells, n_genes]``.  Controls are
        zero.  Raises if any perturbed cell is left with an all-zero target
        (i.e. its (drug, cell type) had no perturbed sample in its own split).
    tuple[torch.Tensor, dict]
        When ``return_control=True``: the targets above plus the train-only
        control reference ``{celltype: np.ndarray [n_genes]}`` (issue #001),
        e.g. for stacking into a per-cell-line control matrix.
    """

    def _pseudobulk_mean(cell_mask):
        """Mean over per-sample pseudobulks for the cells in ``cell_mask``.

        Returns None when no pseudobulks exist for the group.  Pseudobulking is
        run on the masked subset so only those samples are aggregated; the mean
        is then taken over the resulting per-sample profiles (each sample
        weighted equally), matching :func:`compute_lfc_targets`.
        """
        if not np.any(cell_mask):
            return None
        sub = adata[cell_mask].copy()
        sub.obs["_combo"] = "x"  # single group → one pseudobulk per sample
        pdata = dc.pp.pseudobulk(
            sub, sample_col=sample_col, groups_col="_combo", mode="mean"
        )
        return _to_dense(pdata.X).mean(axis=0).flatten()

    eps = 1e-6
    if "train" not in split_masks:
        raise ValueError(
            "split_masks must contain a 'train' mask for the control reference."
        )

    # ── Train-only control reference (pseudobulk mean per cell type) ─
    train_mask = np.asarray(split_masks["train"])
    ctrl_ref = {}
    for celltype in adata.obs[celltype_col].unique():
        m = (
            train_mask
            & (adata.obs[condition_col] == control_value).values
            & (adata.obs[celltype_col] == celltype).values
        )
        mean = _pseudobulk_mean(m)
        if mean is not None:
            ctrl_ref[celltype] = mean

    cell_y = np.zeros((len(adata), adata.n_vars), dtype=np.float32)

    # ── Per-split perturbed pseudobulk means vs the train control ref ──
    for split_name, mask in split_masks.items():
        mask = np.asarray(mask)
        for celltype in adata.obs[celltype_col].unique():
            if celltype not in ctrl_ref:
                continue
            ctrl_mean = ctrl_ref[celltype]
            for pert in perturbed_value:
                pert_cells = (
                    mask
                    & (adata.obs[condition_col] == pert).values
                    & (adata.obs[celltype_col] == celltype).values
                )
                if not np.any(pert_cells):
                    continue
                pert_mean = _pseudobulk_mean(pert_cells)
                lfc = np.log2((pert_mean + eps) / (ctrl_mean + eps))
                lfc = compress_lfc_tail(lfc, ctrl_mean, pert_mean, floor=floor, cap=cap)
                cell_y[pert_cells] = lfc

    # ── Guard: no perturbed cell may keep an all-zero target ─────────
    is_pert = adata.obs[condition_col].isin(perturbed_value).values
    has_target = cell_y.sum(axis=1) != 0
    missing = is_pert & ~has_target
    if missing.any():
        bad = (
            adata.obs.loc[missing, [condition_col, celltype_col]]
            .astype(str)
            .agg("__".join, axis=1)
            .value_counts()
        )
        raise ValueError(
            f"{missing.sum()} perturbed cells have no LFC target "
            f"(no perturbed sample in their own split). Groups:\n{bad.to_string()}"
        )

    cell_y_tensor = torch.tensor(cell_y, dtype=torch.float32)
    if return_control:
        return cell_y_tensor, ctrl_ref
    return cell_y_tensor


def load_scgpt_embeddings(h5ad_path, cache_path):
    if cache_path and os.path.exists(cache_path):
        data = np.load(cache_path)
        embeddings = torch.from_numpy(data["embeddings"])
        embedding_dim = int(data["embedding_dim"])
        print(
            f"  Loaded cached scGPT embeddings: {embeddings.shape}, dim={embedding_dim}"
        )

        adata = sc.read_h5ad(h5ad_path)
        return embeddings, embedding_dim, adata
    else:
        sc_config = ModelConfig(anndata_path=h5ad_path, cell_batch_size=16)
        sc_model = scGPTmodel(sc_config)
        embeddings, embedding_dim, _ = sc_model.run_model()
        if cache_path:
            os.makedirs(os.path.dirname(cache_path), exist_ok=True)
            np.savez(
                cache_path, embeddings=embeddings.numpy(), embedding_dim=embedding_dim
            )
        return embeddings, embedding_dim, sc_model.adata


# TODO Create JSON loader to get floor and cap for each dataset automatically - wire through to the runner.
def compress_lfc_tail(lfc, ctrl_mean, pert_mean, floor=0.0324, cap=2.5887):
    """Censor-aware soft cap for pseudobulk log2FC targets.

    Genes with the small side of the ratio below ``floor`` are treated as
    censored: the sign / on-off state is measurable, the magnitude is not
    (it is set by eps = 1e-6 in ANY dataset).  Only those genes get their
    tail softly compressed — monotone, so ordering survives (Spearman,
    top-k) and compression hardens toward the tip (10 -> ~4.7 at the default cap).  Genes with
    both sides above ``floor`` are returned untouched, so genuine large
    LFCs in other datasets survive intact.

    ``floor`` (per-cell pseudobulk mean of ``.X``) and ``cap`` are per-dataset knobs; the
    defaults are the SciPlex3 calibration from scripts/training_scripts/calculate_erhard_LFC.py.
    """
    small = np.minimum(ctrl_mean, pert_mean)
    artifact = small < floor
    mag = np.abs(lfc)
    # Soft tail: identity below cap, log compression above (monotone).
    tail = np.where(mag > cap, cap + np.log1p(mag - cap), mag)
    return np.where(artifact, np.sign(lfc) * tail, lfc)


def _to_dense(X) -> np.ndarray:
    """Standardise to dense to enable .mean()"""
    if hasattr(X, "toarray"):
        return X.toarray()
    if hasattr(X, "to_memory"):
        return np.array(X.to_memory())
    return np.array(X)


# TODO Wire Task to compute_split_LFC_targets
# One danger with this is that control cells will be cell_y =[0, 0, ... 0], so if controls outnumber peturb, training might be in trouble.
def compute_lfc_targets(
    adata: sc.AnnData,
    condition_col: str,
    control_value: str,
    perturbed_value: List[str],
    sample_col: str,
    celltype_col: str,
    return_control: bool = False,
) -> torch.Tensor | tuple[torch.Tensor, dict]:
    """
    Compute cell-type-stratified pseudo-bulk LFC targets for EPPT training.

    This function aggregates expression per donor and cell type using pseudo-bulk
    mean, computes log2 fold-change between perturbed and control conditions, and
    broadcasts the result back to cell level. Control cells receive a zero vector.

    Parameters
    ----------
    adata : sc.AnnData
        The annotated data matrix containing single-cell expression data.
    condition_col : str
        Column in adata.obs denoting the experimental condition (e.g. 'smoking_status').
    control_value : str
        The value in condition_col that identifies control cells (e.g. 'non-smoker').
    perturbed_value : List[str]
        Value(s) in condition_col identifying perturbed cells (e.g. ['smoker']).
    sample_col : str
        Column in adata.obs denoting donor/sample ID used for pseudo-bulk aggregation.
    celltype_col : str
        Column in adata.obs denoting cell type used for stratified LFC computation.

    Returns
    -------
    torch.Tensor
        Cell-level LFC targets of shape [n_cells, n_genes]. Perturbed cells receive
        their cell-type-specific LFC vector; control cells receive zeros.
    tuple[torch.Tensor, dict]
        When ``return_control=True``: the targets above plus the control
        reference ``{celltype: np.ndarray [n_genes]}`` used to build them.

    Notes
    -----
    LFC is computed as log2((pert_mean + eps) / (ctrl_mean + eps)) with eps=1e-6
    to avoid division by zero. Cell types absent in either condition are skipped.
    """
    COMBO_COL = "_condition_celltype"
    eps = 1e-6

    adata.obs[COMBO_COL] = (
        adata.obs[condition_col].astype(str)
        + "__"
        + adata.obs[celltype_col].astype(str)
    )

    pdata = dc.pp.pseudobulk(
        adata,
        sample_col=sample_col,
        groups_col=COMBO_COL,
        mode="mean",
    )

    cell_y = np.zeros((len(adata), adata.n_vars), dtype=np.float16)
    ctrl_ref = {}

    for celltype in adata.obs[celltype_col].unique():
        ctrl_mask = pdata.obs[COMBO_COL] == f"{control_value}__{celltype}"

        if ctrl_mask.sum() == 0:
            continue

        ctrl_mean = _to_dense(pdata[ctrl_mask].X).mean(axis=0).flatten()
        ctrl_ref[celltype] = ctrl_mean

        for pert in perturbed_value:
            pert_mask = pdata.obs[COMBO_COL] == f"{pert}__{celltype}"

            if pert_mask.sum() == 0:
                continue

            pert_mean = _to_dense(pdata[pert_mask].X).mean(axis=0).flatten()

            lfc = np.log2((pert_mean + eps) / (ctrl_mean + eps))

            # Assign to perturbed cells of this perturbation and cell type
            cell_mask = (
                (adata.obs[condition_col] == pert)
                & (adata.obs[celltype_col] == celltype)
            ).values
            cell_y[cell_mask] = lfc
    adata.obs.drop(columns=[COMBO_COL], inplace=True)

    cell_y_tensor = torch.tensor(cell_y, dtype=torch.float32)
    if return_control:
        return cell_y_tensor, ctrl_ref
    return cell_y_tensor
