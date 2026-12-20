import os
import json
import torch
import wandb
import getpass
from typing import Dict, List, Any
from dataclasses import dataclass, field
import numpy as np


# EPPT
from eppt.model import EPPTModel
from eppt.train import TrainConfig, Trainer, MultiDomainTrainer
from eppt.data import EPPTDataLoader, SplitConfig, LoaderConfig, DomainBundle
from eppt.context_models.load_gnn_bulk import GNNBulkConfig, GNNBulkEmbedding
from eppt.utils import (
    compute_lfc_targets,
    load_scgpt_embeddings,
)


# ── Helpers ──────────────────────────────────────────────────────────────
def _dir_exists(dir_path: str):
    """Checks directory exists

    Args:
        dir_path (str): Directory string
    """
    if not os.path.exists(dir_path):
        os.mkdir(dir_path)


def _build_genelist_path_dict(pturb_ids: List, dir: str):
    """Builds a hash table for each perturbation where
    Key: Perturbation, Value: path to Genelist

    Args:
        pturb_ids (list[str]): List where each iterable is a perturbation
        dir (str): Directory holding each perturbation .csv

    Notes:
    Perturbation str in pturb_ids must match .csv name in dir.
    i.e. smoking.csv would match to ["Smoking"]
    """

    dict = {}
    for p in pturb_ids:
        clean_p = p.strip().replace("/").replace("?")
        csv_path = os.path.join(dir, f"{clean_p}.csv")
        if os.path.exists(csv_path):
            dict[p] = csv_path
    return dict


def _get_idx_return_tensor(store, value, item):
    """Maps each element of an iterable to its integer index via a lookup dict.

    Args:
        store (dict): Mapping from keys to their integer indices.
            Keys not present are assigned the default ``value``.
        value (int): Default index returned for keys missing from ``store``.
        item (Iterable[Any]): Sequence of keys to look up.

    Returns:
        torch.Tensor: Long tensor where element i is ``store.get(item[i], value)``.
            Used e.g. to build per-cell integer indices into a routing table.
    """
    return torch.tensor(
        [store.get(key, value) for key in item],
        dtype=torch.long,
    )


def _filter_by_pturb(
    adata, sc_embeddings, pturb_id_list, perturbation_col, control_value
):
    """Filter observations and embeddings to controls and selected perturbations.

    Args:
        adata: AnnData object containing cell observations.
        sc_embeddings: Cell embeddings aligned with ``adata`` observations.
        pturb_id_list: Iterable of perturbation identifiers to retain.
        perturbation_col (str): Name of the observation column containing
            perturbation labels.
        control_value: Label identifying control observations.

    Returns:
        tuple: A filtered embeddings array and a copied filtered AnnData object.
            Control observations and observations matching ``pturb_id_list``
            are retained.
    """
    pturb_set = set(pturb_id_list)
    mask = (adata.obs[perturbation_col] == control_value) | (
        adata.obs[perturbation_col].isin(pturb_set)
    )
    idx = np.where(mask)[0]

    return sc_embeddings[idx], adata[idx].copy()


def _load_checkpoint_switch(checkpoint_path_list):
    if len(checkpoint_path_list) > 1:
        return True
    return False


def _load_checkpoint(load_from_checkpoint, save_path, model):
    """Load checkpoint weights into a model when enabled.

    Args:
        load_from_checkpoint (bool): Whether checkpoint loading is enabled.
        save_path (str): Path to the saved checkpoint file.
        model (torch.nn.Module): Model whose weights should be updated.

    Returns:
        None: The model is updated in place.
    """
    if load_from_checkpoint and os.path.exists(save_path):
        print(f"  Loading checkpoint: {save_path}")
        model.load_state_dict(torch.load(save_path, weights_only=True))


def _append_phase_checkpoint(
    phase: str, save_checkpoint_dir: str, checkpoint_list: List[str]
) -> List[str]:
    """Append a checkpoint path for the given phase to the running list.

    Accumulates checkpoint paths across phases so that each phase's
    checkpoint, has the form ``"<save_checkpoint_dir>/<phase>_checkpoint"``.

    Args:
        phase: Phase identifier, e.g. ``"phase_0"``.
        save_checkpoint_dir: Root directory for all phase checkpoints.
        checkpoint_list: Running list of checkpoint paths from prior phases.

    Returns:
        The same list with the new checkpoint path appended.
    """
    checkpoint_list.append(os.path.join(save_checkpoint_dir, phase + "_checkpoint"))

    return checkpoint_list


def _assert_phase_len(perturb_phase_designation, learning_rate_dict, epoch_dict):
    lengths = {
        "perturb_phase_designation": len(perturb_phase_designation),
        "learning_rate_dict": len(learning_rate_dict),
        "epoch_dict": len(epoch_dict),
    }
    assert len(set(lengths.values())) == 1, f"Length mismatch: {lengths}"
    phases = [f"phase_{i}" for i in range(len(perturb_phase_designation))]
    return phases


def _assert_phase_key(pturb_split_dict, learning_rate_dict, epoch_dict):
    assert pturb_split_dict.keys() == learning_rate_dict.keys() == epoch_dict.keys()


def _load_split_json(json_path, json_headings):
    """Load a perturbation split JSON and map headings to phase keys.

    Reads a JSON file and builds a dictionary keyed by ``"phase_0"``,
    ``"phase_1"``, etc., where each phase corresponds to a heading in
    ``json_headings`` (by position) and maps to the list stored under
    that heading in the JSON.

    Args:
        json_path (str): Path to the JSON file containing perturbation splits.
        json_headings (List[str]): Top-level keys to extract, in phase order,
            e.g. ``["high_data_drugs", "low_data_drugs"]``.

    Returns:
        Dict[str, list]: Mapping from ``"phase_{i}"`` to the list of
            perturbations stored under the corresponding heading.
            E.g. ``{"phase_0": [...], "phase_1": [...]}``
    """
    with open(json_path) as jp:
        pturb_json = json.load(jp)

    pturb_split_dict = {}
    for i, h in enumerate(json_headings):
        pturb_split_dict[f"phase_{i}"] = pturb_json[h]

    return pturb_split_dict


# ── Body ──────────────────────────────────────────────────────────────
@dataclass
class TaskConfig:
    """
    Configuration for the Multi-domain perturbation-response representation learning pipeline.
    """

    # Paths to data
    processed_h5ad_str: str
    pturb_json_path: str

    # Data settings
    perturb_phase_designation: List[
        str
    ]  # JSON headings for Genelists in pturb_json_path i.e. high_data_drugs, low_data_drugs

    # Paths to dirs
    save_checkpoint_dir: str
    ctd_genelists_dir: str

    # Paths to models
    string_path: str
    trrust_path: str

    #  Dictionary of Path(s) to tissue embeddings
    scgpt_embeddings_path: str
    bulkformer_embeddings_path_dict: Dict[
        str, str
    ]  # Dict so you can do multiple cell lines / tissue

    # Adata settings
    perturbation_col_name: str  # i.e. "drugs", "exposure", or "smoking status"
    control_value: str  # i.e. "no_drugs or "control" or "non_smoker"
    sample_col_name: str  # i.e "well", "plate", or "patient"
    cell_type_col_name: str  # i.e. "cell_type" or "predicted_labels"

    # Model settings
    learning_rate_dict: Dict[str, float] = {"phase_0": 1e-4, "phase_1": 1e-5}
    epoch_dict: Dict[str, int] = {"phase_0": 15, "phase_1": 10}
    batch_size: int = 64
    seed: int = 42
    train_split: float = 0.7

    # Model data
    sc_embeddings: torch.Tensor = field(init=False)
    embedding_dim: int = field(init=False)
    adata: Any = field(init=False)

    def __post_init__(self):
        # Load in scGPT embeddings
        self.sc_embeddings, self.embedding_dim, self.adata = load_scgpt_embeddings(
            h5ad_path=self.processed_h5ad_str, cache_path=self.scgpt_embeddings_path
        )
        # Check dir exists
        for d in [
            self.save_checkpoint_dir,
            self.ctd_genelists_dir,
        ]:
            _dir_exists(d)
        self.pturb_split_dict = _load_split_json(
            self.pturb_json_path, self.perturb_phase_designation
        )
        _assert_phase_key(
            self.pturb_split_dict, self.learning_rate_dict, self.epoch_dict
        )


class TaskLearner:
    # Data preparation layer
    def __init__(self, task_config: TaskConfig):
        self.config = task_config

    def prep_domain(
        self, name: str, pturb_id_list: List[str], save_dir: str
    ) -> DomainBundle:
        """Load GNN, build dataloader, and bundle everything for one domain.

        Returns a DomainBundle ready for the Trainer or JointTrainer.
        """
        # Get Perturbations dict - filter adata and embeddings
        pturb_dict = _build_genelist_path_dict(
            pturb_id_list, self.config.ctd_genelists_dir
        )

        cell_x_filtered, adata_filtered = _filter_by_pturb(
            self.config.adata,
            self.config.sc_embeddings,
            pturb_id_list,
            self.config.perturbation_col_name,
            self.config.control_value,
        )

        # GNN loading
        gnn_config = GNNBulkConfig(
            main_gnn_embeddings_paths={
                "STRING GNN": self.config.string_path,
                "TRRUST GNN": self.config.trrust_path,
            },
            composite_exposure_dictionary=pturb_dict,
            bulkformer_embeddings_paths=self.config.bulkformer_embeddings_path_dict,
        )
        gnn_model = GNNBulkEmbedding(gnn_config)
        gnn_bundle = gnn_model.load_filter_gnn()

        # Bulkformer integration into GNN
        bf_gnn_x = {
            tissue: torch.cat([gnn_bundle.embeddings, bf_emb], dim=-1)
            for tissue, bf_emb in gnn_bundle.bulkformer_embeddings.items()
        }
        full_gnn_concat_dim = next(iter(bf_gnn_x.values())).shape[-1]

        # Build perturb index: per-cell integer index into compound_mask columns
        compound_mask = gnn_bundle.compound_mask
        control_col = torch.zeros(compound_mask.shape[0], 1)
        compound_mask = torch.cat([compound_mask, control_col], dim=1)
        control_idx = compound_mask.shape[1] - 1

        pturb_name_to_idx = {
            name: i for i, name in enumerate(gnn_bundle.compound_names)
        }
        perturb_str_array = np.asarray(
            self.config.adata.obs[self.config.perturbation_col_name], dtype=str
        )
        pturb_idx = _get_idx_return_tensor(
            pturb_name_to_idx, control_idx, perturb_str_array
        )

        # Build cell_line_idx for BulkFormer routing
        cell_lines = sorted(
            self.config.adata.obs[self.config.cell_type_col_name].dropna().unique()
        )
        cl_to_idx = {cl: i for i, cl in enumerate(cell_lines)}

        cell_line_idx = _get_idx_return_tensor(
            cl_to_idx, 0, self.config.adata.obs[self.config.cell_type_col_name]
        )

        # Calculate cell_y LFC (Pseudobulk) + the control reference for the
        # decoder's gate x c conditioning (rows ordered by cl_to_idx).
        cell_y_lfc, ctrl_ref = compute_lfc_targets(
            adata=self.config.adata,
            condition_col=self.config.perturbation_col_name,
            control_value=self.config.control_value,
            perturbed_value=pturb_id_list,
            sample_col=self.config.sample_col_name,
            celltype_col=self.config.cell_type_col_name,
            return_control=True,
        )
        missing_lines = [cl for cl in cl_to_idx if cl not in ctrl_ref]
        if missing_lines:
            raise ValueError(
                f"No control cells for cell line(s) {missing_lines}; "
                "cannot build ctrl_matrix."
            )
        ctrl_matrix = torch.stack(
            [
                torch.as_tensor(ctrl_ref[cl], dtype=torch.float32)
                for cl in sorted(cl_to_idx, key=cl_to_idx.get)
            ]
        )  # [n_cell_lines, n_genes]

        # Dataloader
        split_config = SplitConfig(
            train_split=self.config.train_split,
            batch_size=self.config.batch_size,
            seed=self.config.seed,
        )
        loader_config = LoaderConfig(pin_mem=True, num_workers=4)
        eppt_dataloader = EPPTDataLoader(
            cell_x=cell_x_filtered,
            cell_y=cell_y_lfc,
            perturb_idx=pturb_idx,
            sample_ids=np.asarray(
                adata_filtered.obs[self.config.sample_col_name], dtype=str
            ),
            split_config=split_config,
            loader_config=loader_config,
            metadata={
                "perturbation": perturb_str_array,
                "cell_type": np.asarray(
                    adata_filtered.obs[self.config.cell_type_col_name], dtype=str
                ),
            },
            cell_line_idx=cell_line_idx,
        )
        eppt_dataloader.save_split_report(os.path.dirname(save_dir))

        return DomainBundle(
            name=name,
            n_genes=adata_filtered.n_vars,
            gene_names=list(adata_filtered.var_names),
            dataloader=eppt_dataloader,
            compound_mask=compound_mask,
            gnn_x=bf_gnn_x,
            gnn_concat_dim=full_gnn_concat_dim,
            mi_weights=None,
            idx_to_tissue={
                i: cl for i, cl in enumerate(cell_lines) if cl in bf_gnn_x
            },  # Map cell_line_idx → tissue name for BulkFormer sub-batching
            ctrl_matrix=ctrl_matrix,
        )

    def run_phase(
        self,
        phase_name,
        pturb_id_list,
        save_dir,
        learning_rate,
        n_epochs,
        checkpoint_path_list,
        load_from_checkpoint=False,
    ):
        """Prepare and train a single-domain model for one phase, iterates over phases given.

        Called by :meth:`TaskRunner.run_single` for each phase.
        For multi-domain, use :meth:`prep_domain` + :meth:`TaskRunner.run_multi`.

        Args:
            phase_name: Phase identifier (e.g. ``"phase_0"``).
            pturb_id_list: Perturbation identifiers for this phase.
            save_dir: Directory for checkpoints and split reports.
            learning_rate: Optimiser learning rate.
            n_epochs: Number of training epochs.
            checkpoint_path_list: Running list of checkpoint paths from prior phases.
            load_from_checkpoint: Load weights from the previous phase's checkpoint.
        """
        bundle = self.prep_domain(phase_name, pturb_id_list, save_dir)
        # Load EPPT
        eppt_model = EPPTModel(
            compound_mask=bundle.compound_mask,
            embedding_dim=self.config.embedding_dim,
            gnn_concat_dim=bundle.gnn_concat_dim,
            n_genes=bundle.n_genes,
        )

        _load_checkpoint(load_from_checkpoint, checkpoint_path_list[-2], eppt_model)

        train_config = TrainConfig(
            embedding_dim=self.config.embedding_dim,
            n_genes=bundle.n_genes,
            n_epochs=n_epochs,
            learning_rate=learning_rate,
        )
        trainer = Trainer(
            model=eppt_model,
            dataloader=bundle.dataloader,
            gnn_x=bundle.gnn_x,
            checkpoint_path=checkpoint_path_list[-1],
            train_config=train_config,
            mi_weights=bundle.mi_weights,
        )
        trainer.idx_to_tissue = bundle.idx_to_tissue or {}
        trainer.train()
        trainer.test()


class TaskRunner:
    # Orchestration class
    def __init__(self, task_learner: TaskLearner):
        self.learner = task_learner
        self.config = task_learner.config
        self.phases = _assert_phase_len(
            self.config.perturb_phase_designation,
            self.config.learning_rate_dict,
            self.config.epoch_dict,
        )
        self.checkpoint_path_list = []
        wandb.login(key=getpass.getpass("Enter W&B API key: "))

    def run_single(self):
        for p in self.phases:
            self.checkpoint_path_list = _append_phase_checkpoint(
                p, self.config.save_checkpoint_dir, self.checkpoint_path_list
            )
            self.learner.run_phase(
                phase_name=p,
                pturb_id_list=self.config.pturb_split_dict[p],
                save_dir=self.config.save_checkpoint_dir,
                learning_rate=self.config.learning_rate_dict[p],
                n_epochs=self.config.epoch_dict[p],
                checkpoint_path_list=self.checkpoint_path_list,
                load_from_checkpoint=_load_checkpoint_switch(self.checkpoint_path_list),
            )

    def run_multi(self, domains: Dict[str, DomainBundle], train_config: TrainConfig):
        """Train one shared model across multiple domains jointly.

        Args:
            domains: Mapping from domain name to prepared DomainBundle.
            train_config: Shared training hyperparameters.
        """

        n_genes_dict = {
            name: bundle.n_genes for name, bundle in domains.items()
        }  # Task specific n_genes for head in multi-head decoder
        initial_bundle = next(iter(domains.values()))  # Initialise bundle

        # Initialise model
        eppt_model = EPPTModel(
            compound_mask=initial_bundle.compound_mask,
            embedding_dim=self.config.embedding_dim,
            gnn_concat_dim=initial_bundle.gnn_concat_dim,
            n_genes=n_genes_dict,  # dict → triggers ModuleDict in decoder
        )

        # Hand everything to JointTrainer
        multi_domain_trainer = MultiDomainTrainer(
            model=eppt_model,
            domains=domains,
            checkpoint_path=os.path.join(
                self.config.save_checkpoint_dir, "joint_checkpoint"
            ),
            train_config=train_config,
        )
        multi_domain_trainer.train()
        multi_domain_trainer.test()
