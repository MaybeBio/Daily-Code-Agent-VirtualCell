import torch
import wandb
import tqdm
import random
import torch.distributed as dist
import torch.nn as nn
from typing import Dict
from torch import optim
from torch.nn.parallel import DistributedDataParallel as DDP
from dataclasses import dataclass

from eppt.data import DomainBundle


@dataclass
class TrainConfig:
    embedding_dim: int
    n_genes: int | Dict[str, int]
    n_epochs: int = 2
    learning_rate: float = 1e-4
    alpha_learning_rate: float = 1e-2
    weight_decay: float = 1e-2
    warmup_steps: int = 2000
    clip_norm: float = 5.0


class MultiDomainTrainer:
    """Joint multi-domain trainer with optional DDP support.

    When launched with ``torchrun``, uses DistributedDataParallel.
    Each GPU samples domains independently per step.
    """

    def __init__(
        self,
        model,
        domains: Dict[str, DomainBundle],
        checkpoint_path: str,
        train_config: TrainConfig,
        max_cached_domains: int = 2,
    ):
        self.config = train_config
        self.domains = domains
        self.domain_names = list(domains.keys())
        self.checkpoint_path = checkpoint_path
        self.max_cached_domains = max_cached_domains

        # DDP setup
        self.distributed = dist.is_initialized()
        if self.distributed:
            self.rank = dist.get_rank()
            self.world_size = dist.get_world_size()
            self.device = torch.device(f"cuda:{self.rank}")
        else:
            self.rank = 0
            self.world_size = 1
            self.device = torch.device("cuda" if torch.cuda.is_available() else "cpu")

        # Model to device + DDP wrapper
        self.model = model.to(self.device)
        if self.distributed:
            self.model = DDP(
                self.model,
                device_ids=[self.device.index],
                find_unused_parameters=True,  # required for ModuleDict heads
            )

        # Domain cache — keeps recently used domain tensors on GPU
        self._domain_cache: Dict[str, tuple] = {}  # name -> (compound_mask, gnn_x)
        self._cache_order: list[str] = []  # LRU order

        # Optimizer
        raw_model = self.model.module if self.distributed else self.model
        param_groups = [
            {
                "params": [
                    p for n, p in raw_model.named_parameters() if n != "attn.alpha"
                ],
                "lr": self.config.learning_rate,
            },
            {
                "params": [raw_model.attn.alpha],
                "lr": self.config.alpha_learning_rate,
            },
        ]
        self.optimizer = optim.AdamW(
            param_groups, weight_decay=self.config.weight_decay
        )
        self.loss_fn = nn.HuberLoss(reduction="none")
        self.best_loss = float("inf")

        # LR schedule
        self._max_loader_len = max(
            len(b.dataloader.train_loader) for b in self.domains.values()
        )
        self._schedule_lr()

        # W&B — only rank 0
        if self.rank == 0:
            wandb.init(
                project="EPPT-multi",
                config={
                    "learning_rate": train_config.learning_rate,
                    "alpha_learning_rate": train_config.alpha_learning_rate,
                    "weight_decay": train_config.weight_decay,
                    "n_epochs": train_config.n_epochs,
                    "embedding_dim": train_config.embedding_dim,
                    "n_genes": {n: b.n_genes for n, b in domains.items()},
                    "domains": list(domains.keys()),
                    "world_size": self.world_size,
                    "max_cached_domains": max_cached_domains,
                    "warmup_steps": train_config.warmup_steps,
                    "clip_norm": train_config.clip_norm,
                },
            )
            wandb.watch(self.model, log="all", log_freq=100)

    def _sample_domain(self) -> str:
        """Uniform random domain selection."""
        return random.choice(self.domain_names)

    def _prepare_domain_gpu(self, domain: DomainBundle):
        """Move domain tensors to GPU, with LRU caching.

        Returns (compound_mask, gnn_x) on self.device.
        Evicts least recently used domain when cache is full.
        """
        if domain.name in self._domain_cache:
            # Move to end of LRU order
            self._cache_order.remove(domain.name)
            self._cache_order.append(domain.name)
            return self._domain_cache[domain.name]

        # Evict oldest if at capacity
        if len(self._domain_cache) >= self.max_cached_domains:
            oldest = self._cache_order.pop(0)
            del self._domain_cache[oldest]
            if self.device.type == "cuda":
                torch.cuda.empty_cache()

        compound_mask = domain.compound_mask.to(self.device)
        if isinstance(domain.gnn_x, dict):
            gnn_x = {k: v.to(self.device) for k, v in domain.gnn_x.items()}
        else:
            gnn_x = domain.gnn_x.to(self.device)

        self._domain_cache[domain.name] = (compound_mask, gnn_x)
        self._cache_order.append(domain.name)
        return compound_mask, gnn_x

    def _unpack_batch(self, batch, domain: DomainBundle):
        """Unpack a TensorDataset batch, handling optional cell_line_idx."""
        has_bulkformer = (
            domain.idx_to_tissue is not None and len(domain.idx_to_tissue) > 0
        )
        if has_bulkformer:
            x, y, perturb_idx, _, cell_line_idx = batch
            cell_line_idx = cell_line_idx.to(self.device)
        else:
            x, y, perturb_idx, _ = batch
            cell_line_idx = None
        x = x.to(self.device)
        y = y.to(self.device)
        perturb_idx = perturb_idx.to(self.device)
        return x, y, perturb_idx, cell_line_idx

    def _forward_batch(
        self,
        x,
        y,
        perturb_idx,
        cell_line_idx,
        domain: DomainBundle,
        compound_mask,
        gnn_x,
    ):
        """Forward pass with BulkFormer sub-batching and domain routing."""
        has_bulkformer = (
            domain.idx_to_tissue is not None and len(domain.idx_to_tissue) > 0
        )

        ctrl = (
            domain.ctrl_matrix[cell_line_idx.cpu()].to(self.device)
            if domain.ctrl_matrix is not None and cell_line_idx is not None
            else None
        )

        if not has_bulkformer or cell_line_idx is None:
            pred, attn = self.model(
                x,
                gnn_x,
                perturb_idx,
                domain_name=domain.name,
                compound_mask=compound_mask,
                ctrl=ctrl,
            )
            return pred, attn, y

        B = x.size(0)
        pred_out = x.new_empty(B, y.size(1))
        attn_parts = [None] * B

        for cl_id in cell_line_idx.unique():
            mask = cell_line_idx == cl_id
            tissue = domain.idx_to_tissue[cl_id.item()]
            gnn_tissue = gnn_x[tissue]
            pred_sub, attn_sub = self.model(
                x[mask],
                gnn_tissue,
                perturb_idx[mask],
                domain_name=domain.name,
                compound_mask=compound_mask,
                ctrl=ctrl[mask] if ctrl is not None else None,
            )
            pred_out[mask] = pred_sub
            idxs = mask.nonzero(as_tuple=True)[0]
            for k, idx in enumerate(idxs):
                attn_parts[idx] = attn_sub[k]

        attn_out = torch.stack(attn_parts, dim=0)
        return pred_out, attn_out, y

    def _compute_loss(self, pred, y, domain: DomainBundle):
        """Compute Huber loss with optional MI weighting."""
        loss = self.loss_fn(pred, y)
        if domain.mi_weights is not None:
            mi_w = domain.mi_weights.to(self.device)
            loss = (loss * mi_w).mean()
        else:
            loss = loss.mean()
        return loss

    def train(self):
        """Joint training loop — one domain per step, uniform sampling."""
        domain_iters = {
            name: iter(bundle.dataloader.train_loader)
            for name, bundle in self.domains.items()
        }

        for epoch in range(self.config.n_epochs):
            self.model.train()
            epoch_losses = {name: 0.0 for name in self.domain_names}
            epoch_counts = {name: 0 for name in self.domain_names}
            total_steps = sum(
                len(b.dataloader.train_loader) for b in self.domains.values()
            )

            progress_bar = tqdm.tqdm(
                range(total_steps),
                desc=f"Epoch {epoch + 1}/{self.config.n_epochs}",
                disable=(self.rank != 0),
            )

            for step in progress_bar:
                name = self._sample_domain()
                domain = self.domains[name]

                try:
                    batch = next(domain_iters[name])
                except StopIteration:
                    domain_iters[name] = iter(domain.dataloader.train_loader)
                    batch = next(domain_iters[name])

                x, y, perturb_idx, cell_line_idx = self._unpack_batch(batch, domain)
                compound_mask, gnn_x = self._prepare_domain_gpu(domain)

                # Forward + loss + step — skip on non-finite loss to avoid
                # DDP deadlock from error_if_nonfinite=True
                self.optimizer.zero_grad()
                try:
                    pred, attn, y = self._forward_batch(
                        x,
                        y,
                        perturb_idx,
                        cell_line_idx,
                        domain,
                        compound_mask,
                        gnn_x,
                    )
                    loss = self._compute_loss(pred, y, domain)

                    if not torch.isfinite(loss):
                        if self.rank == 0:
                            print(
                                f"  Skipping step {step} (non-finite loss: {loss.item():.4f})"
                            )
                        continue

                    loss.backward()
                    nn.utils.clip_grad_norm_(
                        self.model.parameters(),
                        self.config.clip_norm,
                        error_if_nonfinite=True,
                    )
                    self.optimizer.step()
                    self.scheduler.step()

                except RuntimeError as e:
                    if "non-finite" in str(e) and self.distributed:
                        if self.rank == 0:
                            print(f"  Skipping step {step} (non-finite gradient)")
                        # All ranks must reach this point together
                        continue
                    raise

                epoch_losses[name] += loss.item()
                epoch_counts[name] += 1
                progress_bar.set_postfix(loss=loss.item())

                if self.rank == 0:
                    wandb.log({f"batch/{name}/loss": loss.item()})

            # Per-domain validation — shard across ranks
            val_losses = self._validate()
            macro_val = sum(val_losses.values()) / len(val_losses)

            if self.rank == 0:
                for name in self.domain_names:
                    avg_train = epoch_losses[name] / max(epoch_counts[name], 1)
                    print(f"  {name}: train={avg_train:.4f} val={val_losses[name]:.4f}")
                print(f"Epoch {epoch + 1} | macro_val={macro_val:.4f}")

                self._checkpoint(macro_val)

                wandb_log = {"epoch": epoch, "val/macro": macro_val}
                for name in self.domain_names:
                    avg_train = epoch_losses[name] / max(epoch_counts[name], 1)
                    wandb_log[f"train/{name}"] = avg_train
                    wandb_log[f"val/{name}"] = val_losses[name]
                wandb.log(wandb_log)

            # Sync ranks before next epoch
            if self.distributed:
                dist.barrier()

    def _validate(self) -> Dict[str, float]:
        """Per-domain validation, sharded across ranks."""
        self.model.eval()
        val_losses = {}

        with torch.no_grad():
            # Shard domains across ranks
            my_domains = [
                name
                for i, name in enumerate(self.domain_names)
                if i % self.world_size == self.rank
            ]

            for name in my_domains:
                domain = self.domains[name]
                total_loss = 0.0
                for batch in domain.dataloader.val_loader:
                    x, y, perturb_idx, cell_line_idx = self._unpack_batch(batch, domain)
                    compound_mask, gnn_x = self._prepare_domain_gpu(domain)
                    pred, *_ = self._forward_batch(
                        x,
                        y,
                        perturb_idx,
                        cell_line_idx,
                        domain,
                        compound_mask,
                        gnn_x,
                    )
                    loss = self._compute_loss(pred, y, domain)
                    total_loss += loss.item()
                val_losses[name] = total_loss / len(domain.dataloader.val_loader)

        # Gather results to rank 0
        if self.distributed:
            gathered = [None] * self.world_size if self.rank == 0 else None
            dist.gather_object(val_losses, gathered, dst=0)
            if self.rank == 0:
                val_losses = {k: v for d in gathered for k, v in d.items()}

        return val_losses

    def test(self) -> Dict[str, Dict[str, float]]:
        """Per-domain test metrics. Only runs on rank 0."""
        if self.rank != 0:
            return {}

        raw_model = self.model.module if self.distributed else self.model
        raw_model.load_state_dict(torch.load(self.checkpoint_path, weights_only=True))
        self.model.eval()

        mse_fn = nn.MSELoss(reduction="sum")
        huber_fn = nn.HuberLoss(reduction="sum")
        results = {}

        with torch.no_grad():
            for name, domain in self.domains.items():
                total_loss = 0.0
                total_mse = 0.0
                total_huber = 0.0
                total_elements = 0

                for batch in domain.dataloader.test_loader:
                    x, y, perturb_idx, cell_line_idx = self._unpack_batch(batch, domain)
                    compound_mask, gnn_x = self._prepare_domain_gpu(domain)
                    pred, *_ = self._forward_batch(
                        x,
                        y,
                        perturb_idx,
                        cell_line_idx,
                        domain,
                        compound_mask,
                        gnn_x,
                    )
                    loss = self._compute_loss(pred, y, domain)
                    total_loss += loss.item()
                    total_mse += mse_fn(pred, y).item()
                    total_huber += huber_fn(pred, y).item()
                    total_elements += y.numel()

                n_batches = len(domain.dataloader.test_loader)
                results[name] = {
                    "train_objective": total_loss / n_batches,
                    "mse": total_mse / total_elements,
                    "huber": total_huber / total_elements,
                }

        for name, metrics in results.items():
            print(f"\n{name}:")
            for k, v in metrics.items():
                print(f"  {k}: {v:.4f}")

        wandb_log = {}
        for name, metrics in results.items():
            for k, v in metrics.items():
                wandb_log[f"test/{name}/{k}"] = v
        for metric in ["train_objective", "mse", "huber"]:
            wandb_log[f"test/macro/{metric}"] = sum(
                results[n][metric] for n in results
            ) / len(results)
        wandb.log(wandb_log)
        wandb.finish()

        return results

    def _schedule_lr(self):
        """Learning rate schedule — warmup then cosine."""
        warmup = optim.lr_scheduler.LinearLR(
            self.optimizer,
            start_factor=0.01,
            end_factor=1.0,
            total_iters=self.config.warmup_steps,
        )
        cosine = optim.lr_scheduler.CosineAnnealingLR(
            self.optimizer,
            T_max=self.config.n_epochs * self._max_loader_len
            - self.config.warmup_steps,
            eta_min=0,
        )
        self.scheduler = optim.lr_scheduler.SequentialLR(
            self.optimizer,
            schedulers=[warmup, cosine],
            milestones=[self.config.warmup_steps],
        )

    def _checkpoint(self, avg_loss):
        """Save checkpoint on rank 0 when macro validation loss improves."""
        if avg_loss < self.best_loss:
            self.best_loss = avg_loss
            raw_model = self.model.module if self.distributed else self.model
            torch.save(raw_model.state_dict(), self.checkpoint_path)


class Trainer:
    def __init__(
        self,
        model,  # EPPTModel
        dataloader,  # supplies cell_x, initialised EPPTDataloader object
        gnn_x: torch.Tensor
        | Dict[str, torch.Tensor],  # the frozen, filtered gnn embeddings
        checkpoint_path: str,
        train_config,
        mi_weights: torch.Tensor | None = None,
        domain_name: str = "default",
        compound_mask: torch.Tensor | None = None,
        ctrl_matrix: torch.Tensor | None = None,
    ):
        """Initialise the Trainer for single-domain EPPT training.

        Parameters
        ----------
        model : EPPTModel
            The model to train. Moved to the available device automatically.
        dataloader : EPPTDataLoader
            Provides train, val, and test DataLoaders with pre-split cell data.
        gnn_x : torch.Tensor | Dict[str, torch.Tensor]
            Frozen GNN embeddings. A single tensor for plain GNN context, or a
            dict mapping tissue names to tensors when BulkFormer sub-batching
            is active.
        checkpoint_path : str
            File path where the best model checkpoint will be saved.
        train_config : TrainConfig
            Training hyperparameters (learning rate, epochs, clip norm, etc.).
        mi_weights : torch.Tensor | None
            Optional per-gene mutual-information weights applied to the loss.
            When provided, Huber loss uses ``reduction="none"`` and is weighted
            element-wise before averaging.
        domain_name : str
            Identifier for the dataset domain, forwarded to the model's decoder
            to select the correct output head. Defaults to ``"default"`` for
            single-dataset training.
        compound_mask : torch.Tensor | None
            Per-domain perturbation gene-list mask. When ``None``, the hub
            falls back to the mask stored at model construction time.
        ctrl_matrix : torch.Tensor | None
            Train-only per-cell-line control reference ``[n_cell_lines, n_genes]``
            (row ``i`` matches ``cell_line_idx == i``). Enables the decoder's
            gate x c conditioning; ``None`` disables it.
        """
        self.config = train_config
        self.device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
        self.model = model.to(self.device)
        self.model.attn.compound_mask = self.model.attn.compound_mask.to(self.device)
        self.mi_weights = mi_weights.to(self.device) if mi_weights is not None else None
        self.domain_name = domain_name
        self.compound_mask = compound_mask
        self.ctrl_matrix = (
            ctrl_matrix.to(self.device) if ctrl_matrix is not None else None
        )

        # BulkFormer routing: gnn_x is either a single tensor or a per-tissue dict
        self.idx_to_tissue: Dict[int, str] = {}  # caller must set if has_bulkformer
        if isinstance(gnn_x, dict):
            self.gnn_x_dict = {k: v.to(self.device) for k, v in gnn_x.items()}
            self.gnn_x = None
            self.has_bulkformer = True
        else:
            self.gnn_x = gnn_x.to(self.device)
            self.gnn_x_dict = None
            self.has_bulkformer = False

        self.train_loader = dataloader.train_loader
        self.val_loader = dataloader.val_loader
        self.test_loader = dataloader.test_loader

        self.checkpoint_path = checkpoint_path
        param_groups = [
            {
                "params": [p for n, p in model.named_parameters() if n != "attn.alpha"],
                "lr": self.config.learning_rate,
            },
            {"params": [model.attn.alpha], "lr": self.config.alpha_learning_rate},
        ]
        self.optimizer = optim.AdamW(
            param_groups,
            weight_decay=self.config.weight_decay,
        )
        if self.mi_weights is not None:
            self.loss_fn = nn.HuberLoss(reduction="none")
        else:
            self.loss_fn = nn.HuberLoss()
        self.best_loss = float("inf")
        self._schedule_lr()

        # W and B initialisation
        wandb.init(
            project="EPPT",
            config={
                "learning_rate": train_config.learning_rate,
                "alpha_learning_rate": train_config.alpha_learning_rate,
                "weight_decay": train_config.weight_decay,
                "n_epochs": train_config.n_epochs,
                "embedding_dim": train_config.embedding_dim,
                "n_genes": train_config.n_genes,
                "warmup_steps": train_config.warmup_steps,
                "clip_norm": train_config.clip_norm,
            },
        )
        wandb.watch(self.model, log="all", log_freq=100)

    # Forward pass helper — handles both plain and BulkFormer sub-batching
    def _forward_batch(
        self,
        x,
        y,
        perturb_idx,
        cell_line_idx=None,
        domain_name="default",
        compound_mask=None,
    ):
        """Run a forward pass, sub-batching by cell line when BulkFormer is
        active so each sub-batch receives its tissue-matched gene embeddings.

        Returns (predictions, attn_weights, y) with elements in the **original
        ordering** so loss is computed against the correct targets.
        """
        ctrl = (
            self.ctrl_matrix[cell_line_idx]
            if self.ctrl_matrix is not None and cell_line_idx is not None
            else None
        )
        if not self.has_bulkformer or cell_line_idx is None:
            pred, attn = self.model(
                x,
                self.gnn_x,
                perturb_idx,
                domain_name=domain_name,
                compound_mask=compound_mask,
                ctrl=ctrl,
            )
            return pred, attn, y

        # Sub-batch by cell line and scatter results back to original positions
        B = x.size(0)
        pred_out = x.new_empty(B, y.size(1))  # [B, n_genes]
        attn_parts = [None] * B  # scatter list, filled by sub-batch

        for cl_id in cell_line_idx.unique():
            mask = cell_line_idx == cl_id
            tissue = self.idx_to_tissue[cl_id.item()]
            gnn_tissue = self.gnn_x_dict[tissue]
            pred_sub, attn_sub = self.model(
                x[mask],
                gnn_tissue,
                perturb_idx[mask],
                domain_name=domain_name,
                compound_mask=compound_mask,
                ctrl=ctrl[mask] if ctrl is not None else None,
            )
            pred_out[mask] = pred_sub
            # scatter attn back to original positions
            idxs = mask.nonzero(as_tuple=True)[0]
            for k, idx in enumerate(idxs):
                attn_parts[idx] = attn_sub[k]

        attn_out = torch.stack(attn_parts, dim=0)
        return pred_out, attn_out, y

    def train(self):
        for epoch in range(self.config.n_epochs):
            epoch_loss = 0

            self.model.train()

            progress_bar = tqdm.tqdm(
                self.train_loader, desc=f"Epoch {epoch + 1}/{self.config.n_epochs}"
            )
            for batch in progress_bar:
                if self.has_bulkformer:
                    x, y, perturb_idx, _, cell_line_idx = batch
                    cell_line_idx = cell_line_idx.to(self.device)
                else:
                    x, y, perturb_idx, _ = batch
                    cell_line_idx = None
                x, y, perturb_idx = (
                    x.to(self.device),
                    y.to(self.device),
                    perturb_idx.to(self.device),
                )

                # Forward pass
                self.optimizer.zero_grad()
                cell_x_outputs, attn_weights, y = self._forward_batch(
                    x,
                    y,
                    perturb_idx,
                    cell_line_idx,
                    domain_name=self.domain_name,
                    compound_mask=self.compound_mask,
                )

                # Loss
                if self.mi_weights is not None:
                    loss = (self.loss_fn(cell_x_outputs, y) * self.mi_weights).mean()
                else:
                    loss = self.loss_fn(cell_x_outputs, y)

                # Backward pass
                loss.backward()
                nn.utils.clip_grad_norm_(
                    self.model.parameters(),
                    self.config.clip_norm,
                    error_if_nonfinite=True,
                )
                self.optimizer.step()
                self.scheduler.step()

                # Epoch loss update
                epoch_loss += loss.item()
                progress_bar.set_postfix(loss=loss.item())

                wandb.log(
                    {
                        "batch/loss_main": loss.item(),
                        "optimizer/learning_rate": self.optimizer.param_groups[0]["lr"],
                        "optimizer/alpha_learning_rate": self.optimizer.param_groups[1][
                            "lr"
                        ],
                    }
                )

            # Validation and loss printing
            avg_train_loss = epoch_loss / len(self.train_loader)
            val_loss = self._validate()
            print(
                f"Epoch {epoch + 1} | Train: {avg_train_loss:.4f} | Val: {val_loss:.4f}"
            )
            self._checkpoint(val_loss)

            # W and B log update
            wandb.log(
                {
                    "train_loss": avg_train_loss,
                    "val_loss": val_loss,
                    "epoch": epoch,
                    "optimizer/learning_rate": self.optimizer.param_groups[0]["lr"],
                    "optimizer/alpha_learning_rate": self.optimizer.param_groups[1][
                        "lr"
                    ],
                }
            )

    def test(self):
        self.model.load_state_dict(torch.load(self.checkpoint_path, weights_only=True))
        self.model.eval()

        train_obj_loss = 0.0  # MI-weighted Huber (what gradients optimize)
        total_mse = 0.0
        total_huber = 0.0
        total_elements = 0

        mse_fn = nn.MSELoss(reduction="sum")
        huber_fn = nn.HuberLoss(reduction="sum")

        with torch.no_grad():
            for batch in self.test_loader:
                if self.has_bulkformer:
                    x, y, perturb_idx, _, cell_line_idx = batch
                    cell_line_idx = cell_line_idx.to(self.device)
                else:
                    x, y, perturb_idx, _ = batch
                    cell_line_idx = None
                x, y, perturb_idx = (
                    x.to(self.device),
                    y.to(self.device),
                    perturb_idx.to(self.device),
                )
                cell_x_outputs_test, *_ = self._forward_batch(
                    x,
                    y,
                    perturb_idx,
                    cell_line_idx,
                    domain_name=self.domain_name,
                    compound_mask=self.compound_mask,
                )

                # Training objective
                if self.mi_weights is not None:
                    loss = (
                        self.loss_fn(cell_x_outputs_test, y) * self.mi_weights
                    ).mean()
                else:
                    loss = self.loss_fn(cell_x_outputs_test, y)
                train_obj_loss += loss.item()

                # Unweighted reporting metrics
                total_mse += mse_fn(cell_x_outputs_test, y).item()
                total_huber += huber_fn(cell_x_outputs_test, y).item()
                total_elements += y.numel()

        avg_train_obj = train_obj_loss / len(self.test_loader)
        avg_mse = total_mse / total_elements
        avg_huber = total_huber / total_elements

        print(f"Test loss (training objective): {avg_train_obj:.4f}")
        print(f"Test MSE (unweighted):          {avg_mse:.4f}")
        print(f"Test Huber (unweighted):        {avg_huber:.4f}")

        wandb.log(
            {
                "test_loss": avg_train_obj,
                "test_mse": avg_mse,
                "test_huber": avg_huber,
            }
        )
        wandb.finish()

        return {
            "train_objective": avg_train_obj,
            "mse": avg_mse,
            "huber": avg_huber,
        }

    def _schedule_lr(self):
        """Configure the learning rate schedule.

        Uses a linear warmup for the first ``warmup_steps`` optimiser steps,
        followed by cosine annealing for the remainder of training.  The
        scheduler is stepped once per batch in :meth:`train`.
        """
        warmup_scheduler = optim.lr_scheduler.LinearLR(
            self.optimizer,
            start_factor=0.01,
            end_factor=1.0,
            total_iters=self.config.warmup_steps,
        )
        cosine_scheduler = optim.lr_scheduler.CosineAnnealingLR(
            self.optimizer,
            T_max=self.config.n_epochs * len(self.train_loader)
            - self.config.warmup_steps,
            eta_min=0,
        )
        self.scheduler = optim.lr_scheduler.SequentialLR(
            self.optimizer,
            schedulers=[warmup_scheduler, cosine_scheduler],
            milestones=[self.config.warmup_steps],
        )

    def _validate(self):
        """Run validation and return the average Huber loss.

        Evaluates the model on the validation set without gradient computation.
        Supports both plain and BulkFormer sub-batching via
        :meth:`_forward_batch`.  MI weights are applied when present so the
        validation loss is comparable to the training objective.

        Returns:
            float: Mean Huber loss over all validation batches.
        """
        self.model.eval()
        val_loss = 0
        with torch.no_grad():
            for batch in self.val_loader:
                if self.has_bulkformer:
                    x, y, perturb_idx, _, cell_line_idx = batch
                    cell_line_idx = cell_line_idx.to(self.device)
                else:
                    x, y, perturb_idx, _ = batch
                    cell_line_idx = None
                x, y, perturb_idx = (
                    x.to(self.device),
                    y.to(self.device),
                    perturb_idx.to(self.device),
                )
                cell_x_outputs_val, *_ = self._forward_batch(
                    x,
                    y,
                    perturb_idx,
                    cell_line_idx,
                    domain_name=self.domain_name,
                    compound_mask=self.compound_mask,
                )

                if self.mi_weights is not None:
                    loss = (
                        self.loss_fn(cell_x_outputs_val, y) * self.mi_weights
                    ).mean()
                else:
                    loss = self.loss_fn(cell_x_outputs_val, y)

                val_loss += loss.item()

            return val_loss / len(self.val_loader)

    def _checkpoint(self, avg_loss):
        """Save the model checkpoint when validation loss improves.

        Compares ``avg_loss`` against the best loss seen so far and, if lower,
        serialises the full model state dict to :attr:`checkpoint_path`.

        Args:
            avg_loss (float): Current epoch's average validation loss.
        """
        if avg_loss < self.best_loss:
            self.best_loss = avg_loss
            torch.save(self.model.state_dict(), self.checkpoint_path)
