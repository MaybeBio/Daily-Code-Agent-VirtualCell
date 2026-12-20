"""Fine-tuning SpatialFormer for cell-pair (co-localisation) prediction.

Supported modes:

* ``"zero_shot"`` - evaluate the pretrained model without training;
* ``"probe"``     - train only the pair-classification head;
* ``"lora"``      - Low-Rank Adaptation of the encoder (``peft``);
* ``"full_tune"`` - train all parameters.

Example::

    from spatialformer.finetune import FineTune
    from spatialformer.checkpoint import load_config

    config = load_config("spatialformer/config/_config_fine_tune_probe.json")
    config["resume_from_local_checkpoint"] = "pair_input_checkpoint_5k"  # Hub name or local path
    ft = FineTune(config, sample_name="my_slide", fine_tune_mode="lora",
                  output_dir="runs/finetune")
    ft.train(None, train_loader, val_loader)     # loaders from sp.tl.embed_data(..., only_loader=True)
    metrics = ft.test(test_loader)
"""
import logging
import os
from typing import Any, Dict, Optional

import numpy as np
import pytorch_lightning as pl
import torch
import torch.nn as nn
from pytorch_lightning.callbacks import LearningRateMonitor, ModelCheckpoint
from torch import optim

from spatialformer.checkpoint import attention_variant, build_model, load_checkpoint
from spatialformer.model.Spaformer_pair import CosineWarmupScheduler, MaskedMSELoss, PairLoss
from spatialformer.utils import Lora, complete_masking

logger = logging.getLogger("Spatialformer")

FINE_TUNE_MODES = ("zero_shot", "probe", "lora", "full_tune")
LORA_TARGET_MODULES = ["qkv", "proj", "ffn1", "ffn2", "expand_conv", "conv_proj"]
LORA_MODULES_TO_SAVE = ["classifier_head", "pair_head", "MEloss", "Pairloss"]


class FTNetwork(pl.LightningModule):
    """Lightning module wrapping a pretrained SpatialFormer for pair classification.

    The fine-tuning loss combines the masked-token loss and the pair loss,
    weighted by learned uncertainties.

    Args:
        base_model: Pretrained :class:`~spatialformer.model.Spaformer`.
        fine_tune_mode: One of ``"zero_shot"``, ``"probe"``, ``"lora"``, ``"full_tune"``.
        outer_config: Fine-tuning configuration.
        rank, lora_alpha: LoRA hyper-parameters.
    """

    def __init__(self, base_model, fine_tune_mode, outer_config: dict = None, rank: int = 8, lora_alpha: int = 16):
        super().__init__()
        if fine_tune_mode not in FINE_TUNE_MODES:
            raise ValueError(f"fine_tune_mode must be one of {FINE_TUNE_MODES}, got {fine_tune_mode!r}")
        self.save_hyperparameters(ignore=['base_model', 'outer_config'])

        self.base_model = base_model
        if fine_tune_mode == "lora":
            self.lora = Lora(lora_config={"r": rank, "lora_alpha": lora_alpha,
                                          "target_modules": LORA_TARGET_MODULES,
                                          "modules_to_save": LORA_MODULES_TO_SAVE})
            self.base_model = self.lora.wrapper(self.base_model)
            self.base_model.token_type_embeddings.weight.requires_grad = False
            self.base_model.print_trainable_parameters()
        elif fine_tune_mode == "probe":
            for param in self.base_model.parameters():
                param.requires_grad = False
            for param in self.base_model.pair_head.parameters():
                param.requires_grad = True
            self.base_model.token_type_embeddings.weight.requires_grad = False
        elif fine_tune_mode == "full_tune":
            for param in self.base_model.parameters():
                param.requires_grad = True
            self.base_model.token_type_embeddings.weight.requires_grad = False

        self.MEloss = MaskedMSELoss(n_token=outer_config["n_tokens"] + outer_config["n_atokens"],
                                    cls_token=outer_config["cls_token"], sep_token=outer_config["sep_token"])
        self.Pairloss = PairLoss()
        self.lr = outer_config["lr"]

        from torchmetrics import AUROC, Accuracy, F1Score, Precision, Recall, Specificity

        def create_metrics():
            return nn.ModuleDict({
                'accuracy': Accuracy(task='binary'),
                'recall': Recall(task='binary'),
                'specificity': Specificity(task='binary'),
                'auroc': AUROC(task='binary'),
                'f1': F1Score(task='binary'),
                'prec': Precision(task='binary'),
            })

        self.train_metrics = create_metrics()
        self.val_metrics = create_metrics()

        self.fine_tune_mode = fine_tune_mode
        self.log_sigma_pair = nn.Parameter(torch.zeros(1))
        self.log_sigma_mlm = nn.Parameter(torch.zeros(1))
        self.log_sigma_spa = nn.Parameter(torch.zeros(1))
        self.outer_config = outer_config
        self.prediction_dir: Optional[str] = None
        self.test_results: Dict[str, float] = {}
        self._test_outputs = []

    # ------------------------------------------------------------------
    # Loading
    # ------------------------------------------------------------------
    @classmethod
    def load_from_checkpoint_with_merge(cls, checkpoint_path, base_model, fine_tune_mode, outer_config,
                                        rank=8, lora_alpha=16, device='cpu', strict=False):
        """Load a LoRA fine-tuned checkpoint and merge the adapters into the base model."""
        state_dict = load_checkpoint(checkpoint_path, map_location=device)["state_dict"]
        temp_model = cls(base_model, fine_tune_mode="lora", outer_config=outer_config,
                         rank=rank, lora_alpha=lora_alpha)
        fixed_state_dict = cls._fix_state_dict_for_loading(state_dict, temp_model.state_dict())
        missing, unexpected = temp_model.load_state_dict(fixed_state_dict, strict=strict)
        if missing:
            logger.info(f"Missing keys during load ({len(missing)}): {missing[:10]}")
        if unexpected:
            logger.info(f"Unexpected keys during load ({len(unexpected)}): {unexpected[:10]}")
        if fine_tune_mode == "lora":
            logger.info("Merging LoRA weights into the base model...")
            temp_model.base_model = temp_model.base_model.merge_and_unload()
        temp_model.to(device)
        temp_model.eval()
        return temp_model

    @staticmethod
    def _fix_state_dict_for_loading(loaded_state_dict, model_state_dict):
        """Map plain ``<module>.weight`` keys of ``modules_to_save`` onto the PEFT layout
        (``.original_module.`` and ``.modules_to_save.default.``)."""
        fixed_state_dict = {}
        model_keys = set(model_state_dict.keys())
        for key, value in loaded_state_dict.items():
            is_modules_to_save = any(pattern in key for pattern in LORA_MODULES_TO_SAVE)
            if is_modules_to_save and ".original_module." not in key and ".modules_to_save." not in key:
                parts = key.rsplit('.', 1)
                if len(parts) == 2:
                    base_key, param_name = parts
                    original_key = f"{base_key}.original_module.{param_name}"
                    saved_key = f"{base_key}.modules_to_save.default.{param_name}"
                    if original_key in model_keys:
                        fixed_state_dict[original_key] = value
                    if saved_key in model_keys:
                        fixed_state_dict[saved_key] = value
                    continue
            fixed_state_dict[key] = value
        return fixed_state_dict

    # ------------------------------------------------------------------
    # Training / validation
    # ------------------------------------------------------------------
    def forward(self, masked_indices, attention_mask, token_type_ids, sequence_length):
        return self.base_model(masked_indices, False, attention_mask, token_type_ids, sequence_length)

    def training_step(self, batch, batch_idx):
        output = self._compute_and_update(batch, "train")
        self.log("train_total_loss", output["total_loss"], on_step=True, on_epoch=True, prog_bar=True)
        self.log("train_pair_loss", output["pair_loss"], on_step=True, on_epoch=True)
        self.log("train_mlm_loss", output["mlm_loss"], on_step=True, on_epoch=True)
        for name, metric in self.train_metrics.items():
            self.log(f"train_{name}", metric, on_step=False, on_epoch=True, prog_bar=True)
        return output["total_loss"]

    def validation_step(self, batch, batch_idx):
        output = self._compute_and_update(batch, "val")
        self.log("val_total_loss", output["total_loss"], on_epoch=True, sync_dist=True, prog_bar=True)
        self.log("val_pair_loss", output["pair_loss"], on_epoch=True, sync_dist=True)
        for name, metric in self.val_metrics.items():
            self.log(f"val_{name}", metric, on_epoch=True, sync_dist=True, prog_bar=True)
        return output["total_loss"]

    def _compute_output(self, batch):
        cfg = self.outer_config
        batch = complete_masking(batch, cfg["masking_p"], cfg["n_tokens"], cfg["cls_token"],
                                 cfg["mask_token"], cfg["sep_token"], cfg["pad_token"])
        masked_indices = batch['masked_indices']
        real_indices = batch['indices']
        mask = batch['mask']
        predictions = self(masked_indices, batch['attention_mask'], batch["token_type_ids"], batch["sequence_length"])

        real_indices = torch.where(mask == cfg["mask_token"], real_indices,
                                   torch.tensor(-100, dtype=torch.long, device=self.device)).type(torch.int64)
        mlm_predictions = predictions['mlm_prediction'].view(-1, cfg["n_tokens"] + cfg["n_atokens"])
        MLM_loss = self.MEloss(mlm_predictions, real_indices.view(-1))

        pair_predictions = predictions['pair_prediction']
        pair_label = batch["pair_label"]
        Pair_loss = self.Pairloss(pair_predictions, pair_label)

        total_loss = torch.tensor(0.0, dtype=torch.float, device=self.device)
        total_loss += (torch.exp(-self.log_sigma_mlm[0]) * MLM_loss + self.log_sigma_mlm[0])
        total_loss += (torch.exp(-self.log_sigma_pair[0]) * Pair_loss + self.log_sigma_pair[0])
        return {
            "mlm_loss": MLM_loss,
            "pair_loss": Pair_loss,
            "spa_loss": 0,
            "total_loss": total_loss,
            "pair_logit": torch.argmax(pair_predictions, dim=1),
            "pair_positive_probs": torch.softmax(pair_predictions, dim=1)[:, 1],
        }

    def _move_batch(self, batch, keys):
        for key in keys:
            if key in batch and isinstance(batch[key], torch.Tensor):
                batch[key] = batch[key].to(self.device)
        return batch

    def _compute_and_update(self, batch, split) -> dict:
        batch = self._move_batch(batch, ["indices", "pair_label", "attention_mask", "token_type_ids", "sequence_length"])
        labels = batch["pair_label"]
        output = self._compute_output(batch)
        preds = output["pair_logit"]
        metric_set = self.train_metrics if split == "train" else self.val_metrics
        for name in ("accuracy", "recall", "specificity", "f1", "prec"):
            metric_set[name].update(preds, labels)
        metric_set['auroc'].update(output["pair_positive_probs"], labels)
        return output

    # ------------------------------------------------------------------
    # Testing
    # ------------------------------------------------------------------
    def on_test_epoch_start(self):
        self._test_outputs = []

    def test_step(self, batch, batch_idx):
        batch = self._move_batch(batch, ["indices", "pair_label", "attention_mask", "token_type_ids",
                                         "left_index", "right_index", "sequence_length"])
        _, pair_prob = self.base_model.get_embeddings(batch, [-1], True, False)
        self._test_outputs.append({
            "preds": torch.argmax(pair_prob, dim=1),
            "probs": pair_prob[:, 1].float(),
            "labels": batch["pair_label"],
            "left_index": batch["left_index"],
            "right_index": batch["right_index"],
        })

    def on_test_epoch_end(self):
        def gather(key):
            values = torch.cat([o[key] for o in self._test_outputs]) if self._test_outputs \
                else torch.empty(0, device=self.device)
            gathered = self.all_gather(values)
            return gathered.reshape(-1) if gathered.dim() > 1 else gathered

        preds, probs, labels = gather("preds").long(), gather("probs"), gather("labels").long()
        left_index, right_index = gather("left_index"), gather("right_index")

        TP = ((preds == 1) & (labels == 1)).sum().float()
        TN = ((preds == 0) & (labels == 0)).sum().float()
        FP = ((preds == 1) & (labels == 0)).sum().float()
        FN = ((preds == 0) & (labels == 1)).sum().float()
        acc = (TP + TN) / max(float(len(labels)), 1.0)
        recall = TP / (TP + FN) if (TP + FN) > 0 else torch.tensor(0.)
        specificity = TN / (TN + FP) if (TN + FP) > 0 else torch.tensor(0.)
        precision = TP / (TP + FP) if (TP + FP) > 0 else torch.tensor(0.)
        f1 = 2 * precision * recall / (precision + recall) if (precision + recall) > 0 else torch.tensor(0.)

        from sklearn.metrics import roc_auc_score
        y_true = labels.cpu().numpy()
        both_classes = len(np.unique(y_true)) == 2
        # ``test_auc`` is computed from the hard predictions (as in the manuscript);
        # ``test_auroc`` uses the predicted probabilities.
        auc_hard = roc_auc_score(y_true, preds.cpu().numpy()) if both_classes else float("nan")
        auc_prob = roc_auc_score(y_true, probs.float().cpu().numpy()) if both_classes else float("nan")

        results = {
            "test_accuracy": float(acc), "test_recall": float(recall), "test_precision": float(precision),
            "test_specificity": float(specificity), "test_f1": float(f1),
            "test_auc": float(auc_hard), "test_auroc": float(auc_prob),
        }
        for name, value in results.items():
            self.log(name, value, rank_zero_only=True)
        self.test_results = results

        if self.prediction_dir and self.trainer.is_global_zero:
            os.makedirs(self.prediction_dir, exist_ok=True)
            np.savez(os.path.join(self.prediction_dir, "test_predictions.npz"),
                     preds=preds.cpu().numpy(), probs=probs.float().cpu().numpy(), labels=y_true,
                     left_index=left_index.cpu().numpy(), right_index=right_index.cpu().numpy())
        self._test_outputs = []

    def configure_optimizers(self):
        optimizer = optim.AdamW(self.parameters(), lr=self.lr, weight_decay=0.1)
        lr_scheduler = CosineWarmupScheduler(optimizer,
                                             warmup=self.outer_config["warmup"],
                                             max_epochs=self.outer_config["max_epochs"])
        return [optimizer], [{'scheduler': lr_scheduler, 'interval': 'step'}]


class FineTune:
    """High-level fine-tuning / evaluation driver.

    Args:
        config: Fine-tuning configuration (see ``config/_config_fine_tune_probe.json``).
            ``config["resume_from_local_checkpoint"]`` must point to either a
            pretrained SpatialFormer checkpoint or a LoRA checkpoint produced by
            this class (detected from its content).
        sample_name: Name used for checkpoint files and the W&B run.
        radius: Neighbourhood radius used to build the pairs (for naming only).
        fine_tune_mode: ``"zero_shot"``, ``"probe"``, ``"lora"`` or ``"full_tune"``.
        wandb: Log to Weights & Biases.
        strategy: Lightning distributed strategy (``"auto"``, ``"ddp"``, ...).
        rank, lora_alpha: LoRA hyper-parameters.
        output_dir: Directory for checkpoints, logs and test predictions.
        precision: Lightning precision; defaults to ``"bf16-mixed"`` on GPUs
            supporting bf16 and ``"32-true"`` otherwise.
    """

    def __init__(self, config: dict = None, sample_name: str = None, radius: int = 30,
                 fine_tune_mode: str = "lora", wandb: bool = False, strategy: str = "auto",
                 rank: int = 8, lora_alpha: int = 16, output_dir: str = "spatialformer_finetune",
                 precision: Optional[str] = None):
        if fine_tune_mode not in FINE_TUNE_MODES:
            raise ValueError(f"fine_tune_mode must be one of {FINE_TUNE_MODES}, got {fine_tune_mode!r}")
        if not config.get("resume_from_local_checkpoint"):
            raise ValueError("config['resume_from_local_checkpoint'] must point to a checkpoint.")
        self.config = config
        self.sample_name = sample_name
        self.fold = None
        self.wandb = wandb
        self.radius = radius
        self.strategy = strategy
        self.total_steps = config["total_step"]
        self.fine_tune_mode = fine_tune_mode
        self.rank = rank
        self.lora_alpha = lora_alpha
        self.output_dir = output_dir
        os.makedirs(self.output_dir, exist_ok=True)
        if precision is None:
            precision = "bf16-mixed" if torch.cuda.is_available() and torch.cuda.is_bf16_supported() else "32-true"
        self.precision = precision
        self.device = torch.device("cuda" if torch.cuda.is_available() else "cpu")

        ckpt_path = config["resume_from_local_checkpoint"]
        checkpoint = load_checkpoint(ckpt_path)
        hparams = checkpoint.get("hyper_parameters", {}) or {}
        if "fine_tune_mode" in hparams:
            # A checkpoint written by this class (e.g. the released LoRA models)
            logger.info("Loading a fine-tuned (LoRA) checkpoint.")
            self.lora_ckp_path = ckpt_path
            variant = config.get("attention_variant") or ("flash" if config.get("use_flash_attn") else "standard")
            base_model = build_model(config, use_flash_attn=config.get("use_flash_attn", False),
                                     attention_variant=variant)
            self.probe_model = FTNetwork.load_from_checkpoint_with_merge(
                checkpoint_path=ckpt_path, base_model=base_model, fine_tune_mode=fine_tune_mode,
                outer_config=config, rank=rank, lora_alpha=lora_alpha, device=self.device, strict=False)
        else:
            logger.info("Loading a pretrained SpatialFormer checkpoint.")
            base_model = build_model(config, use_flash_attn=config.get("use_flash_attn", False),
                                     attention_variant=attention_variant(checkpoint))
            base_model.load_state_dict(checkpoint["state_dict"])
            base_model.input_type = "pair"
            base_model.to(self.device)
            self.probe_model = FTNetwork(base_model, fine_tune_mode=fine_tune_mode, outer_config=config,
                                         rank=rank, lora_alpha=lora_alpha)
        del checkpoint

        self.gpus = torch.cuda.device_count()
        self.num_nodes = int(os.environ.get('SLURM_JOB_NUM_NODES', 1))
        self.trainer = None

    def make_callback(self):
        return [
            ModelCheckpoint(
                dirpath=os.path.join(self.output_dir, "checkpoints"),
                filename=f"{{step:07d}}-{{train_total_loss:.4f}}_{self.sample_name}_{self.fold}_{self.radius}_"
                         f"{self.fine_tune_mode}_{self.total_steps}",
                every_n_train_steps=500,
                save_weights_only=True,
                save_top_k=-1,
                monitor='train_total_loss',
                save_on_train_epoch_end=False,
            ),
            LearningRateMonitor(logging_interval="step"),
        ]

    def set_trainer(self):
        logger_ = None
        if self.wandb:
            from pytorch_lightning.loggers import WandbLogger
            logger_ = WandbLogger(project="Spaformer",
                                  name=f"fine_tune_{self.radius}_{self.sample_name}_{self.fold}_"
                                       f"{self.fine_tune_mode}_{self.total_steps}",
                                  log_model="all", save_dir=self.output_dir)
        self.trainer = pl.Trainer(
            accelerator="auto",
            devices=self.gpus if self.gpus > 0 else "auto",
            val_check_interval=0.1,
            max_steps=self.config["total_step"],
            default_root_dir=self.output_dir,
            num_sanity_val_steps=0,
            callbacks=self.make_callback(),
            log_every_n_steps=50,
            logger=logger_ if logger_ is not None else False,
            precision=self.precision,
            strategy=self.strategy,
            num_nodes=self.num_nodes,
            gradient_clip_val=1,
            accumulate_grad_batches=self.config['accumulate_grad_batches'],
        )

    def train(self, fold, train_dataloader, val_dataloader):
        """Fine-tune on ``train_dataloader`` (validated on ``val_dataloader``)."""
        self.fold = fold
        self.set_trainer()
        self.trainer.fit(self.probe_model, train_dataloader, val_dataloader)
        return self.probe_model

    def test(self, test_dataloader):
        """Evaluate pair prediction; returns a list with one dict of test metrics."""
        self.set_trainer()
        self.probe_model.eval()
        self.probe_model.prediction_dir = os.path.join(self.output_dir, "predictions")
        with torch.no_grad():
            self.trainer.test(self.probe_model, test_dataloader)
        return [dict(self.probe_model.test_results)]
