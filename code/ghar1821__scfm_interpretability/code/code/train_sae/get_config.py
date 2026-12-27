from dataclasses import asdict, dataclass
from typing import Optional, Type

from dictionary_learning.trainers.batch_top_k import BatchTopKSAE, BatchTopKTrainer

WARMUP_STEPS = 100
DECAY_START_FRACTION = 0.8


@dataclass
class BatchTopKTrainerConfig:
    activation_dim: int
    dict_size: int
    k: int
    steps: int
    layer: str
    lm_name: str
    submodule_name: str
    device: str
    trainer: Type
    dict_class: Type
    wandb_name: str
    lr: Optional[float] = None
    auxk_alpha: float = 1 / 32
    warmup_steps: int = WARMUP_STEPS
    decay_start: Optional[int] = None
    threshold_beta: float = 0.999
    threshold_start_step: int = 1000
    seed: Optional[int] = None


def get_trainer_config(
    activation_dim: int,
    dict_size: int,
    k: int,
    steps: int,
    layer: str,
    model_name: str,
    submodule_name: str,
    device: str,
    lr: Optional[float] = None,
    seed: Optional[int] = None,
    warmup_steps: int = WARMUP_STEPS,
    decay_start_fraction: float = DECAY_START_FRACTION,
) -> dict:
    decay_start = int(steps * decay_start_fraction)
    return asdict(
        BatchTopKTrainerConfig(
            activation_dim=activation_dim,
            dict_size=dict_size,
            k=k,
            steps=steps,
            layer=layer,
            lm_name=model_name,
            submodule_name=submodule_name,
            device=device,
            trainer=BatchTopKTrainer,
            dict_class=BatchTopKSAE,
            wandb_name=f"BatchTopKTrainer-{model_name}-{submodule_name}",
            lr=lr,
            warmup_steps=warmup_steps,
            decay_start=decay_start,
            seed=seed,
        )
    )
