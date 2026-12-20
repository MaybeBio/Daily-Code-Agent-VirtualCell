"""Helpers for building SpatialFormer models and loading released checkpoints."""
import json
import logging
import os
from typing import Any, Dict, Optional

import torch

logger = logging.getLogger("Spatialformer")

PKG_ROOT = os.path.dirname(os.path.abspath(__file__))
DEFAULT_CONFIG_PATH = os.path.join(PKG_ROOT, "config", "_config_train_large_pair.json")

# Vocabulary sizes (n_tokens + n_atokens) before and after the Xenium 5k panel
# was added to the pre-training corpus.
VOCAB_SIZE_BEFORE_5K = 1950
VOCAB_SIZE_5K = 6065

# Released checkpoints on the Hugging Face Hub (name -> file in the repository).
HF_REPO_ID = "TerminatorJ/SpatialFormer"
RELEASED_CHECKPOINTS = {
    # pre-trained on 71 Xenium slides, 6,036-gene vocabulary (recommended)
    "single_input_checkpoint_5k": "single_input_checkpoint_5k.ckpt",
    "pair_input_checkpoint_5k": "pair_input_checkpoint_5k.ckpt",
    # legacy pre-trained models, 1,922-gene vocabulary (adapted on load)
    "single_input": "legacy/single_input.ckpt",
    "61slides": "legacy/61slides.ckpt",
    "lung_paired": "legacy/lung_paired.ckpt",
    "VUILD102LF": "legacy/VUILD102LF.ckpt",
    # pair model fine-tuned with LoRA for co-localisation on Vizgen MERFISH slides
    "lora_merfish_lung_10k": "lora/merfish_lung_10k.ckpt",
    "lora_merfish_lung_100k": "lora/merfish_lung_100k.ckpt",
    "lora_merfish_breast_10k": "lora/merfish_breast_10k.ckpt",
    "lora_merfish_breast_100k": "lora/merfish_breast_100k.ckpt",
    "lora_merfish_colon_10k": "lora/merfish_colon_10k.ckpt",
    "lora_merfish_colon_100k": "lora/merfish_colon_100k.ckpt",
}


def load_config(config_path: Optional[str] = None) -> Dict[str, Any]:
    """Load a model/training configuration (JSON)."""
    with open(config_path or DEFAULT_CONFIG_PATH, "r") as f:
        return json.load(f)


def resolve_checkpoint(checkpoint: str, cache_dir: Optional[str] = None,
                       revision: Optional[str] = None) -> str:
    """Return a local path for ``checkpoint``, downloading it from the Hub if needed.

    ``checkpoint`` may be a local path, the name of a released model (see
    :data:`RELEASED_CHECKPOINTS`, e.g. ``"single_input_checkpoint_5k"``) or
    ``"hf://<repo_id>/<path/in/repo>"``. Downloads go to the Hugging Face cache
    (``~/.cache/huggingface`` or ``$HF_HOME``) unless ``cache_dir`` is given, and
    are re-used on later calls.
    """
    if os.path.exists(checkpoint):
        return checkpoint
    if checkpoint.startswith("hf://"):
        parts = checkpoint[len("hf://"):].split("/", 2)
        if len(parts) != 3:
            raise ValueError(f"Expected hf://<user>/<repo>/<path/in/repo>, got {checkpoint!r}")
        repo_id, filename = "/".join(parts[:2]), parts[2]
    else:
        name = checkpoint[:-len(".ckpt")] if checkpoint.endswith(".ckpt") else checkpoint
        if name not in RELEASED_CHECKPOINTS:
            raise FileNotFoundError(
                f"Checkpoint not found: {checkpoint!r}. Give a path to a .ckpt file, "
                f"hf://<repo>/<file>, or one of the released models: "
                f"{', '.join(RELEASED_CHECKPOINTS)}")
        repo_id, filename = HF_REPO_ID, RELEASED_CHECKPOINTS[name]
    try:
        from huggingface_hub import hf_hub_download
    except ImportError as e:  # pragma: no cover
        raise ImportError("Downloading checkpoints requires `pip install huggingface_hub`.") from e
    logger.info(f"Downloading {filename} from https://huggingface.co/{repo_id}")
    return hf_hub_download(repo_id, filename, cache_dir=cache_dir, revision=revision)


def load_checkpoint(path: str, map_location="cpu") -> Dict[str, Any]:
    """Load a PyTorch Lightning checkpoint from a path, a released-model name or an ``hf://`` URL.

    PyTorch >= 2.6 defaults to ``weights_only=True``, which cannot read the
    metadata stored in Lightning checkpoints. Only load checkpoints from
    sources you trust (e.g. the official SpatialFormer releases).
    """
    path = resolve_checkpoint(path)
    try:
        return torch.load(path, map_location=map_location, weights_only=False)
    except TypeError:  # PyTorch < 1.13 has no ``weights_only`` argument
        return torch.load(path, map_location=map_location)


def trained_with_flash_attn(checkpoint: Dict[str, Any]) -> bool:
    """Whether a checkpoint was trained with the FlashAttention kernels."""
    hparams = checkpoint.get("hyper_parameters", {}) or {}
    if "use_flash_attn" in hparams:
        return bool(hparams["use_flash_attn"])
    outer = hparams.get("outer_config", {}) or {}
    return bool(outer.get("use_flash_attn", False))


def attention_variant(checkpoint: Dict[str, Any]) -> str:
    """Attention parameterisation a checkpoint was trained with.

    The FlashAttention and the standard attention implementations split the
    ``qkv`` projection differently and use a different softmax scale, so a
    checkpoint must be run with the parameterisation it was trained with.

    Returns:
        ``"flash"`` or ``"standard"``.
    """
    return "flash" if trained_with_flash_attn(checkpoint) else "standard"


def extend_state_dict(model_state: Dict[str, torch.Tensor],
                      ckpt_state: Dict[str, torch.Tensor],
                      old_size: int = VOCAB_SIZE_BEFORE_5K,
                      new_size: int = VOCAB_SIZE_5K) -> Dict[str, torch.Tensor]:
    """Adapt a checkpoint trained with the small (pre-5k) vocabulary.

    Vocabulary-sized tensors are copied into the first ``old_size`` rows of
    the (freshly initialised) larger tensors. Parameters that do not exist in
    the old checkpoint or whose shape changed keep their initial values.
    """
    new_state = {}
    for key, new_param in model_state.items():
        new_param = new_param.detach().cpu().clone()
        if key in ckpt_state:
            old_param = ckpt_state[key].detach().cpu()
            if old_param.shape == new_param.shape:
                new_state[key] = old_param.clone()
            elif old_param.dim() >= 1 and old_param.shape[0] == old_size and new_param.shape[0] == new_size:
                logger.debug(f"[EXTEND] {key}: {tuple(old_param.shape)} -> {tuple(new_param.shape)}")
                new_param[:old_size] = old_param
                new_state[key] = new_param
            else:
                logger.debug(f"[SHAPE MISMATCH] {key}: {tuple(old_param.shape)} -> {tuple(new_param.shape)}")
                new_state[key] = new_param
        else:
            logger.debug(f"[NEW] {key}")
            new_state[key] = new_param
    return new_state


def prepare_extended_checkpoint(model, ckpt_path: str,
                                old_size: int = VOCAB_SIZE_BEFORE_5K,
                                new_size: int = VOCAB_SIZE_5K) -> str:
    """Write ``<ckpt>_extended.ckpt`` that can resume training with the 5k vocabulary.

    The optimizer state is rebuilt for the new parameter count and the
    learning-rate schedulers are reset.
    """
    ckpt = load_checkpoint(ckpt_path)
    model.cpu()
    ckpt["state_dict"] = extend_state_dict(model.state_dict(), ckpt["state_dict"], old_size, new_size)

    total_params = sum(1 for _ in model.parameters())
    settings = {"lr": 0.001, "betas": (0.9, 0.999), "eps": 1e-08, "weight_decay": 0,
                "amsgrad": False, "initial_lr": 0.001}
    if ckpt.get("optimizer_states"):
        groups = ckpt["optimizer_states"][0].get("param_groups") or []
        if groups:
            settings.update({k: v for k, v in groups[0].items() if k != "params"})
    settings["params"] = list(range(total_params))
    ckpt["optimizer_states"] = [{"state": {}, "param_groups": [settings]}]
    if "lr_schedulers" in ckpt:
        ckpt["lr_schedulers"] = []

    new_ckpt_path = ckpt_path.replace(".ckpt", "_extended.ckpt")
    torch.save(ckpt, new_ckpt_path)
    logger.info(f"Saved extended checkpoint to {new_ckpt_path}")
    return new_ckpt_path


def build_model(config: Dict[str, Any], use_flash_attn: bool = False,
                attention_variant: Optional[str] = None, seed: int = 42):
    """Instantiate an (untrained) :class:`~spatialformer.model.Spaformer` from a config."""
    import pytorch_lightning as pl

    from spatialformer.model import Spaformer

    pl.seed_everything(seed, verbose=False)
    return Spaformer(
        dim_model=config['dim_model'],
        nheads=config['nheads'],
        nlayers=config['nlayers'],
        dropout=config['dropout'],
        masking_p=config['masking_p'],
        n_tokens=config['n_tokens'],
        n_atokens=config['n_atokens'],
        warmup=config['warmup'],
        use_flash_attn=use_flash_attn,
        attention_variant=attention_variant,
        lr=config['lr'],
        max_epochs=config['max_epochs'],
        mask_way=config['mask_way'],
        outer_config=config,
    )


def load_model(checkpoint_path: str,
               mode: str = "single",
               config_path: Optional[str] = None,
               use_flash_attn: bool = False,
               device: Optional[str] = None,
               resume_before_5k: Optional[bool] = None,
               match_training_attention: bool = True):
    """Load a pretrained SpatialFormer model for inference.

    Args:
        checkpoint_path: Path to a ``.ckpt`` file, the name of a released model
            (e.g. ``"single_input_checkpoint_5k"``; downloaded from the Hugging
            Face Hub and cached) or ``"hf://<repo>/<file>"``.
        mode: ``"single"`` (one cell per sequence) or ``"pair"`` (two cells).
        config_path: Model configuration; defaults to the packaged config.
        use_flash_attn: Use FlashAttention kernels (requires ``flash-attn``
            and a supported GPU).
        device: Torch device; defaults to CUDA when available.
        resume_before_5k: Adapt a checkpoint trained before the 5k panel was
            added. ``None`` detects this from the vocabulary size.
        match_training_attention: Run the attention with the parameterisation
            of the training run (recommended), so the outputs do not depend on
            whether FlashAttention is used.

    Returns:
        The model in evaluation mode on ``device``.
    """
    if mode not in ("single", "pair"):
        raise ValueError(f"mode must be 'single' or 'pair', got {mode!r}")
    device = torch.device(device) if device is not None else torch.device("cuda" if torch.cuda.is_available() else "cpu")
    config = load_config(config_path)
    config["embedding_path"] = None  # use the packaged spatial embeddings
    checkpoint = load_checkpoint(checkpoint_path)
    state_dict = checkpoint["state_dict"]

    variant = None
    if match_training_attention:
        variant = attention_variant(checkpoint)
        logger.info(f"Checkpoint trained with {'FlashAttention' if variant == 'flash' else 'standard attention'}.")

    model = build_model(config, use_flash_attn=use_flash_attn, attention_variant=variant)

    vocab_rows = state_dict["embeddings.weight"].shape[0]
    if resume_before_5k is None:
        resume_before_5k = vocab_rows == VOCAB_SIZE_BEFORE_5K
    if resume_before_5k:
        logger.info("Adapting a checkpoint trained before the Xenium 5k panel (1,950-token vocabulary).")
        state_dict = extend_state_dict(model.state_dict(), state_dict)

    model.load_state_dict(state_dict)
    model.input_type = mode
    model.eval()
    model.to(device)
    return model
