import torch
import torch.nn as nn
from torchvision import models
import timm
from pathlib import Path
from peft import LoraConfig, inject_adapter_in_model

def _build_uni_v1():
    """Original MahmoodLab/UNI (UNI v1): ViT-L/16, 1024-d, GELU MLP."""
    return timm.create_model(
        "vit_large_patch16_224",
        img_size=224,
        patch_size=16,
        init_values=1e-5,
        num_classes=0,
        dynamic_img_size=True,
    )


def _build_uni2_h():
    """MahmoodLab/UNI2-h: ViT-H custom, 1536-d, patch_size=14, 8 reg tokens,
    SwiGLU MLP (mlp_ratio=5.33). Kwargs mirror EVA's `pathology/mahmood_uni2_h`
    registration (https://github.com/kaiko-ai/eva/blob/main/src/eva/vision/
    models/networks/backbones/pathology/mahmood.py).
    """
    return timm.create_model(
        "vit_large_patch14_224",  # placeholder; kwargs override architecture
        pretrained=False,
        img_size=224,
        patch_size=14,
        depth=24,
        num_heads=24,
        init_values=1e-5,
        embed_dim=1536,
        mlp_ratio=2.66667 * 2,
        num_classes=0,
        no_embed_class=True,
        mlp_layer=timm.layers.SwiGLUPacked,
        act_layer=torch.nn.SiLU,
        reg_tokens=8,
        dynamic_img_size=True,
    )


_UNI_BUILDERS = {
    "uni": _build_uni_v1,        # legacy ViT-L/16, 1024-d
    "uni2_h": _build_uni2_h,     # current default — UNI2-h, 1536-d
}


class UNI(nn.Module):
    """UNI image encoder wrapper.

    Defaults to `variant="uni2_h"` (UNI2-h, 1536-d, ViT-H custom) as of
    2026-05-15 migration. Pass `variant="uni"` to load the legacy UNI v1
    (ViT-L/16, 1024-d) — only useful for back-compat diagnostics; all new
    SIGMMA training uses UNI2-h.

    `feature_dim` is exposed so callers don't have to hardcode 1024 vs 1536.
    """

    def __init__(self, checkpoint_path=None, variant: str = "uni2_h"):
        super(UNI, self).__init__()
        if variant not in _UNI_BUILDERS:
            raise ValueError(
                f"Unknown UNI variant: {variant!r}; choose from {list(_UNI_BUILDERS)}"
            )
        self.variant = variant
        uni_model = _UNI_BUILDERS[variant]()
        self.feature_dim = int(uni_model.embed_dim)

        if checkpoint_path:
            uni_model.load_state_dict(
                torch.load(
                    Path(checkpoint_path, "pytorch_model.bin"), map_location="cpu"
                ),
                strict=True,
            )
        self.model = uni_model

    @torch.no_grad()
    def get_image_features(self, x):
        with torch.inference_mode():
            image_embedding = self.model(x)
        return image_embedding

    def forward(self, x):
        x = torch.nn.functional.interpolate(x, size=(224, 224), mode="bilinear", align_corners=False)
        return self.model(x)

def apply_lora_to_backbone(backbone: nn.Module, lora_cfg) -> nn.Module:
    """
    Inject LoRA adapters (in-place) into an image backbone's inner model, using
    HuggingFace peft. Works uniformly for any wrapper class in this module (UNI,
    H_optimus_zero, ResNet50, ...) that exposes the inner torch module as `.model`.

    The inner module's original type is preserved (no PeftModel wrapping), so
    native methods like `get_intermediate_layers` or `set_grad_checkpointing`
    remain callable.

    Base weights are frozen; only LoRA A/B matrices are left trainable. The
    appropriate `target_modules` depends on the backbone:
      - timm ViT family (UNI, H-optimus-0, ...):   ["qkv", "proj"] (attention)
                                                   + optional ["fc1", "fc2"] (mlp)
      - torchvision ResNet:                        ["conv1", "conv2", "conv3"]

    Args:
        backbone: an nn.Module wrapper exposing `.model` (the target to patch).
        lora_cfg: object (e.g. ml_collections ConfigDict) with attributes
                  r, alpha, dropout, target_modules, bias.

    Returns:
        The same `backbone` instance, with LoRA layers injected into `backbone.model`.
    """
    if not hasattr(backbone, "model") or not isinstance(backbone.model, nn.Module):
        raise AttributeError(
            f"apply_lora_to_backbone expected `.model` (nn.Module) on "
            f"{type(backbone).__name__}; cannot inject LoRA."
        )

    target_modules = list(getattr(lora_cfg, "target_modules", ["qkv", "proj"]))

    lora_config = LoraConfig(
        r=int(getattr(lora_cfg, "r", 16)),
        lora_alpha=int(getattr(lora_cfg, "alpha", 32)),
        lora_dropout=float(getattr(lora_cfg, "dropout", 0.0)),
        target_modules=target_modules,
        bias=str(getattr(lora_cfg, "bias", "none")),
    )
    # inject_adapter_in_model patches `backbone.model` in place under peft's
    # default adapter name "default" (peft >= 0.11 returns the bare model, not
    # a LoraModel wrapper). The original module's type is preserved so native
    # methods like `forward_features` / `set_grad_checkpointing` remain callable.
    inject_adapter_in_model(lora_config, backbone.model)

    for name, p in backbone.model.named_parameters():
        p.requires_grad = "lora_" in name

    return backbone

class H_optimus_zero(nn.Module):
    def __init__(self, checkpoint_path=None):
        super(H_optimus_zero, self).__init__()
        H_optimus_zero_model = timm.create_model("hf-hub:bioptimus/H-optimus-0", pretrained=True, init_values=1e-5, dynamic_img_size=False)

        if checkpoint_path:
            H_optimus_zero_model.load_state_dict(
                torch.load(
                    Path(checkpoint_path, "pytorch_model.bin"), map_location="cpu"
                ),
                strict=True,
            )
        self.model = H_optimus_zero_model

    @torch.no_grad()
    def get_image_features(self, x):
        x = torch.nn.functional.interpolate(x, size=(224, 224), mode="bilinear", align_corners=False)
        with torch.inference_mode():
            image_embedding = self.model(x)
        return image_embedding

    def forward(self, x):
        x = torch.nn.functional.interpolate(x, size=(224, 224), mode="bilinear", align_corners=False)
        x = self.model(x)
        return x

class ResNet50(nn.Module):
    def __init__(self):
        super(ResNet50, self).__init__()
        model = models.resnet50(weights=models.ResNet50_Weights.IMAGENET1K_V2)
        model.fc = nn.Identity()
        self.model = model

    @torch.no_grad()
    def get_image_features(self, x):
        with torch.inference_mode():
            image_embedding = self.model(x)
            image_embedding = image_embedding.flatten(1)
        return image_embedding

    def forward(self, x):
        x = self.model(x)
        x = x.flatten(1)
        return x