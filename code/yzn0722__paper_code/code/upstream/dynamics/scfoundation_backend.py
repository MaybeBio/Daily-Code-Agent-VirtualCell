"""Exact noncausal encoder attention via installed FlashAttention, preserving model parameters."""
import types
import torch
import torch.nn as nn
import torch.nn.functional as F


def enable_flash_encoder(model):
    """Install the inference-only packed attention path used in the benchmark."""
    from flash_attn.flash_attn_interface import flash_attn_unpadded_qkvpacked_func

    def forward(self, src, src_mask=None, src_key_padding_mask=None, **kwargs):
        pad = src_key_padding_mask
        if (src_mask is not None or kwargs.get("is_causal", False) or self.training
                or torch.is_grad_enabled() or pad is None or pad.dtype != torch.bool):
            raise ValueError("Expected evaluation mode and a boolean padding mask")
        good = ~pad
        lengths = good.sum(1, dtype=torch.int32)
        cu = F.pad(lengths.cumsum(0, dtype=torch.int32), (1, 0))
        maximum = int(lengths.max())

        def attn(x):
            mha = self.self_attn
            b, n, d = x.shape
            heads = mha.num_heads
            hd = d // heads
            packed = F.linear(x, mha.in_proj_weight, mha.in_proj_bias).view(b, n, 3, heads, hd)
            output = flash_attn_unpadded_qkvpacked_func(
                packed[good].contiguous(), cu, maximum, 0., softmax_scale=hd**-.5,
                causal=False, deterministic=True)
            full = torch.zeros((b, n, d), device=x.device, dtype=output.dtype)
            full[good] = output.reshape(-1, d)
            return self.dropout1(F.linear(full, mha.out_proj.weight, mha.out_proj.bias))

        def ff(x):
            return self.dropout2(self.linear2(self.dropout(self.activation(self.linear1(x)))))

        if self.norm_first:
            x = src + attn(self.norm1(src))
            return x + ff(self.norm2(x))
        x = self.norm1(src + attn(src))
        return self.norm2(x + ff(x))

    layers = model.encoder.transformer_encoder
    for layer in layers:
        mha = layer.self_attn
        if (layer.training or not mha.batch_first or not mha._qkv_same_embed_dim
                or mha.bias_k is not None or mha.bias_v is not None or mha.add_zero_attn):
            raise ValueError("Unsupported encoder attention configuration")
        layer.forward = types.MethodType(forward, layer)
    return len(layers)


def init_weights_xavier_normal(model):
    """Initialize model weights with Xavier/Glorot normal distribution."""

    def _init_fn(m):
        if isinstance(m, nn.MultiheadAttention):
            # Packed QKV parameters are not child Linear modules.
            if m.in_proj_weight is not None:
                nn.init.xavier_normal_(m.in_proj_weight, gain=1.0)
            else:
                for weight in (m.q_proj_weight, m.k_proj_weight, m.v_proj_weight):
                    nn.init.xavier_normal_(weight, gain=1.0)
            if m.in_proj_bias is not None:
                nn.init.zeros_(m.in_proj_bias)
            for bias in (m.bias_k, m.bias_v):
                if bias is not None:
                    nn.init.zeros_(bias)
        elif isinstance(m, nn.Linear):
            nn.init.xavier_normal_(m.weight, gain=1.0)
            if m.bias is not None:
                nn.init.zeros_(m.bias)
        elif isinstance(m, nn.LayerNorm):
            nn.init.ones_(m.weight)
            nn.init.zeros_(m.bias)
        elif isinstance(m, nn.Embedding):
            nn.init.xavier_normal_(m.weight, gain=1.0)
        elif hasattr(m, "weight") and hasattr(m.weight, "data"):
            if m.weight.ndim >= 2:
                nn.init.xavier_normal_(m.weight, gain=1.0)
            if hasattr(m, "bias") and m.bias is not None:
                nn.init.zeros_(m.bias)

    model.apply(_init_fn)
    print("  [INFO] Applied Xavier/Glorot normal initialization to all weights")
    return model
