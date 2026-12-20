from typing import Optional
import logging

import torch
import torch.nn as nn
import torch.nn.functional as F
from torch import Tensor

from .layer_modules import DropPath, ScaleBiasLayer
from .masked_batchnorm import MaskedBatchNorm1d
from .masked_conv import MaskedConv1d

logger = logging.getLogger("Spatialformer")

# FlashAttention is optional. When it is not installed, the standard attention
# implementation (``AltAttention``) is used.
try:
    from flash_attn import flash_attn_func, flash_attn_varlen_func
    _FLASH_ATTN_AVAILABLE = True
except ImportError:
    flash_attn_func = flash_attn_varlen_func = None
    _FLASH_ATTN_AVAILABLE = False


def get_act_fn(activation):
    if activation == 'swish':
        return nn.SiLU()
    elif activation == 'silu':
        return nn.SiLU()
    elif activation == 'gelu':
        return nn.GELU()
    elif activation == 'relu':
        return nn.ReLU()
    elif activation == 'mish':
        return nn.Mish()
    elif activation == 'prelu':
        return nn.PReLU()
    elif activation == 'elu':
        return nn.ELU()
    else:
        raise NotImplementedError(f"Unsupported activation: {activation}")

class GLU(nn.Module):
    def __init__(self, dim: int, activation: str = 'sigmoid') -> None:
        super(GLU, self).__init__()
        self.dim = dim
        self.activation = get_act_fn(activation)

    def forward(self, inputs: Tensor) -> Tensor:
        outputs, gate = inputs.chunk(2, dim=self.dim)
        return outputs * self.activation(gate)

class Mlp(nn.Module):
    def __init__(
        self,
        dim: int = 512,
        expand: int = 4,
        dropout: float = 0.1,
        bias : bool = True,
        activation: str = 'gelu'
    ) -> None:
        super(Mlp, self).__init__()

        self.ffn1 = nn.Linear(dim, dim * expand, bias=bias)
        self.act = get_act_fn(activation)
        self.do1 = nn.Dropout(p=dropout)
        self.ffn2 = nn.Linear(dim * expand, dim, bias=bias)
        # self.do2 = nn.Dropout(p=dropout)

    def forward(self, x):
        x = self.ffn1(x)
        x = self.act(x)
        x = self.do1(x)
        x = self.ffn2(x)
        # x = self.do2(x)

        return x

class GLUMlp(nn.Module):
    def __init__(
        self,
        dim: int = 512,
        expand: int = 4,
        dropout: float = 0.1,
        bias : bool = True,
        activation: str = 'gelu'
    ) -> None:
        super(GLUMlp, self).__init__()

        self.ffn1 = nn.Linear(dim, dim * expand, bias=bias)
        self.glu = GLU(dim=-1, activation=activation)
        self.do1 = nn.Dropout(p=dropout)
        self.ffn2 = nn.Linear(dim * expand // 2, dim, bias=bias)
        # self.do2 = nn.Dropout(p=dropout)

    def forward(self, x):
        x = self.ffn1(x)
        x = self.glu(x)
        x = self.do1(x)
        x = self.ffn2(x)
        # x = self.do2(x)

        return x


class MaskedSoftmax(nn.Module):
    def __init__(self, dim, **kwargs):
        super().__init__(**kwargs)
        self.dim = dim
        # self.softmax = nn.Softmax(self.dim)

    def forward(self, inputs, mask=None):
        if mask is not None:
            # Since mask is 1.0 for positions we want to keep and 0.0 for masked
            # positions, this operation will create a tensor which is 0.0 for
            # positions we want to attend and -1e.9 for masked positions.
            # adder = (1.0 - mask.to(inputs.dtype)) * (
            #     torch.finfo(inputs.dtype).min
            # )

            # Since we are adding it to the raw scores before the softmax, this
            # is effectively the same as removing these entirely.
            # inputs += adder
                inputs = inputs.masked_fill(~mask, torch.finfo(inputs.dtype).min)
        return F.softmax(inputs, dim=self.dim)#, dtype=torch.float32)

    
ATTENTION_VARIANTS = (None, "standard", "flash")


def _check_variant(attention_variant):
    if attention_variant not in ATTENTION_VARIANTS:
        raise ValueError(f"attention_variant must be one of {ATTENTION_VARIANTS}, got {attention_variant!r}")


class AltAttention(nn.Module):
    """Multi-head self-attention with an additive (ALiBi) bias.

    The two attention implementations of SpatialFormer were trained with a
    different parameterisation:

    * ``"standard"`` (this class): the ``qkv`` projection is split per head
      as ``[q_h, k_h, v_h]`` and scores are scaled by ``dim ** -0.5``;
    * ``"flash"`` (:class:`FlashAttentionV2ALiBiWithMask`): the projection is
      split as ``[q, k, v]`` over all heads and scores are scaled by
      ``head_dim ** -0.5``.

    Args:
        dim: Model dimension.
        num_heads: Number of attention heads.
        dropout: Dropout applied to the attention probabilities.
        attention_variant: Parameterisation of the weights (``"standard"`` or
            ``"flash"``). ``None`` means ``"standard"``. Setting ``"flash"``
            runs a FlashAttention-trained checkpoint without FlashAttention.
    """

    def __init__(self, dim=256, num_heads=4, dropout=0, attention_variant=None, **kwargs):
        super().__init__(**kwargs)
        _check_variant(attention_variant)
        self.dim = dim
        self.attn_score = None
        self.num_heads = num_heads
        self.head_dim = dim // num_heads
        self.attention_variant = attention_variant or "standard"
        self.scale = self.head_dim ** -0.5 if self.attention_variant == "flash" else self.dim ** -0.5
        self.qkv = nn.Linear(dim, 3 * dim, bias=True)
        self.attn_drop = nn.Dropout(dropout)
        self.proj = nn.Linear(dim, dim, bias=True)

    def _split_qkv(self, inputs):
        B, L = inputs.shape[0], inputs.shape[1]
        qkv = self.qkv(inputs)
        if self.attention_variant == "flash":
            q, k, v = qkv.reshape(B, L, 3, self.num_heads, self.head_dim).unbind(dim=2)  # B x L x H x D/H
            return q.permute(0, 2, 1, 3), k.permute(0, 2, 1, 3), v.permute(0, 2, 1, 3)
        qkv = qkv.view(B, L, self.num_heads, 3 * self.head_dim).permute(0, 2, 1, 3)
        return qkv.split([self.head_dim] * 3, dim=-1)  # B x H x L x D/H

    def forward(self, inputs, mask=None, alibi_bias=None):
        q, k, v = self._split_qkv(inputs)
        if mask is not None:
            mask = mask[:, None, None, :]  # B x 1 x 1 x L

        attn = torch.matmul(q, k.permute(0, 1, 3, 2)) * self.scale
        if alibi_bias is not None:
            attn = attn.type_as(alibi_bias)
            attn += alibi_bias
        attn = MaskedSoftmax(dim=-1)(attn, mask=mask)
        self.attn_score = attn
        attn = self.attn_drop(attn)

        x = attn @ v  # B x H x L x D/H
        x = x.permute(0, 2, 1, 3).reshape(-1, inputs.shape[1], self.dim)
        return self.proj(x)


class FlashAttentionV2ALiBiWithMask(nn.Module):
    """FlashAttention-2 self-attention with ALiBi and padding-mask support.

    Inputs in ``float32`` are cast to ``bfloat16`` (or ``float16`` on GPUs
    without bf16 support) for the attention kernel and cast back afterwards,
    so the module can be used in full-precision inference.

    Args:
        dim: Model dimension.
        num_heads: Number of attention heads.
        dropout: Attention dropout (applied only in the un-padded code path).
        attention_variant: Parameterisation of the weights (see
            :class:`AltAttention`). ``None`` means ``"flash"``.
    """

    def __init__(self, dim, num_heads, dropout=0.0, attention_variant=None):
        super().__init__()
        _check_variant(attention_variant)
        if not _FLASH_ATTN_AVAILABLE:
            raise ImportError(
                "use_flash_attn=True requires the `flash-attn` package. Install it "
                "(see the README) or set use_flash_attn=False."
            )
        assert dim % num_heads == 0
        self.num_heads = num_heads
        self.head_dim = dim // num_heads
        self.attn_score = None
        self.attention_variant = attention_variant or "flash"
        # None -> FlashAttention default (head_dim ** -0.5)
        self.softmax_scale = dim ** -0.5 if self.attention_variant == "standard" else None

        self.qkv = nn.Linear(dim, dim * 3, bias=True)
        self.proj = nn.Linear(dim, dim, bias=True)
        self.dropout = dropout
        self.register_buffer(
            '_alibi_slopes_base',
            self._build_alibi_slopes(num_heads),
            persistent=False
        )

    def _build_alibi_slopes(self, num_heads):
        def get_slopes(n):
            def get_slopes_power_of_2(n):
                start = 2 ** (-(2 ** -(torch.log2(torch.tensor(n, dtype=torch.float32)) - 3)))
                return start * torch.pow(start, torch.arange(n, dtype=torch.float32))

            if n & (n - 1) == 0:
                return get_slopes_power_of_2(n)
            closest_power_of_2 = 2 ** int(torch.log2(torch.tensor(n, dtype=torch.float32)).floor())
            return torch.cat([
                get_slopes_power_of_2(closest_power_of_2),
                get_slopes(2 * closest_power_of_2)[0::2][:n - closest_power_of_2]
            ])
        return get_slopes(num_heads)

    def _get_alibi_slopes(self, batch_size):
        """Expand slopes to the batch size: (num_heads,) -> (B, num_heads), float32."""
        return self._alibi_slopes_base.float().unsqueeze(0).expand(batch_size, -1).contiguous()

    @staticmethod
    def _kernel_dtype():
        if torch.cuda.is_available() and not torch.cuda.is_bf16_supported():
            return torch.float16
        return torch.bfloat16

    def forward(self, x, mask=None, alibi_bias=None):
        """
        Args:
            x: (B, N, C) input tensor.
            mask: (B, N) boolean mask where True = valid token, False = padding.
            alibi_bias: Unused; ALiBi is applied through per-head slopes.

        Returns:
            (B, N, C) output tensor.
        """
        B, N, C = x.shape
        if self.attention_variant == "standard":
            qkv = self.qkv(x).view(B, N, self.num_heads, 3 * self.head_dim)
            q, k, v = qkv.split([self.head_dim] * 3, dim=-1)
        else:
            q, k, v = self.qkv(x).reshape(B, N, 3, self.num_heads, self.head_dim).unbind(dim=2)
        q, k, v = q.contiguous(), k.contiguous(), v.contiguous()
        out_dtype = q.dtype
        if q.dtype not in (torch.float16, torch.bfloat16):
            kernel_dtype = self._kernel_dtype()
            q, k, v = q.to(kernel_dtype), k.to(kernel_dtype), v.to(kernel_dtype)

        if mask is None:
            attn_output = flash_attn_func(
                q, k, v,
                dropout_p=self.dropout if self.training else 0.0,
                softmax_scale=self.softmax_scale,
                causal=False,
                alibi_slopes=self._get_alibi_slopes(B),
            )
        else:
            attn_output = self._forward_with_mask(q, k, v, mask, B, N)

        attn_output = attn_output.to(out_dtype).reshape(B, N, C)
        return self.proj(attn_output)

    def _forward_with_mask(self, q, k, v, mask, B, N):
        """Masked attention through the variable-length (un-padded) kernel."""
        if mask.dtype != torch.bool:
            mask = mask.bool()
        seqlens = mask.sum(dim=1).to(torch.int32)
        max_seqlen = seqlens.max().item()
        cu_seqlens = torch.zeros(B + 1, dtype=torch.int32, device=q.device)
        cu_seqlens[1:] = seqlens.cumsum(dim=0)

        q_flat = q.reshape(B * N, self.num_heads, self.head_dim)
        k_flat = k.reshape(B * N, self.num_heads, self.head_dim)
        v_flat = v.reshape(B * N, self.num_heads, self.head_dim)
        mask_flat = mask.reshape(B * N)

        attn_output_unpad = flash_attn_varlen_func(
            q_flat[mask_flat], k_flat[mask_flat], v_flat[mask_flat],
            cu_seqlens_q=cu_seqlens,
            cu_seqlens_k=cu_seqlens,
            max_seqlen_q=max_seqlen,
            max_seqlen_k=max_seqlen,
            dropout_p=0.0,
            softmax_scale=self.softmax_scale,
            causal=False,
            alibi_slopes=self._get_alibi_slopes(B),
        )
        attn_output = torch.zeros(B * N, self.num_heads, self.head_dim, dtype=q.dtype, device=q.device)
        attn_output[mask_flat] = attn_output_unpad
        return attn_output.reshape(B, N, self.num_heads, self.head_dim)


class AltBlock(nn.Module):
    def __init__(self, dim=256, num_heads=4, expand=4, attn_dropout=0.2, mlp_dropout=0.2, drop_path=0., activation='gelu', prenorm=True, flash_attn=False, attention_variant=None, **kwargs):
        super().__init__(**kwargs)
        self.flash_attn = flash_attn
        self.norm1 = nn.LayerNorm(dim)
        if not flash_attn:
            self.self_attn = AltAttention(dim=dim, num_heads=num_heads, dropout=attn_dropout, attention_variant=attention_variant)
        else:
            self.self_attn = FlashAttentionV2ALiBiWithMask(dim=dim, num_heads=num_heads, dropout=attn_dropout, attention_variant=attention_variant)

        self.drop1 = DropPath(drop_path)

        self.norm2 = nn.LayerNorm(dim)
        self.mlp = GLUMlp(dim, expand, dropout=mlp_dropout, activation=activation)
        self.drop2 = DropPath(drop_path)

        self.prenorm = prenorm
        self.attn_scale = ScaleBiasLayer(dim, adaptive_scale=True)
        self.mlp_scale = ScaleBiasLayer(dim, adaptive_scale=True)
        
    def forward(self, inputs, mask=None, alibi_bias=None):
        x = inputs
        if self.prenorm:
            x = self.norm1(x)
        x = self.self_attn(x,mask=mask,alibi_bias=alibi_bias)
        x = self.drop1(x)
        x = self.attn_scale(x)
        x = x + inputs
        if not self.prenorm:
            x = self.norm1(x)
        attn_out = x

        if self.prenorm:
            x = self.norm2(x)
        x = self.mlp(x)
        x = self.drop2(x)
        x = self.mlp_scale(x)
        x = x + attn_out
        if not self.prenorm:
            x = self.norm2(x)
        return x
        
class Conv1DBlock(nn.Module):
    def __init__(self,
                 dim,
                 kernel_size=17,
                 groups=4,
                 dilation=1,
                 stride=1,
                 conv_dropout=0.0,
                 mlp_dropout=0.0,
                 drop_path=0.0,
                 expand=4,
                 activation='swish',
                 prenorm=True,
                 **kwargs):
        super().__init__(**kwargs)
        self.prenorm = prenorm
        self.stride = stride

        self.norm1 = nn.LayerNorm(dim)
        self.norm2 = nn.LayerNorm(dim)
        self.glu = GLU(dim=-1, activation=activation)
        self.expand_conv = nn.Linear(dim, 2*dim)
        self.conv = MaskedConv1d(dim, dim, kernel_size=kernel_size, groups=groups)
        self.conv_norm = MaskedBatchNorm1d(dim, momentum=0.05)
        self.conv_act = get_act_fn(activation)
        self.conv_proj = nn.Linear(dim, dim)
        self.mlp = GLUMlp(dim, expand, mlp_dropout, activation=activation)
        self.conv_dropout = nn.Dropout(conv_dropout)
        # self.mlp_dropout = nn.Dropout(mlp_dropout)
        self.drop1 = DropPath(drop_path)
        self.drop2 = DropPath(drop_path)
        self.conv_scale = ScaleBiasLayer(dim, adaptive_scale=True)
        self.mlp_scale = ScaleBiasLayer(dim, adaptive_scale=True)

    def compute_mask(self, inputs, mask=None):
      if mask is not None:
        if self.stride > 1:
          mask = mask[:,::self.stride]
      return mask

    def forward(self, inputs, mask=None):
        x = inputs
        if self.prenorm:
            x = self.norm1(x)
        x = self.expand_conv(x)
        x = self.glu(x)
        x = x.permute(0,2,1)
        x = self.conv(x,mask=mask)
        mask = self.compute_mask(inputs,mask)
        x = self.conv_norm(x,mask=mask)
        x = self.conv_act(x)
        x = self.conv_dropout(x)
        x = x.permute(0,2,1)
        x = self.conv_proj(x)
        x = self.drop1(x)
        x = self.conv_scale(x)
        if self.stride == 1:
            x = x + inputs
        if not self.prenorm:
            x = self.norm1(x)

        conv_out = x
        if self.prenorm:
            x = self.norm2(x)
        x = self.mlp(x)
        # x = self.mlp_dropout(x)
        x = self.drop2(x)
        x = self.mlp_scale(x)
        if self.stride == 1:
            x = x + conv_out
        if not self.prenorm:
            x = self.norm2(x)
        return x