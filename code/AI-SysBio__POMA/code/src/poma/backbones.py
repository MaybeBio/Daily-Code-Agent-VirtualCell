"""Universal foundation-model backbone wrappers for discrete and continuous BioFMs.

Supports:
  - Any Hugging Face Masked Language Model (`ESM-2`, `ChemBERTa`, `SELFormer`,
    `Nucleotide Transformer`, etc.) via `DiscreteBackbone.from_pretrained(...)`
  - Pretrained continuous / quantitative foundation models (`scGPT`, official `DreaMS`
    TorchScript, `MaskedPeakMSTransformer`) via `ContinuousBackbone`
  - Arbitrary custom PyTorch `nn.Module` encoders via `.from_module(...)`
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Callable

import torch
import torch.nn as nn
import torch.nn.functional as F


@dataclass
class BackboneOutput:
    """Standardized output container from any discrete or continuous backbone."""

    hidden_states: torch.Tensor  # (B, L, D) or (B, D)
    pooled: torch.Tensor  # (B, D)
    attention_mask: torch.Tensor | None = None  # (B, L)
    logits: torch.Tensor | None = None  # (B, L, V) for discrete masked LMs


class DiscreteBackbone(nn.Module):
    """Wrapper for any discrete pretrained biological language model (Hugging Face MLM or custom).

    Preserves the model's native token vocabulary head (`lm_head`) so POMA / LogiCA-POMA can
    operate directly in native token log-probability space.
    """

    def __init__(
        self,
        encoder: nn.Module,
        lm_head: nn.Module | Callable[[torch.Tensor], torch.Tensor],
        hidden_dim: int,
        vocab_size: int,
        tokenizer: Any | None = None,
        freeze: bool = True,
    ) -> None:
        super().__init__()
        self.encoder = encoder
        self._lm_head = lm_head
        self.hidden_dim = int(hidden_dim)
        self.vocab_size = int(vocab_size)
        self.tokenizer = tokenizer
        self.modality = "discrete"
        if freeze:
            self.freeze()

    def freeze(self) -> "DiscreteBackbone":
        for p in self.encoder.parameters():
            p.requires_grad_(False)
        if isinstance(self._lm_head, nn.Module):
            for p in self._lm_head.parameters():
                p.requires_grad_(False)
        self.eval()
        return self

    def unfreeze(self) -> "DiscreteBackbone":
        for p in self.encoder.parameters():
            p.requires_grad_(True)
        if isinstance(self._lm_head, nn.Module):
            for p in self._lm_head.parameters():
                p.requires_grad_(True)
        return self

    @classmethod
    def from_pretrained(
        cls,
        model_name_or_path: str,
        device: str | torch.device = "cpu",
        freeze: bool = True,
        trust_remote_code: bool = False,
    ) -> "DiscreteBackbone":
        """Load any Hugging Face AutoModelForMaskedLM (e.g., ChemBERTa, ESM-2, SELFormer)."""
        from transformers import AutoModelForMaskedLM, AutoTokenizer

        tokenizer = AutoTokenizer.from_pretrained(model_name_or_path, trust_remote_code=trust_remote_code)
        model = AutoModelForMaskedLM.from_pretrained(model_name_or_path, trust_remote_code=trust_remote_code).to(device)
        hidden_dim = int(model.config.hidden_size)
        vocab_size = int(model.config.vocab_size)

        # Resolve native LM head across RoBERTa/ChemBERTa, ESM-2, BERT, etc.
        if hasattr(model, "lm_head"):
            lm_head = model.lm_head
        elif hasattr(model, "cls"):
            lm_head = model.cls
        else:
            lm_head = model.get_output_embeddings()
        return cls(
            encoder=model,
            lm_head=lm_head,
            hidden_dim=hidden_dim,
            vocab_size=vocab_size,
            tokenizer=tokenizer,
            freeze=freeze,
        )

    @classmethod
    def from_module(
        cls,
        encoder: nn.Module,
        lm_head: nn.Module,
        hidden_dim: int,
        vocab_size: int,
        freeze: bool = True,
    ) -> "DiscreteBackbone":
        """Wrap a custom PyTorch discrete sequence encoder and vocabulary head."""
        return cls(encoder=encoder, lm_head=lm_head, hidden_dim=hidden_dim, vocab_size=vocab_size, freeze=freeze)

    def tokenize(
        self,
        sequences: list[str],
        max_length: int = 128,
        device: str | torch.device | None = None,
    ) -> dict[str, torch.Tensor]:
        if self.tokenizer is None:
            raise ValueError("Tokenizer is not attached; pass tensors directly or load via `from_pretrained`.")
        batch = self.tokenizer(sequences, padding=True, truncation=True, max_length=max_length, return_tensors="pt")
        if device is not None:
            batch = {k: v.to(device) for k, v in batch.items()}
        return batch

    def encode(
        self,
        input_ids: torch.Tensor,
        attention_mask: torch.Tensor | None = None,
    ) -> BackboneOutput:
        if attention_mask is None:
            attention_mask = torch.ones_like(input_ids, dtype=torch.long)
        if hasattr(self.encoder, "config"):
            out = self.encoder(input_ids=input_ids, attention_mask=attention_mask, output_hidden_states=True)
            hidden = out.hidden_states[-1]
            logits = out.logits
        else:
            hidden = self.encoder(input_ids)
            logits = self._lm_head(hidden)
        mask_f = attention_mask.unsqueeze(-1).to(hidden.dtype)
        pooled = (hidden * mask_f).sum(dim=1) / torch.clamp(mask_f.sum(dim=1), min=1.0)
        return BackboneOutput(hidden_states=hidden, pooled=pooled, attention_mask=attention_mask, logits=logits)

    def project_logits(self, hidden_states: torch.Tensor) -> torch.Tensor:
        """Apply the preserved native vocabulary head to contextualized hidden states."""
        return self._lm_head(hidden_states)

    def token_log_likelihood(
        self,
        hidden_states: torch.Tensor,
        input_ids: torch.Tensor,
        mask: torch.Tensor | None = None,
        normalize: bool = True,
    ) -> torch.Tensor:
        """Compute native token log-likelihood averaged (or summed) over valid/masked positions."""
        logits = self.project_logits(hidden_states)
        lp = F.log_softmax(logits, dim=-1).gather(-1, input_ids.unsqueeze(-1)).squeeze(-1)
        if mask is None:
            mask_f = torch.ones_like(lp)
        else:
            mask_f = mask.to(lp.dtype)
        total = (lp * mask_f).sum(dim=-1)
        if normalize:
            return total / torch.clamp(mask_f.sum(dim=-1), min=1.0)
        return total


class ContinuousBackbone(nn.Module):
    """Wrapper for any continuous/quantitative pretrained foundation model or custom encoder.

    Supports:
      - `ContinuousBackbone.from_scgpt(...)`: frozen whole-human `scGPT`
      - `ContinuousBackbone.from_dreams(...)`: official 117M `DreaMS` TorchScript encoder
      - `ContinuousBackbone.from_module(...)`: any PyTorch encoder `nn.Module`
    """

    def __init__(
        self,
        encoder: nn.Module,
        hidden_dim: int,
        num_tokens: int | None = None,
        freeze: bool = True,
        encode_fn: Callable[..., torch.Tensor] | None = None,
    ) -> None:
        super().__init__()
        self.encoder = encoder
        self.hidden_dim = int(hidden_dim)
        self.num_tokens = num_tokens
        self._encode_fn = encode_fn
        self.modality = "continuous"
        if freeze:
            self.freeze()

    def freeze(self) -> "ContinuousBackbone":
        for p in self.encoder.parameters():
            p.requires_grad_(False)
        self.eval()
        return self

    def unfreeze(self) -> "ContinuousBackbone":
        for p in self.encoder.parameters():
            p.requires_grad_(True)
        return self

    @classmethod
    def from_module(
        cls,
        encoder: nn.Module,
        hidden_dim: int,
        num_tokens: int | None = None,
        freeze: bool = True,
        encode_fn: Callable[..., torch.Tensor] | None = None,
    ) -> "ContinuousBackbone":
        return cls(
            encoder=encoder,
            hidden_dim=hidden_dim,
            num_tokens=num_tokens,
            freeze=freeze,
            encode_fn=encode_fn,
        )

    @classmethod
    def from_dreams(
        cls,
        device: str | torch.device = "cpu",
        num_tokens: int = 8,
        freeze: bool = True,
    ) -> "ContinuousBackbone":
        """Load the official 117M-parameter 24M-spectra `DreaMS` TorchScript encoder."""
        from huggingface_hub import hf_hub_download

        ts_path = hf_hub_download("roman-bushuiev/DreaMS", "DreaMS_embedding_model_torchscript.pt")
        dreams = torch.jit.load(ts_path, map_location=device).eval()
        tok_dim = 1024 // num_tokens
        return cls(
            encoder=dreams,
            hidden_dim=tok_dim,
            num_tokens=num_tokens,
            freeze=freeze,
            encode_fn=lambda x: dreams(x).view(x.shape[0], num_tokens, tok_dim),
        )

    @classmethod
    def from_scgpt(
        cls,
        device: str | torch.device = "cpu",
        freeze: bool = True,
    ) -> tuple["ContinuousBackbone", dict[str, int]]:
        """Load frozen whole-human `scGPT` and its gene vocabulary."""
        from poma.models.biofm_alignment import PretrainedScGPTBackbone

        scgpt, vocab = PretrainedScGPTBackbone.from_pretrained_hf(device=torch.device(device))
        backbone = cls(
            encoder=scgpt,
            hidden_dim=512,
            freeze=freeze,
            encode_fn=lambda gene_ids, expr_vals: scgpt.encode_tokens(gene_ids, expr_vals),
        )
        return backbone, vocab

    def encode(self, *args: Any, **kwargs: Any) -> BackboneOutput:
        h = self._encode_fn(*args, **kwargs) if self._encode_fn is not None else self.encoder(*args, **kwargs)
        if h.ndim == 2:
            hidden = h.unsqueeze(1)
            pooled = h
        else:
            hidden = h
            pooled = h.mean(dim=1)
        return BackboneOutput(hidden_states=hidden, pooled=pooled)


class FoundationModelBackbone:
    """Convenience namespace for instantiating discrete or continuous pretrained BioFMs."""

    from_pretrained_discrete = staticmethod(DiscreteBackbone.from_pretrained)
    from_discrete_module = staticmethod(DiscreteBackbone.from_module)
    from_continuous_module = staticmethod(ContinuousBackbone.from_module)
    from_dreams = staticmethod(ContinuousBackbone.from_dreams)
    from_scgpt = staticmethod(ContinuousBackbone.from_scgpt)
