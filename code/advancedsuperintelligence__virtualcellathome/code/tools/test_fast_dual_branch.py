"""
CPU-only parity tests for the lossless 1-pass dual-branch ('+'/'-') logit scorer
and zero-Transformer LSE-cancellation h_top archive rescorer in client/virtualcell_worker.py.
"""
from __future__ import annotations

import sys
import unittest
from pathlib import Path

import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT / "client"))

import virtualcell_worker as vw  # noqa: E402


class TinyTokenizer:
    pad_token_id = 0
    eos_token_id = 1

    def encode(self, text: str, add_special_tokens: bool = False) -> list[int]:
        if text == "+":
            return [2]
        if text == "-":
            return [3]
        return [4]


class TinyCausalLM(nn.Module):
    """Minimal deterministic causal self-attention LM supporting 2D and 4D attention masks + position_ids."""

    def __init__(self, vocab_size: int = 32, hidden_size: int = 16) -> None:
        super().__init__()
        torch.manual_seed(42)
        self.emb = nn.Embedding(vocab_size, hidden_size)
        self.pos_emb = nn.Embedding(64, hidden_size)
        self.q_proj = nn.Linear(hidden_size, hidden_size, bias=False)
        self.k_proj = nn.Linear(hidden_size, hidden_size, bias=False)
        self.v_proj = nn.Linear(hidden_size, hidden_size, bias=False)
        self.lm_head = nn.Linear(hidden_size, vocab_size, bias=False)
        self.device = torch.device("cpu")

    def forward(
        self,
        input_ids: torch.Tensor,
        attention_mask: torch.Tensor | None = None,
        position_ids: torch.Tensor | None = None,
        past_key_values=None,
        use_cache: bool = False,
        output_hidden_states: bool = False,
    ):
        B, T = input_ids.shape
        if position_ids is None:
            if attention_mask is not None and attention_mask.ndim == 2:
                pos = torch.clamp(torch.cumsum(attention_mask.to(torch.long), dim=1) - 1, min=0)
            else:
                pos = torch.arange(T, device=input_ids.device).unsqueeze(0).expand(B, T)
        else:
            pos = position_ids
        x = self.emb(input_ids) + self.pos_emb(pos)
        q = self.q_proj(x)
        k = self.k_proj(x)
        v = self.v_proj(x)
        scores = torch.matmul(q, k.transpose(-2, -1)) / (x.shape[-1] ** 0.5)
        if attention_mask is not None and attention_mask.ndim == 4:
            scores = scores + attention_mask.squeeze(1)
        else:
            causal = torch.tril(torch.ones((T, T), dtype=torch.bool, device=input_ids.device))
            if attention_mask is not None and attention_mask.ndim == 2:
                allowed = causal.unsqueeze(0) & attention_mask.to(torch.bool).unsqueeze(1)
            else:
                allowed = causal.unsqueeze(0).expand(B, T, T)
            scores = scores.masked_fill(~allowed, torch.finfo(scores.dtype).min)
        attn = F.softmax(scores, dim=-1)
        h = torch.matmul(attn, v)
        logits = self.lm_head(h)

        class Out:
            pass

        out = Out()
        out.logits = logits
        out.past_key_values = None
        out.hidden_states = (x, h) if output_hidden_states else None
        return out


class FastDualBranchAndArchiveTest(unittest.TestCase):
    def test_dual_branch_matches_separate_passes_bit_exact(self) -> None:
        model = TinyCausalLM(vocab_size=32, hidden_size=16).eval()
        tok = TinyTokenizer()
        genes = [f"G{i}" for i in range(10)]
        gene_ids = list(range(10, 20))
        prompts = [[4, 5, 6, 7], [4, 8, 9]]

        scores_dual, stats_dual = vw.score_logit_screen_single_or_batch(
            model, tok, prompts, genes, gene_ids, dual_branch=True, return_hidden_archive=True
        )

        self.assertEqual(stats_dual["forward_calls"], 1)
        self.assertTrue(stats_dual["dual_branch_used"])

        # Compare directly against unpadded B=1 exact separate '+' and '-' forward passes
        max_diff = 0.0
        for b, p in enumerate(prompts):
            t_u = torch.tensor([p + [2]], dtype=torch.long)
            t_d = torch.tensor([p + [3]], dtype=torch.long)
            lu = F.log_softmax(model(t_u).logits[0, -1, :].float(), dim=-1)[gene_ids].detach().numpy()
            ld = F.log_softmax(model(t_d).logits[0, -1, :].float(), dim=-1)[gene_ids].detach().numpy()
            for i, g in enumerate(genes):
                max_diff = max(max_diff, abs(scores_dual[b][g] - float(lu[i] - ld[i])))
        self.assertLess(max_diff, 1e-5, f"Dual-branch diverged from exact B=1 separate passes: max_diff={max_diff}")

        # Verify LSE-cancellation h_top archive rescorer matches full log_softmax
        h_top = stats_dual["h_top_fp16"]
        mean_z = stats_dual["mean_z_fp32"]
        self.assertEqual(h_top.shape, (2, 2, 16))
        self.assertEqual(mean_z.shape, (2, 2))

        sig_up = [0, 2, 5]
        sig_dn = [1, 7]
        rescored = vw.rescore_htop_archive(
            h_top,
            mean_z,
            model.lm_head.weight.detach().numpy(),
            gene_ids,
            sig_up,
            sig_dn,
            softcap=None,
        )

        # Reference directly from exact log_softmax mean-centered logits
        ref = []
        for b, p in enumerate(prompts):
            t_u = torch.tensor([p + [2]], dtype=torch.long)
            t_d = torch.tensor([p + [3]], dtype=torch.long)
            lu = F.log_softmax(model(t_u).logits[0, -1, :].float(), dim=-1)[gene_ids].detach().numpy()
            ld = F.log_softmax(model(t_d).logits[0, -1, :].float(), dim=-1)[gene_ids].detach().numpy()
            u_c = lu - lu.mean()
            d_c = ld - ld.mean()
            ref.append(float(u_c[sig_up].mean() + d_c[sig_dn].mean()))
        ref_arr = np.array(ref, dtype=np.float32)
        self.assertLess(float(np.max(np.abs(rescored - ref_arr))), 2e-3)


if __name__ == "__main__":
    unittest.main()
