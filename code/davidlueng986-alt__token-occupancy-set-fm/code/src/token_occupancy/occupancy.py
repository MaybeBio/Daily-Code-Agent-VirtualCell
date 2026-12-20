"""Architecture-agnostic Short-Step Token-Occupancy De-Quantization.

Works on any causal language model emitting discrete ordered sets of items:
  - Signed bidirectional sets (e.g., perturbation foundation models such as CellGemma-E4B)
  - Unsigned ranked sets (e.g., cell-sentence models such as C2S-Scale-Gemma-2-2B)
  - Variable-cardinality multi-label sets (e.g., Qwen2.5 on EUR-LEX / GoEmotions) via
    Survival-Weighted Occupancy.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Callable

import numpy as np
import torch


@dataclass
class DualBranchOccupancyResult:
    """Outputs from an m-step dual-branch (+/-) token-occupancy rollout."""

    p_plus: np.ndarray  # (m, G) float32 joint probabilities p(+, g | h_t)
    p_minus: np.ndarray  # (m, G) float32 joint probabilities p(-, g | h_t)
    logit_plus: np.ndarray  # (m, G) float32 raw logits z(g | h_t, +)
    logit_minus: np.ndarray  # (m, G) float32 raw logits z(g | h_t, -)
    h_last: np.ndarray  # (D,) float32 final prefill hidden state
    emitted_items: list[tuple[str, int]]
    elapsed_s: float


@dataclass
class UnsignedOccupancyResult:
    """Outputs from an m-step unsigned (single-branch) token-occupancy rollout."""

    step_probs: np.ndarray  # (m, V_items) float32 item probabilities per step
    step_logits: np.ndarray  # (m, V_items) float32 item logits per step
    stop_probs: np.ndarray  # (m,) float32 EOS / stop-token probability per step
    emitted_items: list[int]
    elapsed_s: float


def compute_dual_branch_scores(
    p_plus: np.ndarray,
    p_minus: np.ndarray,
    logit_plus: np.ndarray | None = None,
    logit_minus: np.ndarray | None = None,
    gamma: float = 0.95,
    eps: float = 1e-8,
    pmi_baseline: np.ndarray | None = None,
) -> dict[str, np.ndarray]:
    """Compute discounted float32 Token-Occupancy LogRatio & LogitDiff scores.

    Args:
        p_plus, p_minus: (..., M, G) step-wise joint probabilities.
        logit_plus, logit_minus: Optional (..., M, G) raw branch logits.
        gamma: Exponential horizon discount factor in (0, 1].
        eps: Bayesian Dirichlet/Beta pseudocount shrinkage constant.
        pmi_baseline: Optional (G,) diverse-reference background score to subtract.
    """
    pp = np.asarray(p_plus, dtype=np.float32)
    pm = np.asarray(p_minus, dtype=np.float32)
    M = pp.shape[-2]
    disc = (gamma ** np.arange(M, dtype=np.float32)).reshape((1,) * (pp.ndim - 2) + (M, 1))
    Op = np.sum(disc * pp, axis=-2, dtype=np.float32)
    Om = np.sum(disc * pm, axis=-2, dtype=np.float32)
    log_ratio = np.log((Op + eps) / (Om + eps))
    if pmi_baseline is not None:
        log_ratio = log_ratio - np.asarray(pmi_baseline, dtype=np.float32)

    out = {"Op": Op, "Om": Om, "log_ratio": log_ratio}
    if logit_plus is not None and logit_minus is not None:
        w = disc / np.sum(disc)
        ld = np.sum(w * (np.asarray(logit_plus, dtype=np.float32) - np.asarray(logit_minus, dtype=np.float32)), axis=-2)
        if pmi_baseline is not None:
            ld = ld - np.asarray(pmi_baseline, dtype=np.float32)
        out["logit_diff"] = ld
    return out


def compute_survival_weighted_occupancy(
    step_probs: np.ndarray,
    stop_probs: np.ndarray,
    gamma: float = 0.95,
    use_survival: bool = True,
) -> np.ndarray:
    """Compute (Survival-Weighted) Discounted Token Occupancy for variable-length sets.

    For finite variable-cardinality label sets (e.g., XMLC / GoEmotions), weighting step t
    by survival probability S_t = prod_{j < t} (1 - p_stop_j) prevents post-EOS dilution
    when rollout horizon m exceeds the true set cardinality.
    """
    probs = np.asarray(step_probs, dtype=np.float32)
    stops = np.clip(np.asarray(stop_probs, dtype=np.float32), 0.0, 1.0)
    M = probs.shape[-2]
    disc = (gamma ** np.arange(M, dtype=np.float32)).reshape((1,) * (probs.ndim - 2) + (M, 1))
    if use_survival:
        ones = np.ones(stops.shape[:-1] + (1,), dtype=np.float32)
        surv = np.cumprod(np.concatenate([ones, 1.0 - stops[..., :-1]], axis=-1), axis=-1)
        weights = disc * surv[..., None]
    else:
        weights = disc
    return np.sum(weights * probs, axis=-2, dtype=np.float32)


def _enable_past_recording(kv) -> None:
    """Enable exact KV-cache rollback on architectures with sliding-window caches (e.g., Gemma 4)."""
    if hasattr(kv, "activate_past_recording"):
        kv.activate_past_recording()
    elif hasattr(kv, "layers"):
        for layer in kv.layers:
            if hasattr(layer, "activate_past_recording"):
                layer.activate_past_recording()


def _crop_kv_last_token(kv) -> None:
    """Roll back KV cache by exactly one token across HuggingFace cache implementations."""
    try:
        kv.crop(-1)
    except Exception:
        seq_len = kv.get_seq_length()
        kv.crop(seq_len - 1)


@torch.no_grad()
def chunked_prefill(model, input_ids: torch.Tensor, chunk_size: int = 1024):
    """Memory-bounded prefill avoiding full-sequence vocabulary logit materialization."""
    seq_len = input_ids.shape[1]
    kv = None
    last_logits, last_hidden = None, None
    for start in range(0, seq_len, chunk_size):
        end = min(start + chunk_size, seq_len)
        is_last = end == seq_len
        out = model(
            input_ids=input_ids[:, start:end],
            past_key_values=kv,
            use_cache=True,
            logits_to_keep=1 if is_last else 0,
            output_hidden_states=is_last,
        )
        kv = out.past_key_values
        if is_last:
            last_logits = out.logits[0, -1].float()
            last_hidden = out.hidden_states[-1][0, -1].float().cpu().numpy()
        del out
    return kv, last_logits, last_hidden


@torch.no_grad()
def extract_dual_branch_occupancy(
    model,
    input_ids: torch.Tensor,
    item_token_ids: torch.Tensor,
    sign_token_fn: Callable[[int], tuple[int, int]],
    max_m: int = 32,
    rollout_mode: str = "greedy",
    temperature: float = 0.7,
    chunk_size: int = 1024,
) -> DualBranchOccupancyResult:
    """Exact KV-cropped dual-branch (+/-) Token-Occupancy extraction for signed set FMs.

    At each step t < m:
      1. Reads exact branch probabilities p(+, h_t) and p(-, h_t).
      2. Probes the '+' branch (1 token), records exact joint p(+, g | h_t) & logits,
         then rolls back the KV cache by 1 token.
      3. Probes the '-' branch (1 token), records exact joint p(-, g | h_t) & logits.
      4. Advances the rollout trajectory via greedy argmax or Rao-Blackwellized MC sampling
         with without-replacement masking over already-emitted items.
    """
    import time

    t0 = time.perf_counter()
    device = input_ids.device
    G = item_token_ids.shape[0]
    kv, cur_logits, h_last = chunked_prefill(model, input_ids, chunk_size=chunk_size)
    _enable_past_recording(kv)

    p_plus = np.zeros((max_m, G), dtype=np.float32)
    p_minus = np.zeros((max_m, G), dtype=np.float32)
    logit_plus = np.zeros((max_m, G), dtype=np.float32)
    logit_minus = np.zeros((max_m, G), dtype=np.float32)
    emitted_set: set[int] = set()
    emitted_items: list[tuple[str, int]] = []

    for step in range(max_m):
        plus_id, minus_id = sign_token_fn(step)
        pf = torch.softmax(cur_logits, dim=-1)
        p_pl, p_mn = float(pf[plus_id].item()), float(pf[minus_id].item())

        out_p = model(input_ids=torch.tensor([[plus_id]], device=device), past_key_values=kv, use_cache=True, logits_to_keep=1)
        lg_p = out_p.logits[0, -1].float()
        logit_plus[step] = lg_p[item_token_ids].cpu().numpy()
        p_plus[step] = (p_pl * torch.softmax(lg_p, dim=-1)[item_token_ids]).cpu().numpy()
        del out_p

        _crop_kv_last_token(kv)

        out_m = model(input_ids=torch.tensor([[minus_id]], device=device), past_key_values=kv, use_cache=True, logits_to_keep=1)
        lg_m = out_m.logits[0, -1].float()
        logit_minus[step] = lg_m[item_token_ids].cpu().numpy()
        p_minus[step] = (p_mn * torch.softmax(lg_m, dim=-1)[item_token_ids]).cpu().numpy()
        del out_m

        joint = np.concatenate([p_plus[step], p_minus[step]])
        for gi in emitted_set:
            joint[gi] = 0.0
            joint[G + gi] = 0.0

        if rollout_mode == "mc" and joint.sum() > 0:
            probs = joint ** (1.0 / max(temperature, 1e-3))
            probs = probs / (probs.sum() + 1e-12)
            best = int(np.random.choice(len(probs), p=probs))
        else:
            best = int(np.argmax(joint))

        chosen_sign = "+" if best < G else "-"
        chosen_item = best if best < G else best - G
        emitted_set.add(chosen_item)
        emitted_items.append((chosen_sign, chosen_item))

        if step + 1 < max_m:
            gid = int(item_token_ids[chosen_item].item())
            if chosen_sign == "-":
                out_nxt = model(input_ids=torch.tensor([[gid]], device=device), past_key_values=kv, use_cache=True, logits_to_keep=1)
            else:
                _crop_kv_last_token(kv)
                out_nxt = model(input_ids=torch.tensor([[plus_id, gid]], device=device), past_key_values=kv, use_cache=True, logits_to_keep=1)
            cur_logits = out_nxt.logits[0, -1].float()
            del out_nxt

    del kv
    return DualBranchOccupancyResult(
        p_plus=p_plus,
        p_minus=p_minus,
        logit_plus=logit_plus,
        logit_minus=logit_minus,
        h_last=h_last,
        emitted_items=emitted_items,
        elapsed_s=time.perf_counter() - t0,
    )


@torch.no_grad()
def extract_unsigned_occupancy(
    model,
    input_ids: torch.Tensor,
    item_token_ids: torch.Tensor,
    stop_token_ids: list[int],
    separator_token_id: int | None = None,
    max_m: int = 32,
    constrained_vocab: bool = True,
) -> UnsignedOccupancyResult:
    """Short-step Token-Occupancy extraction for unsigned ranked sets and NLP multi-label sets.

    When ``constrained_vocab=True`` (default, matching Eq. (5) and Proposition 2), next-token
    probabilities are normalized strictly over ``V U {EOS}`` rather than the full LLM vocabulary.
    """
    import time

    t0 = time.perf_counter()
    device = input_ids.device
    V = item_token_ids.shape[0]
    stop_ids_t = torch.tensor(stop_token_ids, dtype=torch.long, device=device)
    out = model(input_ids=input_ids, use_cache=True, logits_to_keep=1)
    kv = out.past_key_values
    logits = out.logits[0, -1].float()
    del out

    step_probs = np.zeros((max_m, V), dtype=np.float32)
    step_logits = np.zeros((max_m, V), dtype=np.float32)
    stop_probs = np.zeros(max_m, dtype=np.float32)
    emitted: list[int] = []
    emitted_set: set[int] = set()

    for step in range(max_m):
        lbl_lg = logits[item_token_ids]
        step_logits[step] = lbl_lg.cpu().numpy()
        if constrained_vocab and len(stop_token_ids) > 0:
            eos_lg = torch.logsumexp(logits[stop_ids_t], dim=0, keepdim=True)
            comb = torch.softmax(torch.cat([lbl_lg, eos_lg], dim=0), dim=0)
            step_probs[step] = comb[:V].cpu().numpy()
            stop_probs[step] = float(comb[V].item())
        else:
            pf = torch.softmax(logits, dim=-1)
            step_probs[step] = pf[item_token_ids].cpu().numpy()
            stop_probs[step] = float(sum(pf[sid].item() for sid in stop_token_ids))

        cand = step_probs[step].copy()
        for ei in emitted_set:
            cand[ei] = -1.0
        best = int(np.argmax(cand))
        emitted_set.add(best)
        emitted.append(best)

        if step + 1 < max_m:
            if separator_token_id is not None and constrained_vocab and len(stop_token_ids) > 0:
                out_tok = model(
                    input_ids=torch.tensor([[int(item_token_ids[best].item())]], device=device),
                    past_key_values=kv,
                    use_cache=True,
                    logits_to_keep=1,
                )
                kv = out_tok.past_key_values
                lg_sep = out_tok.logits[0, -1].float()
                del out_tok
                p_sep = torch.softmax(
                    torch.stack([torch.logsumexp(lg_sep[stop_ids_t], dim=0), lg_sep[separator_token_id]]),
                    dim=0,
                )
                stop_probs[step] = float(p_sep[0].item())
                out_nxt = model(
                    input_ids=torch.tensor([[separator_token_id]], device=device),
                    past_key_values=kv,
                    use_cache=True,
                    logits_to_keep=1,
                )
            else:
                nxt_ids = [int(item_token_ids[best].item())]
                if separator_token_id is not None:
                    nxt_ids.append(separator_token_id)
                out_nxt = model(
                    input_ids=torch.tensor([nxt_ids], device=device),
                    past_key_values=kv,
                    use_cache=True,
                    logits_to_keep=1,
                )
            kv = out_nxt.past_key_values
            logits = out_nxt.logits[0, -1].float()
            del out_nxt

    del kv
    return UnsignedOccupancyResult(
        step_probs=step_probs,
        step_logits=step_logits,
        stop_probs=stop_probs,
        emitted_items=emitted,
        elapsed_s=time.perf_counter() - t0,
    )


@torch.no_grad()
def extract_importance_sampled_survival_occupancy(
    model,
    input_ids: torch.Tensor,
    item_token_ids: torch.Tensor,
    stop_token_ids: list[int],
    separator_token_id: int | None = None,
    max_m: int = 8,
    gamma: float = 0.95,
    num_rollouts: int = 4,
    seed: int = 42,
) -> np.ndarray:
    """Exact Importance-Sampled Survival-Weighted Occupancy (Proposition 2, H ~ q).

    Samples ``num_rollouts`` non-EOS prefix trajectories from the conditional proposal
    ``q(y_j | h_j) = p_j(y_j | h_j) / (1 - p_stop(h_j))`` over unemitted items in ``V``
    and averages ``sum_{t=0}^{m-1} gamma^t S_t(H) p_t(v | H)``, which is an exact unbiased
    importance-weighted estimator of expected pre-termination occupancy at ``gamma = 1.0``.
    """
    device = input_ids.device
    V = item_token_ids.shape[0]
    stop_ids_t = torch.tensor(stop_token_ids, dtype=torch.long, device=device)
    rng = np.random.default_rng(seed)
    occ = np.zeros(V, dtype=np.float32)

    for _ in range(num_rollouts):
        out = model(input_ids=input_ids, use_cache=True, logits_to_keep=1)
        kv = out.past_key_values
        logits = out.logits[0, -1].float()
        del out
        emitted: set[int] = set()
        surv_t = 1.0

        for step in range(max_m):
            lbl_lg = logits[item_token_ids]
            eos_lg = torch.logsumexp(logits[stop_ids_t], dim=0, keepdim=True)
            comb = torch.softmax(torch.cat([lbl_lg, eos_lg], dim=0), dim=0)
            pr_v = comb[:V].cpu().numpy()
            occ += ((gamma ** step) * surv_t / num_rollouts) * pr_v

            q_v = pr_v.copy()
            for e in emitted:
                q_v[e] = 0.0
            qs = float(q_v.sum())
            if qs <= 1e-12:
                break
            q_v /= qs
            chosen = int(rng.choice(V, p=q_v))
            emitted.add(chosen)

            if step + 1 < max_m:
                out_tok = model(
                    input_ids=torch.tensor([[int(item_token_ids[chosen].item())]], device=device),
                    past_key_values=kv,
                    use_cache=True,
                    logits_to_keep=1,
                )
                kv = out_tok.past_key_values
                if separator_token_id is not None:
                    lg_sep = out_tok.logits[0, -1].float()
                    p_sep = torch.softmax(
                        torch.stack([torch.logsumexp(lg_sep[stop_ids_t], dim=0), lg_sep[separator_token_id]]),
                        dim=0,
                    )
                    surv_t *= qs * float(1.0 - p_sep[0].item())
                    del out_tok
                    out_nxt = model(
                        input_ids=torch.tensor([[separator_token_id]], device=device),
                        past_key_values=kv,
                        use_cache=True,
                        logits_to_keep=1,
                    )
                    kv = out_nxt.past_key_values
                    logits = out_nxt.logits[0, -1].float()
                    del out_nxt
                else:
                    surv_t *= qs
                    logits = out_tok.logits[0, -1].float()
                    del out_tok
        del kv

    return occ

