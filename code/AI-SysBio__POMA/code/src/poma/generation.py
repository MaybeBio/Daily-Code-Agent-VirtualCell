"""Property-conditioned coherent discrete sequence generation (Exact Local MH, Factor-Augmented MH, Gibbs).

Samples discrete biological sequences `x` from the exact property-conditioned target distribution:
    pi_beta(x) proportional to p_0(x) * exp(beta * U(x))
where `p_0(x)` is a pretrained biological foundation model's native sequence prior and `U(x)` is
a POMA probabilistic property utility (e.g., log joint feasibility or conditional log-likelihood).
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Callable

import numpy as np
import torch


@dataclass
class GenerationResult:
    """Output container from property-conditioned sequence sampling."""

    best_sequence: str
    best_log_target: float
    trajectory_sequences: list[str]
    trajectory_log_targets: list[float]
    acceptance_rate: float
    unique_count: int


class POMAGenerator:
    """Exact-target discrete sequence generator powered by POMA output likelihoods."""

    def __init__(
        self,
        log_prior_fn: Callable[[str], float],
        log_utility_fn: Callable[[str], float],
        alphabet: str = "ACDEFGHIKLMNPQRSTVWY",
        beta: float = 1.0,
    ) -> None:
        self.log_prior_fn = log_prior_fn
        self.log_utility_fn = log_utility_fn
        self.alphabet = list(alphabet)
        self.beta = float(beta)

    def log_target(self, seq: str) -> float:
        return float(self.log_prior_fn(seq)) + self.beta * float(self.log_utility_fn(seq))

    def sample_exact_local_mh(
        self,
        init_seq: str,
        editable_positions: list[int],
        n_steps: int = 100,
        proposal_temperature: float = 1.0,
        seed: int = 42,
    ) -> GenerationResult:
        """Exact single-site Metropolis-Hastings preserving `pi_beta(x) propto p_0(x) exp(beta U(x))`."""
        rng = np.random.default_rng(seed)
        curr = init_seq
        curr_lt = self.log_target(curr)
        best_seq, best_lt = curr, curr_lt
        traj_seq, traj_lt = [curr], [curr_lt]
        accepted = 0

        for _ in range(n_steps):
            pos = int(rng.choice(editable_positions))
            cands = [curr[:pos] + aa + curr[pos + 1 :] for aa in self.alphabet]
            # Locally-balanced Barker/softmax proposal over single-site mutations
            scores = np.array([self.log_target(c) for c in cands], dtype=np.float64)
            logits = (scores - scores.max()) / max(proposal_temperature, 1e-4)
            probs = np.exp(logits)
            probs /= probs.sum()
            prop_idx = int(rng.choice(len(cands), p=probs))
            prop = cands[prop_idx]
            prop_lt = float(scores[prop_idx])

            # Symmetric neighborhood => exact reverse proposal probability is probs[curr_idx]
            curr_idx = self.alphabet.index(curr[pos]) if curr[pos] in self.alphabet else 0
            log_q_fwd = math.log(max(float(probs[prop_idx]), 1e-12))
            log_q_rev = math.log(max(float(probs[curr_idx]), 1e-12))
            log_alpha = (prop_lt + log_q_rev) - (curr_lt + log_q_fwd)

            if math.log(max(float(rng.random()), 1e-12)) < log_alpha:
                curr, curr_lt = prop, prop_lt
                accepted += 1
                if curr_lt > best_lt:
                    best_seq, best_lt = curr, curr_lt
            traj_seq.append(curr)
            traj_lt.append(curr_lt)

        return GenerationResult(
            best_sequence=best_seq,
            best_log_target=best_lt,
            trajectory_sequences=traj_seq,
            trajectory_log_targets=traj_lt,
            acceptance_rate=accepted / max(n_steps, 1),
            unique_count=len(set(traj_seq)),
        )

    def sample_coordinate_gibbs(
        self,
        init_seq: str,
        editable_positions: list[int],
        n_steps: int = 100,
        seed: int = 42,
    ) -> GenerationResult:
        """Exact single-site coordinate Gibbs sampler targeting `pi_beta(x)`."""
        rng = np.random.default_rng(seed)
        curr = init_seq
        curr_lt = self.log_target(curr)
        best_seq, best_lt = curr, curr_lt
        traj_seq, traj_lt = [curr], [curr_lt]
        changed = 0

        for step in range(n_steps):
            pos = editable_positions[step % len(editable_positions)]
            cands = [curr[:pos] + aa + curr[pos + 1 :] for aa in self.alphabet]
            scores = np.array([self.log_target(c) for c in cands], dtype=np.float64)
            logits = scores - scores.max()
            probs = np.exp(logits)
            probs /= probs.sum()
            nxt_idx = int(rng.choice(len(cands), p=probs))
            nxt = cands[nxt_idx]
            if nxt != curr:
                changed += 1
            curr, curr_lt = nxt, float(scores[nxt_idx])
            if curr_lt > best_lt:
                best_seq, best_lt = curr, curr_lt
            traj_seq.append(curr)
            traj_lt.append(curr_lt)

        return GenerationResult(
            best_sequence=best_seq,
            best_log_target=best_lt,
            trajectory_sequences=traj_seq,
            trajectory_log_targets=traj_lt,
            acceptance_rate=changed / max(n_steps, 1),
            unique_count=len(set(traj_seq)),
        )
