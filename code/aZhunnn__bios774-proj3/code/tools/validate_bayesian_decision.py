"""Fixed-seed, synthetic validation of the optional Bayesian decision layer.

This deliberately uses simulated validation outcomes, not Project 3 test data,
so the decision rule is not tuned to ROCOv2 or Multiome results.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from multimodal_agent.bayesian_decision import BayesianCandidate, BayesianDecisionEngine


CANDIDATES = (
    BayesianCandidate("A", "baseline", "retrieval", compute_cost=1.0),
    BayesianCandidate("B", "adapted", "retrieval", compute_cost=1.5),
    BayesianCandidate("C", "large", "retrieval", compute_cost=2.5),
)
TRUE_RATES = {"A": 0.60, "B": 0.72, "C": 0.80}


def run_episode(seed: int, budget: float) -> dict[str, object]:
    engine = BayesianDecisionEngine(seed=seed)
    outcomes = np.random.default_rng(10_000 + seed)
    spent = 0.0
    evaluations: list[str] = []
    actions: list[str] = []
    final = None
    for step in range(20):
        decision = engine.decide(CANDIDATES, "retrieval", budget=budget, spent=spent, seed=seed + step)
        actions.append(decision.action)
        if decision.candidate_id is None:
            break
        final = decision.candidate_id
        if decision.action == "stop":
            break
        candidate = next(item for item in CANDIDATES if item.candidate_id == decision.candidate_id)
        sample_size = 50
        successes = int(outcomes.binomial(sample_size, TRUE_RATES[candidate.candidate_id]))
        engine.update(
            candidate.candidate_id,
            "retrieval",
            {"recall@10": successes / sample_size},
            sample_size=sample_size,
            evidence_id=f"seed-{seed}-step-{step}",
        )
        evaluations.append(candidate.candidate_id)
        spent += candidate.compute_cost
    utilities = {item.candidate_id: TRUE_RATES[item.candidate_id] - 0.10 * item.compute_cost / budget for item in CANDIDATES if item.compute_cost <= budget}
    best = max(utilities, key=utilities.get)
    selected_utility = utilities.get(final, float("nan"))
    return {
        "seed": seed,
        "budget": budget,
        "evaluations": evaluations,
        "actions": actions,
        "spent": spent,
        "final_candidate": final,
        "best_feasible_candidate": best,
        "regret": utilities[best] - selected_utility if final in utilities else float("nan"),
    }


def summarize(episodes: list[dict[str, object]]) -> dict[str, object]:
    finite = [float(item["regret"]) for item in episodes if np.isfinite(float(item["regret"]))]
    counts = {candidate: sum(item["final_candidate"] == candidate for item in episodes) for candidate in ("A", "B", "C")}
    return {
        "episodes": len(episodes),
        "recommendation_counts": counts,
        "mean_regret": float(np.mean(finite)),
        "mean_evaluations": float(np.mean([len(item["evaluations"]) for item in episodes])),
        "mean_spent": float(np.mean([float(item["spent"]) for item in episodes])),
        "explored_candidates": sorted({candidate for item in episodes for candidate in item["evaluations"]}),
    }


def main() -> None:
    output = {
        "true_rates": TRUE_RATES,
        "best_utility_at_budget_8": "C",
        "deterministic_fixed_A_regret_at_budget_8": (TRUE_RATES["C"] - 0.10 * 2.5 / 8.0) - (TRUE_RATES["A"] - 0.10 * 1.0 / 8.0),
    }
    for budget in (2.0, 8.0):
        episodes = [run_episode(seed, budget) for seed in range(100)]
        output[f"budget_{budget:g}"] = summarize(episodes)
    print(json.dumps(output, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
