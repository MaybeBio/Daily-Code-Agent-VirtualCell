"""Agent-driven 10x Multiome PBMC workflow."""

from __future__ import annotations

import argparse
import json
import logging
from dataclasses import replace
from pathlib import Path

from .contracts import AgentConfig
from .bayesian_decision import BayesianDecisionEngine
from .bayesian_execution import BayesianExecutionConfig, generate_executable_plans, run_bayesian_execution
from .llm_planner import LLMPlanner, LLMPlanningError, LLMPlanningResult, write_planning_diagnostic, write_planning_trace
from .inspection import inspect_dataset
from .multiome import MultiomeConfig, load_multiome, multiome_bundle
from .multiome_training import MultiomeTrainingConfig, run_multiome_training
from .planning import plan_representation
from .reporting import write_run_report
from .validation import validate_plan


def run_multiome_planning_only(config: MultiomeConfig, objective: str, output_dir: str | Path, *, planner: LLMPlanner, agent_config: AgentConfig | None = None) -> dict[str, object]:
    """Inspect Multiome and obtain/validate plans without training."""
    output = Path(output_dir)
    agent_config = agent_config or AgentConfig(seed=config.seed)
    data = load_multiome(config)
    profile = inspect_dataset(multiome_bundle(data, objective), objective=objective)
    try:
        result = planner.plan(profile, objective, ("paired_omics_contrastive", "multimodal_autoencoder"), agent_config=agent_config)
    except LLMPlanningError as exc:
        write_planning_diagnostic(exc, output_dir, provider=planner.config.provider, model=planner.config.model, response_source="api" if planner.transport.__name__ == "_http_transport" else "injected_transport")
        raise
    trace = write_planning_trace(result, output)
    return {"mode": "planning_only", "training_executed": False, "dataset_schema": data.schema, "trace": str(trace), "planning": result.to_dict()}


def run_multiome_bayesian_experiment(
    config: MultiomeConfig,
    objective: str,
    output_dir: str | Path,
    *,
    agent_config: AgentConfig | None = None,
    training: MultiomeTrainingConfig | None = None,
    budget: float = 3.0,
    max_decisions: int = 3,
    planner: LLMPlanner | None = None,
) -> dict[str, object]:
    """Run the Bayesian loop with the currently executable Multiome trainer.

    The workflow compares the executable paired contrastive and multimodal
    autoencoder trainers when both pass validation.
    """
    output = Path(output_dir)
    agent_config = agent_config or AgentConfig(seed=config.seed)
    data = load_multiome(config)
    profile = inspect_dataset(multiome_bundle(data, objective), objective=objective)
    planning_trace: LLMPlanningResult | None = None
    if planner is not None:
        planning_trace = planner.plan(profile, objective, ("paired_omics_contrastive", "multimodal_autoencoder"), agent_config=agent_config)
        write_planning_trace(planning_trace, output)
        plans = planning_trace.accepted_plans
    else:
        plans = generate_executable_plans(profile, objective, ("paired_omics_contrastive", "multimodal_autoencoder"), agent_config=agent_config)
    if not plans:
        raise RuntimeError("No executable Multiome plan passed deterministic validation.")
    base_training = training or MultiomeTrainingConfig(output, seed=config.seed, latent_dim=config.latent_dim, device=agent_config.compute)

    def execute(plan, phase: str, run_dir: Path):
        if phase == "validation":
            validation_splits = {"train": data.splits["train"], "valid": data.splits["valid"], "test": data.splits["valid"] or data.splits["train"][: min(2, len(data.splits["train"]))]}
            run_data = replace(data, splits=validation_splits)
        else:
            run_data = data
        parameters = dict(plan.training_parameters)
        requested_epochs = int(parameters.get("epochs", base_training.epochs))
        effective_epochs = min(requested_epochs, int(base_training.epochs))
        run_config = replace(
            base_training,
            output_dir=run_dir,
            strategy=plan.strategy,
            seed=config.seed,
            latent_dim=int(parameters.get("latent_dim", base_training.latent_dim)),
            hidden_dim=int(parameters.get("hidden_dim", base_training.hidden_dim)),
            epochs=effective_epochs,
            batch_size=int(parameters.get("batch_size", base_training.batch_size)),
            learning_rate=float(parameters.get("learning_rate", base_training.learning_rate)),
            preprocessing=plan.preprocessing,
        )
        result = run_multiome_training(run_data, run_config)
        result["phase"] = phase
        result["plan_training_parameters"] = parameters
        result["effective_training_parameters"] = {"epochs": effective_epochs, "epoch_cap": int(base_training.epochs)}
        result["validation_metric"] = float(result["metrics"]["clustering"].get("silhouette", 0.0))
        result["n_test_cells"] = int(result["metrics"].get("n_test_cells", result["test_cells"]))
        return result

    execution = run_bayesian_execution(profile, "clustering", plans, BayesianDecisionEngine(seed=agent_config.seed), execute, BayesianExecutionConfig(budget=budget, max_decisions=max_decisions, metric_name="silhouette", sample_size_key="n_test_cells", output_dir=output), agent_config=agent_config, compute_costs={plan.candidate_id: (1.5 if plan.strategy == "multimodal_autoencoder" else 2.0) for plan in plans})
    if execution.selected_plan is None or execution.final_result is None:
        raise RuntimeError(f"Multiome Bayesian execution did not select a final plan: {execution.status}")
    validation = validate_plan(profile, execution.selected_plan, memory_gb=agent_config.memory_gb, compute=agent_config.compute)
    final = execution.final_result
    details = {"status": "completed", "strategy": execution.selected_plan.strategy, "device": final["device"], "epochs_ran": final["epochs_ran"], "test_cells": final["test_cells"], "metrics": final["metrics"], "checkpoint": final["checkpoint"], "bayesian": execution.to_dict(), "comparison_status": "available: two executable Multiome strategies" if len(plans) >= 2 else "unavailable: fewer than two executable Multiome strategies"}
    decisions = [{"event": "multiome_schema", "schema": data.schema}]
    if planning_trace:
        decisions.append({"event": "llm_planning", "model": planning_trace.model, "accepted_candidates": [plan.candidate_id for plan in planning_trace.accepted_plans], "rejected_proposals": list(planning_trace.rejected_proposals)})
    decisions.extend([*execution.decisions, {"event": "training_complete", "device": final["device"], "epochs_ran": final["epochs_ran"]}])
    _json_path, report_path = write_run_report(output, profile=profile, plan=execution.selected_plan, validation=validation, decisions=decisions, run_details=details)
    report_path.rename(output / "generated_report_2.md")
    payload = {"profile": profile.to_dict(), "candidate_plans": [plan.to_dict() for plan in plans], "plan": execution.selected_plan.to_dict(), "validation": validation.to_dict(), "training": final, "bayesian": execution.to_dict(), "llm_planning": planning_trace.to_dict() if planning_trace else None, "comparison_status": details["comparison_status"], "report": str(output / "generated_report_2.md")}
    (output / "multiome_bayesian_run.json").write_text(json.dumps(payload, indent=2, default=str, sort_keys=True) + "\n")
    return payload


def run_multiome_experiment(config: MultiomeConfig, objective: str, output_dir: str | Path, *, agent_config: AgentConfig | None = None, training: MultiomeTrainingConfig | None = None, planner: LLMPlanner | None = None) -> dict[str, object]:
    output = Path(output_dir)
    agent_config = agent_config or AgentConfig(seed=config.seed)
    data = load_multiome(config)
    profile = inspect_dataset(multiome_bundle(data, objective), objective=objective)
    planning_trace: LLMPlanningResult | None = None
    if planner is not None:
        planning_trace = planner.plan(profile, objective, ("paired_omics_contrastive",), agent_config=agent_config)
        write_planning_trace(planning_trace, output)
        if not planning_trace.accepted_plans:
            raise RuntimeError("LLM planner returned no valid Multiome plan; see llm_planning_trace.json.")
        plan = planning_trace.accepted_plans[0]
    else:
        plan = plan_representation(profile, objective, config=agent_config)
    validation = validate_plan(profile, plan, memory_gb=agent_config.memory_gb, compute=agent_config.compute)
    if not validation.valid:
        raise ValueError("Multiome plan rejected: " + "; ".join(issue.message for issue in validation.issues))
    parameters = dict(plan.training_parameters)
    train_config = training or MultiomeTrainingConfig(output, seed=config.seed, latent_dim=config.latent_dim, strategy=plan.strategy, device=agent_config.compute)
    train_config = replace(train_config, strategy=plan.strategy, latent_dim=int(parameters.get("latent_dim", train_config.latent_dim)), hidden_dim=int(parameters.get("hidden_dim", train_config.hidden_dim)), epochs=int(parameters.get("epochs", train_config.epochs)), batch_size=int(parameters.get("batch_size", train_config.batch_size)), learning_rate=float(parameters.get("learning_rate", train_config.learning_rate)), preprocessing=plan.preprocessing)
    result = run_multiome_training(data, train_config)
    details = {"status": "completed", "strategy": plan.strategy, "device": result["device"], "epochs_ran": result["epochs_ran"], "test_cells": result["test_cells"], "metrics": result["metrics"], "checkpoint": result["checkpoint"], "embeddings": [str(output / "rna_embeddings.npy"), str(output / "atac_embeddings.npy"), str(output / "joint_embeddings.npy")]}
    decisions = [{"event": "multiome_schema", "schema": data.schema, "dropped_barcodes": list(data.dropped_barcodes)}]
    if planning_trace:
        decisions.append({"event": "llm_planning", "model": planning_trace.model, "accepted_candidates": [item.candidate_id for item in planning_trace.accepted_plans], "rejected_proposals": list(planning_trace.rejected_proposals)})
    decisions.extend([{ "event": "plan_selected", "strategy": plan.strategy, "objective": plan.objective, "rationale": list(plan.rationale)}, {"event": "training_complete", "device": result["device"], "epochs_ran": result["epochs_ran"]}])
    _json_path, report_path = write_run_report(output, profile=profile, plan=plan, validation=validation, decisions=decisions, run_details=details)
    report_path.rename(output / "generated_report_2.md")
    payload = {"profile": profile.to_dict(), "plan": plan.to_dict(), "validation": validation.to_dict(), "dataset_schema": data.schema, "dropped_barcodes": list(data.dropped_barcodes), "training": result, "llm_planning": planning_trace.to_dict() if planning_trace else None, "report": str(output / "generated_report_2.md")}
    (output / "multiome_run.json").write_text(json.dumps(payload, indent=2, default=str, sort_keys=True) + "\n")
    logging.info("Multiome run complete: strategy=%s test_cells=%s", plan.strategy, result["test_cells"])
    return payload


def main() -> None:
    parser = argparse.ArgumentParser(description="Run the Project 3 agent on local 10x Multiome RNA/ATAC matrices.")
    parser.add_argument("--root", required=True)
    parser.add_argument("--rna-path")
    parser.add_argument("--atac-path")
    parser.add_argument("--labels-path")
    parser.add_argument("--objective", default="learn a joint embedding and cluster cells")
    parser.add_argument("--output-dir", default="outputs/multiome_pbmc")
    parser.add_argument("--seed", type=int, default=2026)
    parser.add_argument("--max-cells", type=int)
    parser.add_argument("--max-rna-features", type=int, default=2000)
    parser.add_argument("--max-atac-features", type=int, default=5000)
    parser.add_argument("--latent-dim", type=int, default=16)
    parser.add_argument("--batch-size", type=int, default=32)
    parser.add_argument("--epochs", type=int, default=5)
    parser.add_argument("--learning-rate", type=float, default=1e-3)
    parser.add_argument("--device", choices=("auto", "cpu", "cuda"), default="auto")
    parser.add_argument("--bayesian", action="store_true", help="Use real validation executions for Bayesian selection.")
    parser.add_argument("--bayesian-budget", type=float, default=3.0)
    parser.add_argument("--max-bayesian-decisions", type=int, default=3)
    parser.add_argument("--planner", choices=("deterministic", "llm"), default="deterministic")
    parser.add_argument("--llm-model", default="gpt-4o-mini")
    parser.add_argument("--llm-provider", default="openai_compatible")
    parser.add_argument("--llm-api-key-env", help="Credential environment variable; defaults by provider.")
    parser.add_argument("--llm-base-url", help="Provider endpoint; defaults by provider.")
    parser.add_argument("--llm-max-validation-revisions", type=int, default=None, help="Maximum local validation-feedback revisions after a parsed plan.")
    parser.add_argument("--llm-no-native-structured-output", action="store_true", help="Use concise JSON prompting and local validation instead of provider-native JSON schema output.")
    parser.add_argument("--planning-only", action="store_true", help="Inspect and plan with the LLM without training.")
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    config = MultiomeConfig(Path(args.root), rna_path=Path(args.rna_path) if args.rna_path else None, atac_path=Path(args.atac_path) if args.atac_path else None, labels_path=Path(args.labels_path) if args.labels_path else None, seed=args.seed, max_cells=args.max_cells, max_rna_features=args.max_rna_features, max_atac_features=args.max_atac_features, latent_dim=args.latent_dim)
    training = MultiomeTrainingConfig(Path(args.output_dir), seed=args.seed, latent_dim=args.latent_dim, batch_size=args.batch_size, epochs=args.epochs, learning_rate=args.learning_rate, device=args.device)
    agent = AgentConfig(seed=args.seed, compute=args.device)
    llm_planner = None
    if args.planner == "llm":
        from .llm_planner import LLMPlannerConfig
        llm_planner = LLMPlanner(LLMPlannerConfig(provider=args.llm_provider, model=args.llm_model, api_key_env=args.llm_api_key_env, base_url=args.llm_base_url, max_validation_revisions=args.llm_max_validation_revisions, use_native_structured_output=not args.llm_no_native_structured_output))
    if args.planning_only:
        if llm_planner is None:
            parser.error("--planning-only requires --planner llm")
        print(json.dumps(run_multiome_planning_only(config, args.objective, args.output_dir, planner=llm_planner, agent_config=agent), indent=2, default=str))
        return
    if args.bayesian:
        print(json.dumps(run_multiome_bayesian_experiment(config, args.objective, args.output_dir, agent_config=agent, training=training, budget=args.bayesian_budget, max_decisions=args.max_bayesian_decisions, planner=llm_planner), indent=2, default=str))
    else:
        print(json.dumps(run_multiome_experiment(config, args.objective, args.output_dir, agent_config=agent, training=training, planner=llm_planner), indent=2, default=str))


if __name__ == "__main__":
    main()
