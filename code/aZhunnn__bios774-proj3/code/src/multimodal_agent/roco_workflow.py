"""Agent-driven ROCOv2 inspection, planning, training, evaluation, and report."""

from __future__ import annotations

import argparse
import json
import logging
from dataclasses import replace
from dataclasses import asdict
from pathlib import Path

from .contracts import AgentConfig
from .bayesian_decision import BayesianDecisionEngine
from .bayesian_execution import BayesianExecutionConfig, generate_executable_plans, run_bayesian_execution
from .llm_planner import LLMPlanner, LLMPlanningError, LLMPlanningResult, write_planning_diagnostic, write_planning_trace
from .inspection import inspect_dataset
from .planning import plan_representation
from .roco import ROCOConfig, load_roco_v2, roco_bundle
from .roco_training import ROCOTrainingConfig, run_roco_training
from .reporting import write_run_report
from .validation import validate_plan


def run_roco_planning_only(config: ROCOConfig, objective: str, output_dir: str | Path, *, planner: LLMPlanner, agent_config: AgentConfig | None = None) -> dict[str, object]:
    """Inspect ROCOv2 and obtain/validate plans without training."""
    output = Path(output_dir)
    agent_config = agent_config or AgentConfig(seed=config.seed)
    loaded = load_roco_v2(config)
    profile = inspect_dataset(roco_bundle(loaded, objective), objective=objective)
    try:
        result = planner.plan(profile, objective, ("clip_contrastive", "pretrained_feature_extraction"), agent_config=agent_config)
    except LLMPlanningError as exc:
        write_planning_diagnostic(exc, output_dir, provider=planner.config.provider, model=planner.config.model, response_source="api" if planner.transport.__name__ == "_http_transport" else "injected_transport")
        raise
    trace = write_planning_trace(result, output)
    return {"mode": "planning_only", "training_executed": False, "dataset_schema": loaded.schema, "trace": str(trace), "planning": result.to_dict()}


def run_roco_bayesian_experiment(
    config: ROCOConfig,
    objective: str,
    output_dir: str | Path,
    *,
    agent_config: AgentConfig | None = None,
    training: ROCOTrainingConfig | None = None,
    budget: float = 3.0,
    max_decisions: int = 3,
    planner: LLMPlanner | None = None,
) -> dict[str, object]:
    """Run Bayesian validation selection with real ROCO model executions."""
    output = Path(output_dir)
    agent_config = agent_config or AgentConfig(seed=config.seed)
    loaded = load_roco_v2(config)
    profile = inspect_dataset(roco_bundle(loaded, objective), objective=objective)
    planning_trace: LLMPlanningResult | None = None
    if planner is not None:
        planning_trace = planner.plan(profile, objective, ("clip_contrastive", "pretrained_feature_extraction"), agent_config=agent_config)
        write_planning_trace(planning_trace, output)
        plans = planning_trace.accepted_plans
    else:
        plans = generate_executable_plans(profile, objective, ("clip_contrastive", "pretrained_feature_extraction"), agent_config=agent_config)
    if len(plans) < 2:
        raise RuntimeError("ROCO Bayesian comparison requires two executable registry-valid plans.")
    base_training = training or ROCOTrainingConfig(output, seed=config.seed, image_size=config.image_size, device=agent_config.compute)

    def execute(plan, phase: str, run_dir: Path):
        run_config = replace(base_training, output_dir=run_dir, strategy=plan.strategy, seed=config.seed, preprocessing=plan.preprocessing)
        evaluation_rows = loaded.splits.get("valid", ()) if phase == "validation" else loaded.splits.get("test", ())
        result = run_roco_training(loaded.splits.get("train", ()), loaded.splits.get("valid", ()), evaluation_rows, run_config)
        metrics = result["metrics"]
        result["validation_metric"] = float((metrics["image_to_text_recall@10"] + metrics["text_to_image_recall@10"]) / 2.0)
        result["n_pairs"] = int(metrics["n_pairs"])
        result["phase"] = phase
        return result

    execution = run_bayesian_execution(
        profile,
        "retrieval",
        plans,
        BayesianDecisionEngine(seed=agent_config.seed),
        execute,
        BayesianExecutionConfig(budget=budget, max_decisions=max_decisions, output_dir=output),
        agent_config=agent_config,
        compute_costs={plan.candidate_id: (1.0 if plan.strategy == "pretrained_feature_extraction" else 2.0) for plan in plans},
    )
    if execution.selected_plan is None or execution.final_result is None:
        raise RuntimeError(f"ROCO Bayesian execution did not select a final plan: {execution.status}")
    final = execution.final_result
    validation = validate_plan(profile, execution.selected_plan, memory_gb=agent_config.memory_gb, compute=agent_config.compute)
    details = {"status": "completed", "strategy": execution.selected_plan.strategy, "encoder_backend": final["encoder_backend"], "device": final["device"], "epochs_ran": final["epochs_ran"], "test_pairs": final["test_pairs"], "metrics": final["metrics"], "checkpoint": final["checkpoint"], "embeddings": [str(output / "bayesian_final" / execution.selected_plan.candidate_id / "image_embeddings.npy"), str(output / "bayesian_final" / execution.selected_plan.candidate_id / "text_embeddings.npy")], "bayesian": execution.to_dict()}
    decisions = [{"event": "roco_schema", "schema": loaded.schema}]
    if planning_trace:
        decisions.append({"event": "llm_planning", "model": planning_trace.model, "accepted_candidates": [plan.candidate_id for plan in planning_trace.accepted_plans], "rejected_proposals": list(planning_trace.rejected_proposals)})
    decisions.extend([*execution.decisions, {"event": "training_complete", "device": final["device"], "epochs_ran": final["epochs_ran"]}])
    _json_path, report_path = write_run_report(output, profile=profile, plan=execution.selected_plan, validation=validation, decisions=decisions, run_details=details)
    report_path.rename(output / "generated_report_1.md")
    payload = {"profile": profile.to_dict(), "candidate_plans": [plan.to_dict() for plan in plans], "plan": execution.selected_plan.to_dict(), "validation": validation.to_dict(), "training": final, "bayesian": execution.to_dict(), "llm_planning": planning_trace.to_dict() if planning_trace else None, "report": str(output / "generated_report_1.md")}
    (output / "roco_bayesian_run.json").write_text(json.dumps(payload, indent=2, default=str, sort_keys=True) + "\n")
    return payload


def run_roco_experiment(config: ROCOConfig, objective: str, output_dir: str | Path, *, agent_config: AgentConfig | None = None, training: ROCOTrainingConfig | None = None, strategy_override: str | None = None, planner: LLMPlanner | None = None) -> dict[str, object]:
    output = Path(output_dir)
    agent_config = agent_config or AgentConfig(seed=config.seed)
    loaded = load_roco_v2(config)
    profile = inspect_dataset(roco_bundle(loaded, objective), objective=objective)
    planning_trace: LLMPlanningResult | None = None
    if planner is not None:
        planning_trace = planner.plan(profile, objective, ("clip_contrastive", "pretrained_feature_extraction"), agent_config=agent_config)
        write_planning_trace(planning_trace, output)
        if not planning_trace.accepted_plans:
            raise RuntimeError("LLM planner returned no valid ROCOv2 plan; see llm_planning_trace.json.")
        plan = planning_trace.accepted_plans[0]
    else:
        proposal = (lambda _context: {"strategy": strategy_override}) if strategy_override else None
        plan = plan_representation(profile, objective, config=agent_config, proposal=proposal)
    validation = validate_plan(profile, plan, memory_gb=agent_config.memory_gb, compute=agent_config.compute)
    if not validation.valid:
        raise ValueError("ROCOv2 plan rejected: " + "; ".join(issue.message for issue in validation.issues))
    train_cfg = training or ROCOTrainingConfig(output_dir=output, seed=config.seed, image_size=64, strategy=plan.strategy, device=agent_config.compute)
    train_cfg = replace(train_cfg, strategy=plan.strategy, preprocessing=plan.preprocessing)
    result = run_roco_training(loaded.splits.get("train", ()), loaded.splits.get("valid", ()), loaded.splits.get("test", ()), train_cfg)
    decisions = [{"event": "roco_schema", "schema": loaded.schema, "skipped_records": list(loaded.skipped_records)}]
    if planning_trace:
        decisions.append({"event": "llm_planning", "model": planning_trace.model, "accepted_candidates": [item.candidate_id for item in planning_trace.accepted_plans], "rejected_proposals": list(planning_trace.rejected_proposals)})
    decisions.extend([{ "event": "plan_selected", "strategy": plan.strategy, "objective": plan.objective, "rationale": list(plan.rationale)}, {"event": "training_complete", "device": result["device"], "epochs_ran": result["epochs_ran"]}])
    report_details = {"status": "completed", "strategy": plan.strategy, "encoder_backend": result["encoder_backend"], "device": result["device"], "epochs_ran": result["epochs_ran"], "test_pairs": result["test_pairs"], "metrics": result["metrics"], "checkpoint": result["checkpoint"], "embeddings": [str(output / "image_embeddings.npy"), str(output / "text_embeddings.npy")]}
    json_path, report_path = write_run_report(output, profile=profile, plan=plan, validation=validation, decisions=decisions, run_details=report_details)
    report_path.rename(output / "generated_report_1.md")
    payload = {"profile": profile.to_dict(), "plan": plan.to_dict(), "validation": validation.to_dict(), "dataset_schema": loaded.schema, "skipped_records": list(loaded.skipped_records), "training": result, "llm_planning": planning_trace.to_dict() if planning_trace else None, "report": str(output / "generated_report_1.md")}
    (output / "roco_run.json").write_text(json.dumps(payload, indent=2, default=str, sort_keys=True) + "\n")
    logging.info("ROCOv2 run complete: strategy=%s test_pairs=%s", plan.strategy, result["test_pairs"])
    return payload


def main() -> None:
    parser = argparse.ArgumentParser(description="Run the Project 3 agent on a local ROCOv2 layout.")
    parser.add_argument("--root", required=True, help="Directory containing split captions CSVs and extracted images or image ZIPs.")
    parser.add_argument("--objective", default="image-text retrieval")
    parser.add_argument("--output-dir", default="outputs/roco_v2")
    parser.add_argument("--seed", type=int, default=2026)
    parser.add_argument("--max-train-samples", type=int)
    parser.add_argument("--max-validation-samples", type=int)
    parser.add_argument("--max-test-samples", type=int)
    parser.add_argument("--batch-size", type=int, default=16)
    parser.add_argument("--epochs", type=int, default=3)
    parser.add_argument("--learning-rate", type=float, default=1e-3)
    parser.add_argument("--device", choices=("auto", "cpu", "cuda"), default="auto")
    parser.add_argument("--strategy", choices=("auto", "clip_contrastive", "pretrained_feature_extraction"), default="auto")
    parser.add_argument("--bayesian", action="store_true", help="Use real validation executions for Bayesian strategy selection.")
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
    dataset_config = ROCOConfig(Path(args.root), max_train_samples=args.max_train_samples, max_validation_samples=args.max_validation_samples, max_test_samples=args.max_test_samples, seed=args.seed)
    agent = AgentConfig(seed=args.seed, compute=args.device)
    strategy = args.strategy if args.strategy != "auto" else "clip_contrastive"
    training = ROCOTrainingConfig(Path(args.output_dir), seed=args.seed, batch_size=args.batch_size, epochs=args.epochs, learning_rate=args.learning_rate, device=args.device, strategy=strategy)
    llm_planner = None
    if args.planner == "llm":
        from .llm_planner import LLMPlannerConfig
        llm_planner = LLMPlanner(LLMPlannerConfig(provider=args.llm_provider, model=args.llm_model, api_key_env=args.llm_api_key_env, base_url=args.llm_base_url, max_validation_revisions=args.llm_max_validation_revisions, use_native_structured_output=not args.llm_no_native_structured_output))
    if args.planning_only:
        if llm_planner is None:
            parser.error("--planning-only requires --planner llm")
        print(json.dumps(run_roco_planning_only(dataset_config, args.objective, args.output_dir, planner=llm_planner, agent_config=agent), indent=2, default=str))
        return
    if args.bayesian:
        print(json.dumps(run_roco_bayesian_experiment(dataset_config, args.objective, args.output_dir, agent_config=agent, training=training, budget=args.bayesian_budget, max_decisions=args.max_bayesian_decisions, planner=llm_planner), indent=2, default=str))
    else:
        print(json.dumps(run_roco_experiment(dataset_config, args.objective, args.output_dir, agent_config=agent, training=training, strategy_override=None if args.strategy == "auto" else args.strategy, planner=llm_planner), indent=2, default=str))


if __name__ == "__main__":
    main()
