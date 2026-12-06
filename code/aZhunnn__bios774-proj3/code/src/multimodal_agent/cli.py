"""Single-command metadata inspection and planning interface."""

from __future__ import annotations

import argparse
import json
import logging
from pathlib import Path

from .contracts import AgentConfig, DatasetBundle
from .inspection import inspect_dataset
from .planning import plan_representation
from .llm_planner import LLMPlanner, LLMPlannerConfig, LLMPlanningResult, write_planning_trace
from .reporting import write_run_report
from .validation import validate_plan


def run(dataset_config: str | Path, objective: str, output_dir: str | Path, *, seed: int = 2026, memory_gb: float = 8.0, compute: str = "cpu", planner: LLMPlanner | None = None) -> dict[str, str | bool]:
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    payload = json.loads(Path(dataset_config).read_text())
    config = AgentConfig(seed=seed, memory_gb=memory_gb, compute=compute)
    profile = inspect_dataset(DatasetBundle.from_mapping(payload, objective=objective), objective=objective)
    planning_trace: LLMPlanningResult | None = None
    if planner is not None:
        planning_trace = planner.plan(profile, objective, ("clip_contrastive", "paired_omics_contrastive", "pretrained_feature_extraction", "multimodal_fusion"), agent_config=config)
        write_planning_trace(planning_trace, output_dir)
        if not planning_trace.accepted_plans:
            raise RuntimeError("LLM planner returned no valid metadata plan; see llm_planning_trace.json.")
        plan = planning_trace.accepted_plans[0]
    else:
        plan = plan_representation(profile, objective, config=config)
    validation = validate_plan(profile, plan, memory_gb=memory_gb, compute=compute)
    logging.info("selected strategy=%s objective=%s valid=%s", plan.strategy, plan.objective, validation.valid)
    json_path, report_path = write_run_report(output_dir, profile=profile, plan=plan, validation=validation, decisions=[{"event": "plan_selected", "strategy": plan.strategy, "objective": plan.objective, "rationale": list(plan.rationale)}])
    return {"valid": validation.valid, "strategy": plan.strategy, "json": str(json_path), "report": str(report_path), "llm_planning": bool(planning_trace)}


def main() -> None:
    parser = argparse.ArgumentParser(description="Run the Project 3 multimodal agent with one unified command.")
    parser.add_argument("--dataset-config", help="JSON metadata/config file for the metadata planning mode.")
    parser.add_argument("--dataset-path", help="Local ROCOv2 or Multiome root path.")
    parser.add_argument("--dataset-type", choices=("auto", "metadata", "roco", "multiome"), default="auto")
    parser.add_argument("--objective", required=True)
    parser.add_argument("--output-dir", default="outputs/project3_planning")
    parser.add_argument("--seed", type=int, default=2026)
    parser.add_argument("--memory-gb", type=float, default=8.0)
    parser.add_argument("--compute", default="cpu")
    parser.add_argument("--max-cells", type=int)
    parser.add_argument("--max-train-samples", type=int)
    parser.add_argument("--max-validation-samples", type=int)
    parser.add_argument("--max-test-samples", type=int)
    parser.add_argument("--max-rna-features", type=int, default=2000)
    parser.add_argument("--max-atac-features", type=int, default=5000)
    parser.add_argument("--latent-dim", type=int, default=16)
    parser.add_argument("--batch-size", type=int, default=32)
    parser.add_argument("--epochs", type=int, default=5)
    parser.add_argument("--learning-rate", type=float, default=1e-3)
    parser.add_argument("--planner", choices=("deterministic", "llm"), default="deterministic")
    parser.add_argument("--llm-model", default="gpt-4o-mini")
    parser.add_argument("--llm-provider", default="openai_compatible")
    parser.add_argument("--llm-api-key-env", help="Credential environment variable; defaults by provider.")
    parser.add_argument("--llm-base-url", help="Provider endpoint; defaults by provider.")
    parser.add_argument("--llm-max-validation-revisions", type=int, default=None, help="Maximum local validation-feedback revisions after a parsed plan.")
    parser.add_argument("--llm-no-native-structured-output", action="store_true", help="Use concise JSON prompting and local validation instead of provider-native JSON schema output.")
    parser.add_argument("--bayesian", action="store_true")
    parser.add_argument("--bayesian-budget", type=float, default=3.0)
    parser.add_argument("--max-bayesian-decisions", type=int, default=3)
    parser.add_argument("--planning-only", action="store_true", help="Inspect data and run LLM planning/validation without model training.")
    args = parser.parse_args()
    planner = None
    if args.planner == "llm":
        planner = LLMPlanner(LLMPlannerConfig(provider=args.llm_provider, model=args.llm_model, api_key_env=args.llm_api_key_env, base_url=args.llm_base_url, max_validation_revisions=args.llm_max_validation_revisions, use_native_structured_output=not args.llm_no_native_structured_output))
    if args.planning_only and planner is None:
        parser.error("--planning-only requires --planner llm; deterministic planning is not an LLM verification.")
    dataset_type = args.dataset_type
    if dataset_type == "auto":
        if args.dataset_path:
            path = Path(args.dataset_path)
            has_roco_captions = any(path.glob("*_captions.csv")) if path.exists() else False
            has_multiome_inputs = (
                path.suffix in {".h5", ".hdf5"}
                or any((path / name).exists() for name in ("rna", "atac", "filtered_feature_bc_matrix.h5", "filtered_peak_bc_matrix.h5"))
            ) if path.exists() else False
            dataset_type = "roco" if has_roco_captions or "roco" in path.name.lower() else ("multiome" if has_multiome_inputs or "multiome" in path.name.lower() else "metadata")
        else:
            dataset_type = "metadata"
    if dataset_type == "metadata":
        if not args.dataset_config:
            parser.error("--dataset-config is required for metadata mode.")
        result = run(args.dataset_config, args.objective, args.output_dir, seed=args.seed, memory_gb=args.memory_gb, compute=args.compute, planner=planner)
    elif not args.dataset_path:
        parser.error("--dataset-path is required for ROCOv2 or Multiome mode.")
    elif dataset_type == "roco":
        from .roco import ROCOConfig
        from .roco_training import ROCOTrainingConfig
        from .roco_workflow import run_roco_bayesian_experiment, run_roco_experiment, run_roco_planning_only
        path = Path(args.dataset_path)
        if args.planning_only:
            result = run_roco_planning_only(ROCOConfig(path, max_train_samples=args.max_train_samples, max_validation_samples=args.max_validation_samples, max_test_samples=args.max_test_samples, seed=args.seed), args.objective, args.output_dir, planner=planner, agent_config=AgentConfig(seed=args.seed, memory_gb=args.memory_gb, compute=args.compute))
            print(json.dumps(result, indent=2, default=str))
            return
        workflow = run_roco_bayesian_experiment if args.bayesian else run_roco_experiment
        result = workflow(
            ROCOConfig(path, max_train_samples=args.max_train_samples, max_validation_samples=args.max_validation_samples, max_test_samples=args.max_test_samples, seed=args.seed),
            args.objective,
            args.output_dir,
            agent_config=AgentConfig(seed=args.seed, memory_gb=args.memory_gb, compute=args.compute),
            training=ROCOTrainingConfig(Path(args.output_dir), seed=args.seed, batch_size=args.batch_size, epochs=args.epochs, learning_rate=args.learning_rate, embedding_dim=args.latent_dim, device=args.compute),
            planner=planner,
            **({"budget": args.bayesian_budget, "max_decisions": args.max_bayesian_decisions} if args.bayesian else {}),
        )
    else:
        from .multiome import MultiomeConfig
        from .multiome_training import MultiomeTrainingConfig
        from .multiome_workflow import run_multiome_bayesian_experiment, run_multiome_experiment, run_multiome_planning_only
        path = Path(args.dataset_path)
        matrix_path = path if path.is_file() and path.suffix in {".h5", ".hdf5"} else None
        if args.planning_only:
            result = run_multiome_planning_only(MultiomeConfig(path, rna_path=matrix_path, atac_path=matrix_path, max_cells=args.max_cells, max_rna_features=args.max_rna_features, max_atac_features=args.max_atac_features, latent_dim=args.latent_dim, seed=args.seed), args.objective, args.output_dir, planner=planner, agent_config=AgentConfig(seed=args.seed, memory_gb=args.memory_gb, compute=args.compute))
            print(json.dumps(result, indent=2, default=str))
            return
        workflow = run_multiome_bayesian_experiment if args.bayesian else run_multiome_experiment
        result = workflow(
            MultiomeConfig(path, rna_path=matrix_path, atac_path=matrix_path, max_cells=args.max_cells, max_rna_features=args.max_rna_features, max_atac_features=args.max_atac_features, latent_dim=args.latent_dim, seed=args.seed),
            args.objective,
            args.output_dir,
            agent_config=AgentConfig(seed=args.seed, memory_gb=args.memory_gb, compute=args.compute),
            training=MultiomeTrainingConfig(Path(args.output_dir), seed=args.seed, batch_size=args.batch_size, epochs=args.epochs, learning_rate=args.learning_rate, latent_dim=args.latent_dim, device=args.compute),
            planner=planner,
            **({"budget": args.bayesian_budget, "max_decisions": args.max_bayesian_decisions} if args.bayesian else {}),
        )
    print(json.dumps(result, indent=2, default=str))


if __name__ == "__main__":
    main()
