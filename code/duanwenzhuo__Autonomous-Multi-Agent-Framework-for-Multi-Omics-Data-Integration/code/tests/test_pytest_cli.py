from pathlib import Path
from types import SimpleNamespace

import main


def test_safe_parse_context_returns_empty_dict_on_invalid_json():
    parsed = main._safe_parse_context("{bad json", warn_message="ignored")

    assert parsed == {}


def test_derive_task_type_prefers_integration_classifier(monkeypatch):
    monkeypatch.setattr(main, "_is_integration_intent", lambda intent: True)

    assert main._derive_task_type("anything") == "integration"


def test_build_cli_workflow_params_uses_resolved_output_paths(monkeypatch, tmp_path):
    monkeypatch.setattr(
        main,
        "_resolve_output_paths",
        lambda **kwargs: (tmp_path / "job_dir", "artifact.h5ad"),
    )

    params = main._build_cli_workflow_params(
        data_path="input.h5ad",
        modality="RNA",
        task_type="integration",
        output_root=str(tmp_path),
        extra_params={"integration_method": "harmony"},
    )

    assert params["output_dir"] == str(tmp_path / "job_dir")
    assert params["filename"] == "artifact.h5ad"
    assert params["integration_method"] == "harmony"


def test_handle_preprocess_builds_expected_workflow_call(monkeypatch):
    captured = {}

    def fake_run_and_print_cli_workflow(**kwargs):
        captured.update(kwargs)
        return "ok"

    monkeypatch.setattr(main, "_run_and_print_cli_workflow", fake_run_and_print_cli_workflow)
    args = SimpleNamespace(input="mock.h5ad", modality="RNA", output="./out", careful=True, context='{"tissue":"lung"}')

    result = main.handle_preprocess(args)

    assert result == "ok"
    assert captured["data_path"] == "mock.h5ad"
    assert captured["task_intent"] == "RNA_PREPROCESS"
    assert captured["careful_mode"] is True
    assert captured["biological_context"] == {"tissue": "lung"}


def test_handle_integrate_flattens_single_input_and_sets_auto_tune(monkeypatch):
    captured = {}

    def fake_run_and_print_cli_workflow(**kwargs):
        captured.update(kwargs)
        return "ok"

    monkeypatch.setattr(main, "_run_and_print_cli_workflow", fake_run_and_print_cli_workflow)
    args = SimpleNamespace(
        input=["mock.h5ad"],
        method="harmony",
        metrics_mode="strict",
        output="./out",
        careful=False,
        tune=True,
    )

    main.handle_integrate(args)

    assert captured["data_path"] == "mock.h5ad"
    assert captured["task_intent"] == "RNA_INTEGRATION"
    assert captured["extra_params"]["integration_method"] == "harmony"
    assert captured["extra_params"]["auto_tune"] is True
    assert captured["extra_params"]["metrics_mode"] == "strict"


def test_handle_run_passes_method_and_fraction(monkeypatch):
    captured = {}

    def fake_run_and_print_cli_workflow(**kwargs):
        captured.update(kwargs)
        return "ok"

    monkeypatch.setattr(main, "_run_and_print_cli_workflow", fake_run_and_print_cli_workflow)
    monkeypatch.setattr(main, "_derive_task_type", lambda intent: "integration")
    args = SimpleNamespace(
        input="mock.h5ad",
        intent="RNA_INTEGRATION",
        modality="RNA",
        output="./out",
        careful=True,
        context=None,
        method="scanorama",
        run_all_methods=False,
        top1_only=True,
        benchmark_fraction=0.2,
        metrics_mode="lenient",
    )

    main.handle_run(args)

    assert captured["task_type"] == "integration"
    assert captured["extra_params"]["integration_method"] == "scanorama"
    assert captured["extra_params"]["benchmark_fraction"] == 0.2
    assert captured["extra_params"]["metrics_mode"] == "lenient"
    assert captured["careful_mode"] is True


def test_handle_code_loads_adata_and_delegates(monkeypatch):
    fake_adata = object()
    captured = {}

    monkeypatch.setattr(main, "_load_adata", lambda path: fake_adata)
    monkeypatch.setattr(main, "_print_agent_response", lambda response, success_message=None: captured.update({"printed": success_message, "response": response}))
    monkeypatch.setattr(main, "_run_code_request", lambda adata, request, output_dir: {"adata": adata, "request": request, "output": output_dir})
    args = SimpleNamespace(input="mock.h5ad", request="plot umap", output="./out")

    main.handle_code(args)

    assert captured["response"]["adata"] is fake_adata
    assert captured["response"]["request"] == "plot umap"
    assert captured["printed"] == "✓ 代码执行成功"


def test_create_parser_supports_validate_command():
    parser = main.create_parser()
    args = parser.parse_args(["validate"])

    assert args.command == "validate"
