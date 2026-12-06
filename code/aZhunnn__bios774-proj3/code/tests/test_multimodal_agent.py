import json
import csv
from pathlib import Path

import numpy as np
import pytest
from PIL import Image
from scipy import sparse

from multimodal_agent.contracts import AgentConfig, DatasetBundle
from multimodal_agent.feedback import evaluate_feedback
from multimodal_agent.inspection import inspect_dataset
from multimodal_agent.planning import plan_representation
from multimodal_agent.validation import validate_plan


def paired_image_text(*, labels=False, incomplete=False):
    ids = ["a", "b", "c"] if not incomplete else ["a", "b"]
    return {
        "modalities": {
            "images": {"type": "image", "format": "image_folder", "sample_ids": ids, "shape": [3, 224, 224]},
            "reports": {"type": "text", "format": "jsonl", "sample_ids": ["a", "b", "c"], "labels": ["normal", "abnormal"] if labels else []},
        }
    }


def paired_omics(*, labels=False):
    return {
        "modalities": {
            "rna": {"type": "scrna", "format": "mtx", "sample_ids": ["c1", "c2", "c3"], "n_features": 1000, "sparse": True, "nonnegative": True},
            "atac": {"type": "scatac", "format": "mtx", "sample_ids": ["c1", "c2", "c3"], "n_features": 2000, "sparse": True, "nonnegative": True, "labels": ["T", "B", "T"] if labels else []},
        }
    }


def test_inspection_reports_modalities_pairing_and_sparse_characteristics():
    profile = inspect_dataset(paired_omics(labels=True), objective="cluster cells")
    assert {item.modality_type for item in profile.modalities} == {"scrna", "scatac"}
    assert profile.pairing.paired
    assert profile.pairing.shared_count == 3
    assert profile.available_labels
    assert "sparse modality present" in profile.characteristics


def test_inspection_reports_expected_but_missing_modality():
    profile = inspect_dataset({"expected_modalities": ["image", "text"], "modalities": {"image": {"type": "image", "sample_ids": ["a"]}}})
    assert profile.missing_modalities == ("text",)


def test_paired_image_text_selects_clip_for_retrieval():
    profile = inspect_dataset(paired_image_text(), objective="image-text retrieval")
    plan = plan_representation(profile, "image-text retrieval")
    assert plan.strategy == "clip_contrastive"
    assert plan.objective == "retrieval"
    assert plan.encoders == {"images": "image_resnet_frozen", "reports": "text_biomedical_frozen"}
    assert validate_plan(profile, plan).valid


def test_paired_omics_selects_omics_strategy_and_count_aware_steps():
    profile = inspect_dataset(paired_omics(), objective="learn a joint embedding")
    plan = plan_representation(profile, "learn a joint embedding")
    assert plan.strategy == "paired_omics_contrastive"
    operations = {step.operation for step in plan.preprocessing}
    assert {"quality_control", "normalize_counts", "tfidf", "lsi"}.issubset(operations)
    assert validate_plan(profile, plan).valid


def test_labeled_and_unlabeled_objectives_differ():
    labeled = inspect_dataset(paired_image_text(labels=True))
    unlabeled = inspect_dataset(paired_image_text(labels=False))
    supervised = plan_representation(labeled, "supervised classification")
    exploratory = plan_representation(unlabeled, "supervised classification")
    assert supervised.strategy == "supervised_joint"
    assert exploratory.strategy != "supervised_joint"
    assert not validate_plan(unlabeled, supervised).valid


def test_incomplete_pairing_rejects_clip_and_falls_back_to_fusion():
    profile = inspect_dataset(paired_image_text(incomplete=True), objective="image-text retrieval")
    assert profile.pairing.pairing_type == "partial"
    plan = plan_representation(profile, "image-text retrieval")
    assert plan.strategy == "multimodal_fusion"
    assert plan.warnings
    assert validate_plan(profile, plan).valid


def test_feedback_is_bounded_and_metric_driven():
    revise = evaluate_feedback({"recall_at_5": 0.2}, revision_index=0, max_revisions=1, objective="retrieval")
    stop = evaluate_feedback({"recall_at_5": 0.2}, revision_index=1, max_revisions=1, objective="retrieval")
    good = evaluate_feedback({"recall_at_5": 0.8}, revision_index=0, max_revisions=1, objective="retrieval")
    assert revise.action == "revise"
    assert stop.action == "stop"
    assert good.action == "stop"


def test_cli_metadata_run_writes_machine_readable_report(tmp_path: Path):
    from multimodal_agent.cli import run

    config_path = tmp_path / "dataset.json"
    config_path.write_text(json.dumps(paired_image_text()))
    result = run(config_path, "image-text retrieval", tmp_path / "output")
    assert result["valid"] is True
    assert (tmp_path / "output" / "agent_run.json").exists()
    assert (tmp_path / "output" / "generated_report.md").exists()


def test_low_memory_rejects_expensive_plan():
    profile = inspect_dataset(paired_image_text(), objective="image-text retrieval")
    plan = plan_representation(profile, "image-text retrieval", AgentConfig(memory_gb=1.0))
    assert not plan.supported or plan.strategy == "multimodal_fusion"


def _make_roco_fixture(root: Path, n_train=6, n_valid=3, n_test=3):
    for split, count in (("train", n_train), ("valid", n_valid), ("test", n_test)):
        image_dir = root / f"{split}_images"
        image_dir.mkdir(parents=True)
        with (root / f"{split}_captions.csv").open("w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle)
            writer.writerow(["image_filename", "caption"])
            for index in range(count):
                name = f"ROCOv2_2023_{split}_{index:06d}.jpg"
                image = np.zeros((12, 12, 3), dtype=np.uint8)
                image[:, :, index % 3] = 255
                Image.fromarray(image).save(image_dir / name)
                writer.writerow([name, f"radiology finding {index % 2}"])


def test_roco_schema_pairing_and_invalid_record_handling(tmp_path: Path):
    from multimodal_agent.roco import ROCOConfig, load_roco_v2, roco_bundle

    _make_roco_fixture(tmp_path, n_train=2, n_valid=1, n_test=1)
    with (tmp_path / "train_captions.csv").open("a", encoding="utf-8") as handle:
        handle.write("missing.jpg,caption with missing image\n")
    loaded = load_roco_v2(ROCOConfig(tmp_path))
    assert len(loaded.splits["train"]) == 2
    assert any(item["reason"] == "image_missing" for item in loaded.skipped_records)
    profile = inspect_dataset(roco_bundle(loaded), "image-text retrieval")
    assert profile.pairing.paired
    assert profile.pairing.shared_count == 4


def test_roco_lightweight_end_to_end_smoke(tmp_path: Path):
    from multimodal_agent.roco import ROCOConfig, load_roco_v2
    from multimodal_agent.roco_training import ROCOTrainingConfig
    from multimodal_agent.roco_workflow import run_roco_experiment

    _make_roco_fixture(tmp_path, n_train=4, n_valid=2, n_test=2)
    output = tmp_path / "output"
    result = run_roco_experiment(
        ROCOConfig(tmp_path),
        "image-text retrieval",
        output,
        training=ROCOTrainingConfig(output, epochs=1, batch_size=2, image_size=12, text_dim=32, embedding_dim=8, max_train_steps=2),
    )
    assert result["training"]["test_pairs"] == 2
    assert (output / "image_embeddings.npy").exists()
    assert (output / "text_embeddings.npy").exists()
    assert (output / "checkpoints" / "best.pt").exists()
    assert (output / "retrieval_results.json").exists()
    assert (output / "generated_report_1.md").exists()
    assert result["training"]["metrics"]["n_pairs"] == 2
    assert result["training"]["encoder_backend"] == "lightweight_trainable_contrastive"


def test_roco_bayesian_execution_uses_real_validation_and_final_test(tmp_path: Path):
    from multimodal_agent.roco import ROCOConfig
    from multimodal_agent.roco_training import ROCOTrainingConfig
    from multimodal_agent.roco_workflow import run_roco_bayesian_experiment

    _make_roco_fixture(tmp_path, n_train=4, n_valid=2, n_test=2)
    output = tmp_path / "bayesian-output"
    result = run_roco_bayesian_experiment(
        ROCOConfig(tmp_path),
        "image-text retrieval",
        output,
        training=ROCOTrainingConfig(output, epochs=1, batch_size=2, image_size=12, text_dim=32, embedding_dim=8, max_train_steps=1),
        budget=3.0,
        max_decisions=2,
    )
    assert len(result["candidate_plans"]) == 2
    assert result["bayesian"]["validation_runs"]
    assert all(run["result"]["phase"] == "validation" for run in result["bayesian"]["validation_runs"])
    assert result["training"]["test_pairs"] == 2
    assert result["bayesian"]["final_result"]["phase"] == "test"
    assert (output / "bayesian_execution.json").exists()
    assert (output / "generated_report_1.md").exists()


def _write_sparse_10x_fixture(root: Path, n_cells=12):
    rng = np.random.default_rng(44)
    barcodes = [f"cell-{index}" for index in range(n_cells)]
    for name, n_features, density in (("rna", 10, 0.35), ("atac", 14, 0.2)):
        directory = root / name
        directory.mkdir(parents=True)
        values = sparse.random(n_cells, n_features, density=density, random_state=44, data_rvs=lambda size: rng.integers(1, 5, size=size)).tocsr()
        sparse.save_npz(directory / "matrix.npz", values)
        (directory / "barcodes.tsv").write_text("".join(f"{barcode}\n" for barcode in barcodes))
        (directory / "features.tsv").write_text("".join(f"feature-{index}\tfeature-{index}\n" for index in range(n_features)))
    (root / "labels.csv").write_text("barcode,cell_type\n" + "".join(f"cell-{index},{'T' if index % 2 else 'B'}\n" for index in range(n_cells)))


def test_multiome_sparse_loader_aligns_barcodes_and_plans_omics_strategy(tmp_path: Path):
    from multimodal_agent.multiome import MultiomeConfig, load_multiome, multiome_bundle

    _write_sparse_10x_fixture(tmp_path)
    data = load_multiome(MultiomeConfig(tmp_path, rna_path=tmp_path / "rna", atac_path=tmp_path / "atac", labels_path=tmp_path / "labels.csv", max_rna_features=6, max_atac_features=8))
    assert data.rna.matrix.shape[0] == data.atac.matrix.shape[0] == 12
    assert sparse.issparse(data.rna.matrix)
    assert data.rna.barcodes == data.atac.barcodes
    profile = inspect_dataset(multiome_bundle(data), "learn a joint embedding")
    plan = plan_representation(profile, "learn a joint embedding")
    assert plan.strategy == "paired_omics_contrastive"
    assert validate_plan(profile, plan).valid


def test_multiome_sparse_end_to_end_smoke(tmp_path: Path):
    from multimodal_agent.multiome import MultiomeConfig
    from multimodal_agent.multiome_training import MultiomeTrainingConfig
    from multimodal_agent.multiome_workflow import run_multiome_experiment

    _write_sparse_10x_fixture(tmp_path, n_cells=12)
    output = tmp_path / "output"
    result = run_multiome_experiment(
        MultiomeConfig(tmp_path, rna_path=tmp_path / "rna", atac_path=tmp_path / "atac", labels_path=tmp_path / "labels.csv", max_rna_features=6, max_atac_features=8, latent_dim=4),
        "learn a joint embedding and cluster cells",
        output,
        training=MultiomeTrainingConfig(output, epochs=1, batch_size=4, latent_dim=4, n_clusters=2),
    )
    assert result["plan"]["strategy"] == "paired_omics_contrastive"
    assert (output / "rna_embeddings.npy").exists()
    assert (output / "atac_embeddings.npy").exists()
    assert (output / "joint_embeddings.npy").exists()
    assert (output / "checkpoints" / "best.pt").exists()
    assert (output / "evaluation_metrics.json").exists()
    assert (output / "generated_report_2.md").exists()
    assert result["training"]["metrics"]["n_test_cells"] == 1 if "n_test_cells" in result["training"]["metrics"] else result["training"]["test_cells"] == 1


def test_multiome_loader_accepts_single_10x_h5_with_rna_and_atac_features(tmp_path: Path):
    h5py = pytest.importorskip("h5py")
    from multimodal_agent.multiome import MultiomeConfig, load_multiome

    matrix = sparse.csc_matrix(np.array([
        [1, 0, 2], [0, 3, 0], [4, 0, 1],
        [0, 1, 0], [2, 0, 3], [1, 1, 0],
    ], dtype=np.int32))
    path = tmp_path / "filtered_feature_bc_matrix.h5"
    with h5py.File(path, "w") as handle:
        group = handle.create_group("matrix")
        group.create_dataset("data", data=matrix.data)
        group.create_dataset("indices", data=matrix.indices)
        group.create_dataset("indptr", data=matrix.indptr)
        group.create_dataset("shape", data=matrix.shape)
        group.create_dataset("barcodes", data=np.asarray([b"c1", b"c2", b"c3"]))
        features = group.create_group("features")
        features.create_dataset("id", data=np.asarray([b"g1", b"g2", b"g3", b"p1", b"p2", b"p3"]))
        features.create_dataset("name", data=np.asarray([b"G1", b"G2", b"G3", b"P1", b"P2", b"P3"]))
        features.create_dataset("feature_type", data=np.asarray([b"Gene Expression"] * 3 + [b"Peaks"] * 3))
    loaded = load_multiome(MultiomeConfig(path, max_cells=3, max_rna_features=None, max_atac_features=None))
    assert loaded.rna.matrix.shape == (3, 3)
    assert loaded.atac.matrix.shape == (3, 3)
    assert loaded.rna.barcodes == loaded.atac.barcodes == ("c1", "c2", "c3")
    assert loaded.rna.features == ("G1", "G2", "G3")
    assert loaded.atac.features == ("P1", "P2", "P3")
    assert loaded.schema["rna_source"] == str(path)
    assert loaded.schema["atac_source"] == str(path)


def test_multiome_bayesian_execution_compares_two_executable_strategies(tmp_path: Path):
    from multimodal_agent.multiome import MultiomeConfig
    from multimodal_agent.multiome_training import MultiomeTrainingConfig
    from multimodal_agent.multiome_workflow import run_multiome_bayesian_experiment

    _write_sparse_10x_fixture(tmp_path, n_cells=12)
    output = tmp_path / "bayesian-output"
    result = run_multiome_bayesian_experiment(
        MultiomeConfig(tmp_path, rna_path=tmp_path / "rna", atac_path=tmp_path / "atac", labels_path=tmp_path / "labels.csv", max_rna_features=6, max_atac_features=8, latent_dim=4),
        "learn a joint embedding and cluster cells",
        output,
        training=MultiomeTrainingConfig(output, epochs=1, batch_size=4, latent_dim=4, n_clusters=2),
        budget=4.0,
        max_decisions=2,
    )
    assert len(result["candidate_plans"]) == 2
    assert "two executable Multiome strategies" in result["comparison_status"]
    assert result["bayesian"]["validation_runs"]
    assert len({run["candidate_id"] for run in result["bayesian"]["validation_runs"]}) == 2
    assert result["bayesian"]["final_result"]["phase"] == "test"
    assert (output / "generated_report_2.md").exists()


def test_llm_planner_accepts_registry_valid_plans_and_records_rejections(tmp_path: Path):
    from multimodal_agent.llm_planner import LLMPlanner, LLMPlannerConfig, write_planning_trace

    profile = inspect_dataset(paired_image_text(), "image-text retrieval")
    response = {
        "plans": [
            {
                "strategy": "clip_contrastive",
                "objective": "retrieval",
                "encoders": {"images": "image_resnet_frozen", "reports": "text_biomedical_frozen"},
                "fusion": "projection_heads",
                "preprocessing": ["resize", "normalize", "tokenize", "truncate", "handle_missing_text"],
                "training_objective": "paired contrastive retrieval",
                "evaluation_metrics": ["cross_modal_retrieval"],
                "downstream_analysis": ["retrieval"],
                "rationale": ["Exact image-text pairing supports a shared contrastive space."],
                "assumptions": ["Captions are available for paired observations."],
            },
            {"strategy": "invented_model", "objective": "retrieval", "rationale": ["unsupported"]},
        ],
        "assumptions": ["Synthetic fixture only."],
    }
    planner = LLMPlanner(LLMPlannerConfig(model="mock-model"), transport=lambda _payload, _config: response)
    result = planner.plan(profile, "image-text retrieval", ("clip_contrastive", "pretrained_feature_extraction"))
    assert len(result.accepted_plans) == 1
    assert result.accepted_plans[0].strategy == "clip_contrastive"
    assert len(result.rejected_proposals) == 1
    trace = write_planning_trace(result, tmp_path)
    saved = json.loads(trace.read_text())
    assert saved["model"] == "mock-model"
    assert saved["rejected_proposals"][0]["reason"]


def test_llm_planner_rejects_invalid_json_and_missing_credentials(monkeypatch):
    from multimodal_agent.llm_planner import LLMPlanner, LLMPlannerConfig, LLMPlanningError, _http_transport

    profile = inspect_dataset(paired_image_text(), "image-text retrieval")
    planner = LLMPlanner(LLMPlannerConfig(model="mock"), transport=lambda _payload, _config: "not-json")
    with pytest.raises(LLMPlanningError, match="invalid JSON"):
        planner.plan(profile, "image-text retrieval", ("clip_contrastive",))
    monkeypatch.delenv("TEST_LLM_KEY", raising=False)
    with pytest.raises(LLMPlanningError, match="credentials unavailable"):
        _http_transport({}, LLMPlannerConfig(api_key_env="TEST_LLM_KEY"))


def test_anthropic_transport_uses_project2_credential_convention_without_leaking_key(monkeypatch):
    import multimodal_agent.llm_planner as module
    from multimodal_agent.llm_planner import LLMPlannerConfig, _http_transport
    import json as json_module

    class Response:
        def __enter__(self):
            return self

        def __exit__(self, *_args):
            return False

        def read(self):
            return b'{"content":[{"type":"text","text":"{\\"plans\\":[]}"}]}'

    captured = {}

    def fake_urlopen(request, timeout):
        captured["request"] = request
        captured["timeout"] = timeout
        return Response()

    monkeypatch.setenv("ANTHROPIC_API_KEY", "test-secret-never-written")
    monkeypatch.setattr(module, "urlopen", fake_urlopen)
    result = _http_transport(
        {"messages": [{"content": "system"}, {"content": "user"}]},
        LLMPlannerConfig(provider="anthropic", model="claude-haiku-5-5"),
    )
    assert '"plans":[]' in result
    assert captured["request"].full_url == "https://api.anthropic.com/v1/messages"
    assert captured["request"].get_header("X-api-key") == "test-secret-never-written"
    body = json_module.loads(captured["request"].data)
    assert body["output_config"]["format"]["type"] == "json_schema"
    assert "maxItems" not in json_module.dumps(body["output_config"]["format"]["schema"])
    assert "test-secret-never-written" not in result


def test_anthropic_response_extracts_one_text_block_with_safe_metadata():
    from multimodal_agent.llm_planner import _extract_anthropic_text

    result = _extract_anthropic_text(
        {"content": [{"type": "text", "text": '{"plans": []}'}], "stop_reason": "end_turn", "usage": {"output_tokens": 4}},
        response_status=200,
    )
    assert str(result) == '{"plans": []}'
    assert result.metadata["content_block_types"] == ["text"]
    assert result.metadata["response_extraction_status"] == "success"
    assert result.metadata["http_status"] == 200


def test_anthropic_response_combines_text_blocks_and_skips_thinking():
    from multimodal_agent.llm_planner import _extract_anthropic_text

    result = _extract_anthropic_text(
        {
            "content": [
                {"type": "thinking", "thinking": "internal reasoning that is not a plan"},
                {"type": "text", "text": '{"plans":'},
                {"type": "text", "text": " [], \"assumptions\": []}"},
            ],
            "stop_reason": "end_turn",
        }
    )
    assert str(result) == '{"plans":\n [], "assumptions": []}'
    assert result.metadata["content_block_types"] == ["thinking", "text", "text"]
    assert result.metadata["skipped_block_types"] == ["thinking"]


@pytest.mark.parametrize(
    ("content", "expected_status"),
    [
        ([], "empty_content"),
        ([{"type": "text"}], "text_block_missing_text"),
        ([{"type": "tool_use", "id": "tool-1", "name": "emit_plan", "input": {}}], "unsupported_content_block"),
        ([{"type": "image", "source": {}}], "unsupported_content_block"),
        ([{"type": "redacted_thinking", "data": "opaque"}], "no_usable_text"),
    ],
)
def test_anthropic_response_rejects_unusable_or_non_text_blocks(content, expected_status):
    from multimodal_agent.llm_planner import LLMPlanningError, _extract_anthropic_text

    with pytest.raises(LLMPlanningError) as raised:
        _extract_anthropic_text({"content": content, "stop_reason": "end_turn", "usage": {"input_tokens": 12}})
    error = raised.value
    assert error.diagnostics["response_extraction_status"] == expected_status
    assert error.diagnostics["stop_reason"] == "end_turn"
    assert "content_block_types" in error.diagnostics
    assert "input_tokens" in error.diagnostics["usage"]


def test_anthropic_response_diagnostics_do_not_include_response_content_or_credentials():
    from multimodal_agent.llm_planner import LLMPlanningError, _extract_anthropic_text

    secret = "secret-api-key-value"
    with pytest.raises(LLMPlanningError) as raised:
        _extract_anthropic_text(
            {"content": [{"type": "tool_use", "input": {"secret": secret}}], "stop_reason": "tool_use"}
        )
    assert secret not in str(raised.value)
    assert secret not in json.dumps(raised.value.diagnostics)


def test_anthropic_http_400_extracts_sanitized_error_category(monkeypatch):
    import io
    from urllib.error import HTTPError
    import multimodal_agent.llm_planner as module
    from multimodal_agent.llm_planner import LLMPlannerConfig, LLMPlanningError, _http_transport

    error_body = b'{"type":"error","error":{"type":"invalid_request_error","message":"invalid schema: maxItems is unsupported; Authorization: Bearer secret-value"}}'

    def fake_urlopen(_request, timeout):
        raise HTTPError("https://api.anthropic.com/v1/messages", 400, "Bad Request", {}, io.BytesIO(error_body))

    monkeypatch.setenv("ANTHROPIC_API_KEY", "test-secret-never-written")
    monkeypatch.setattr(module, "urlopen", fake_urlopen)
    with pytest.raises(LLMPlanningError) as raised:
        _http_transport({"messages": [{"content": "system"}, {"content": "user"}]}, LLMPlannerConfig(provider="anthropic"))
    assert raised.value.diagnostics["http_status"] == 400
    assert raised.value.diagnostics["error_category"] == "unsupported_structured_output"
    assert "maxItems" in raised.value.diagnostics["provider_message"]
    assert "secret-value" not in str(raised.value.diagnostics)
    assert "test-secret-never-written" not in str(raised.value.diagnostics)


def test_anthropic_http_400_invalid_model_is_classified_without_request_leakage(monkeypatch):
    import io
    from urllib.error import HTTPError
    import multimodal_agent.llm_planner as module
    from multimodal_agent.llm_planner import LLMPlannerConfig, LLMPlanningError, _http_transport

    error_body = b'{"type":"error","error":{"type":"not_found_error","message":"model claude-does-not-exist was not found"}}'

    def fake_urlopen(_request, timeout):
        raise HTTPError("https://api.anthropic.com/v1/messages", 400, "Bad Request", {}, io.BytesIO(error_body))

    monkeypatch.setenv("ANTHROPIC_API_KEY", "test-secret-never-written")
    monkeypatch.setattr(module, "urlopen", fake_urlopen)
    with pytest.raises(LLMPlanningError) as raised:
        _http_transport({"messages": [{"content": "system"}, {"content": "user"}]}, LLMPlannerConfig(provider="anthropic", model="claude-does-not-exist"))
    assert raised.value.diagnostics["error_category"] == "invalid_model"
    assert raised.value.diagnostics["http_status"] == 400
    assert "test-secret-never-written" not in str(raised.value)


def test_anthropic_schema_uses_only_supported_structured_output_constraints():
    from multimodal_agent.llm_planner import PLAN_JSON_SCHEMA
    from multimodal_agent.preprocessing import preprocessing_operation_schema

    forbidden = {"minimum", "maximum", "exclusiveMinimum", "exclusiveMaximum", "multipleOf", "minLength", "maxLength", "minProperties", "maxProperties", "maxItems", "uniqueItems", "oneOf", "anyOf", "not"}
    found = set()

    def visit(value):
        if isinstance(value, dict):
            found.update(set(value) & forbidden)
            for child in value.values():
                visit(child)
        elif isinstance(value, list):
            for child in value:
                visit(child)

    visit(PLAN_JSON_SCHEMA)
    assert found == set()
    assert '"additionalProperties": false' in json.dumps(PLAN_JSON_SCHEMA)
    assert "minimum" in json.dumps(preprocessing_operation_schema(provider="local"))


def test_anthropic_schema_is_the_registry_derived_request_schema():
    from multimodal_agent.llm_planner import LLMPlanner, encoder_schema
    from multimodal_agent.preprocessing import preprocessing_operation_schema

    profile = inspect_dataset(paired_omics(), "learn a joint embedding")
    payload = LLMPlanner()._payload(profile, "learn a joint embedding", ("paired_omics_contrastive",), AgentConfig())
    request_schema = json.loads(payload["messages"][1]["content"])["required_response_schema"]["properties"]["plans"]["items"]["properties"]["preprocessing"]["items"]
    assert request_schema == preprocessing_operation_schema(provider="anthropic")
    assert "anyOf" not in request_schema
    assert "oneOf" not in request_schema
    assert request_schema["required"] == ["modality", "operation", "parameters"]
    assert request_schema["properties"]["operation"]["enum"]
    parameter_schema = request_schema["properties"]["parameters"]
    assert parameter_schema["type"] == "array"
    assert parameter_schema["items"]["required"] == ["name", "value", "value_type"]
    assert parameter_schema["items"]["additionalProperties"] is False
    assert len(json.dumps(request_schema)) < 2000
    encoders = json.loads(payload["messages"][1]["content"])["required_response_schema"]["properties"]["plans"]["items"]["properties"]["encoders"]
    assert encoders == encoder_schema(profile)
    assert encoders["required"] == ["rna", "atac"]
    assert encoders["properties"]["rna"]["enum"] == ["scrna_lsi", "generic_tabular"]
    assert encoders["properties"]["atac"]["enum"] == ["scatac_lsi", "generic_tabular"]


def test_encoder_schema_uses_image_text_roles_and_registered_values():
    from multimodal_agent.llm_planner import LLMPlanner, encoder_schema

    profile = inspect_dataset(paired_image_text(), "image-text retrieval")
    payload = LLMPlanner()._payload(profile, "image-text retrieval", ("clip_contrastive",), AgentConfig())
    schema = json.loads(payload["messages"][1]["content"])["required_response_schema"]["properties"]["plans"]["items"]["properties"]["encoders"]
    assert schema == encoder_schema(profile)
    assert schema["required"] == ["image", "text"]
    assert schema["properties"]["image"]["enum"] == ["image_resnet_frozen", "generic_tabular"]
    assert schema["properties"]["text"]["enum"] == ["text_biomedical_frozen", "generic_tabular"]
    assert len(json.dumps(schema)) < 500


def test_encoder_validation_revision_corrects_descriptive_multiome_mapping():
    from multimodal_agent.llm_planner import LLMPlanner, LLMPlannerConfig
    from multimodal_agent.preprocessing import plan_preprocessing

    profile = inspect_dataset(paired_omics(), "learn a joint embedding")
    operations = [step.operation for step in plan_preprocessing(profile)]
    base = {"strategy": "paired_omics_contrastive", "objective": "joint_embedding", "fusion": "projection_heads", "preprocessing": operations, "training_objective": "paired alignment", "evaluation_metrics": ["embedding_alignment"], "downstream_analysis": ["clustering"], "rationale": ["Paired modalities."]}
    invalid = {"plans": [{**base, "encoders": {"atac": "scatac_lsi", "modality": "paired_rna_atac_exact_pairs"}}], "assumptions": []}
    valid = {"plans": [{**base, "encoders": {"rna": "scrna_lsi", "atac": "scatac_lsi"}}], "assumptions": []}
    calls = []

    def transport(payload, _config):
        calls.append(json.loads(payload["messages"][1]["content"]))
        return invalid if len(calls) == 1 else valid

    result = LLMPlanner(LLMPlannerConfig(max_validation_revisions=1), transport=transport).plan(profile, "learn a joint embedding", ("paired_omics_contrastive",))
    assert len(result.accepted_plans) == 1
    assert result.accepted_plans[0].encoders == {"rna": "scrna_lsi", "atac": "scatac_lsi"}
    assert result.validation_revision_count == 1
    assert result.rejected_proposals[0]["proposal"]["encoders"]["modality"] == "paired_rna_atac_exact_pairs"
    assert calls[1]["validation_feedback"]


def test_encoder_validation_rejects_unknown_roco_role_without_inventing_mapping():
    from multimodal_agent.llm_planner import LLMPlanner

    profile = inspect_dataset(paired_image_text(), "image-text retrieval")
    response = {"plans": [{"strategy": "clip_contrastive", "objective": "retrieval", "encoders": {"image": "image_resnet_frozen", "modality": "paired_image_text"}, "fusion": "projection_heads", "preprocessing": ["resize", "normalize", "tokenize", "truncate", "handle_missing_text"], "training_objective": "retrieval", "evaluation_metrics": ["cross_modal_retrieval"], "downstream_analysis": ["retrieval"], "rationale": ["Paired observations."]}], "assumptions": []}
    result = LLMPlanner(transport=lambda _payload, _config: response).plan(profile, "image-text retrieval", ("clip_contrastive",))
    assert not result.accepted_plans
    assert "exactly modality roles" in result.rejected_proposals[0]["reason"]


def test_compact_preprocessing_entries_decode_losslessly_and_prompt_states_required_parameters():
    from multimodal_agent.llm_planner import LLMPlanner
    from multimodal_agent.preprocessing import normalize_preprocessing_steps

    profile = inspect_dataset(paired_omics(), "learn a joint embedding")
    steps = [
        {"modality": "rna", "operation": "quality_control", "parameters": [{"name": "count_aware", "value": "true", "value_type": "boolean"}]},
        {"modality": "rna", "operation": "normalize_counts", "parameters": [{"name": "method", "value": "library_size_log1p", "value_type": "string"}]},
        {"modality": "rna", "operation": "select_features", "parameters": [{"name": "method", "value": "highly_variable", "value_type": "string"}, {"name": "max_features", "value": "2000", "value_type": "integer"}]},
        {"modality": "atac", "operation": "filter_sparse_features", "parameters": [{"name": "min_cells", "value": "3", "value_type": "integer"}]},
        {"modality": "atac", "operation": "tfidf", "parameters": []},
        {"modality": "atac", "operation": "lsi", "parameters": [{"name": "components", "value": "50", "value_type": "integer"}]},
    ]
    normalized = normalize_preprocessing_steps(profile, steps)
    assert next(item for item in normalized if item.operation == "normalize_counts").parameters == {"method": "library_size_log1p"}
    assert next(item for item in normalized if item.operation == "lsi").parameters == {"components": 50}
    payload = LLMPlanner()._payload(profile, "learn a joint embedding", ("paired_omics_contrastive",), AgentConfig())
    prompt = payload["messages"][1]["content"]
    assert '"operation": "normalize_counts"' in prompt
    assert '"required_parameters": ["method"]' in prompt


def test_compact_preprocessing_entries_reject_invalid_values_and_duplicates():
    from multimodal_agent.preprocessing import normalize_preprocessing_steps

    profile = inspect_dataset(paired_omics(), "learn a joint embedding")
    valid = [{"modality": "rna", "operation": "quality_control", "parameters": [{"name": "count_aware", "value": "true", "value_type": "boolean"}]}, {"modality": "rna", "operation": "normalize_counts", "parameters": [{"name": "method", "value": "library_size_log1p", "value_type": "string"}]}, {"modality": "rna", "operation": "select_features", "parameters": [{"name": "method", "value": "highly_variable", "value_type": "string"}, {"name": "max_features", "value": "2000", "value_type": "integer"}]}, {"modality": "atac", "operation": "filter_sparse_features", "parameters": [{"name": "min_cells", "value": "3", "value_type": "integer"}]}, {"modality": "atac", "operation": "tfidf", "parameters": []}, {"modality": "atac", "operation": "lsi", "parameters": [{"name": "components", "value": "50", "value_type": "integer"}]}]
    with pytest.raises(ValueError, match="invalid integer"):
        normalize_preprocessing_steps(profile, [{**valid[0]}, {**valid[1]}, {**valid[2]}, {**valid[3], "parameters": [{"name": "min_cells", "value": "zero", "value_type": "integer"}]}, *valid[4:]])
    with pytest.raises(ValueError, match="duplicate parameter"):
        normalize_preprocessing_steps(profile, [{**valid[0], "parameters": [{"name": "count_aware", "value": "true", "value_type": "boolean"}, {"name": "count_aware", "value": "false", "value_type": "boolean"}]}, *valid[1:]])
    with pytest.raises(ValueError, match="missing required parameters"):
        normalize_preprocessing_steps(profile, [{**valid[0]}, {**valid[1], "parameters": []}, *valid[2:]])


def test_structured_preprocessing_numeric_ranges_remain_local_only():
    from multimodal_agent.preprocessing import normalize_preprocessing_steps

    profile = inspect_dataset(paired_omics(), "learn a joint embedding")
    valid = [{"modality": "rna", "operation": "quality_control", "parameters": {"count_aware": True}}, {"modality": "rna", "operation": "normalize_counts", "parameters": {"method": "library_size_log1p"}}, {"modality": "rna", "operation": "select_features", "parameters": {"method": "highly_variable", "max_features": 2000}}, {"modality": "atac", "operation": "filter_sparse_features", "parameters": {"min_cells": 3}}, {"modality": "atac", "operation": "tfidf", "parameters": {}}, {"modality": "atac", "operation": "lsi", "parameters": {"components": 50}}]
    with pytest.raises(ValueError, match="outside its supported schema"):
        normalize_preprocessing_steps(profile, [{**valid[0]}, {**valid[1]}, {**valid[2], "parameters": {"method": "highly_variable", "max_features": 0}}, *valid[3:]])
    with pytest.raises(ValueError, match="outside its supported schema"):
        normalize_preprocessing_steps(profile, [*valid[:5], {**valid[5], "parameters": {"components": 1}}])


def test_missing_required_parameter_gets_validation_revision_and_is_audited():
    from multimodal_agent.llm_planner import LLMPlanner, LLMPlannerConfig

    profile = inspect_dataset(paired_omics(), "learn a joint embedding")
    operations = [
        {"modality": "rna", "operation": "quality_control", "parameters": {"count_aware": True}},
        {"modality": "rna", "operation": "normalize_counts", "parameters": {"method": "library_size_log1p"}},
        {"modality": "rna", "operation": "select_features", "parameters": {"method": "highly_variable", "max_features": 2000}},
        {"modality": "atac", "operation": "filter_sparse_features", "parameters": {"min_cells": 3}},
        {"modality": "atac", "operation": "tfidf", "parameters": {}},
        {"modality": "atac", "operation": "lsi", "parameters": {"components": 50}},
    ]
    invalid = {"plans": [{"strategy": "paired_omics_contrastive", "objective": "joint_embedding", "encoders": {"rna": "scrna_lsi", "atac": "scatac_lsi"}, "fusion": "projection_heads", "preprocessing": [{**operations[0]}, {**operations[1], "parameters": {}}, *operations[2:]], "rationale": ["Paired modalities."]}]}
    valid = {"plans": [{"strategy": "paired_omics_contrastive", "objective": "joint_embedding", "encoders": {"rna": "scrna_lsi", "atac": "scatac_lsi"}, "fusion": "projection_heads", "preprocessing": operations, "rationale": ["Corrected executable plan."]}]}
    calls = []

    def transport(payload, _config):
        calls.append(json.loads(payload["messages"][1]["content"]))
        return invalid if len(calls) == 1 else valid

    result = LLMPlanner(LLMPlannerConfig(max_retries=1), transport=transport).plan(profile, "learn a joint embedding", ("paired_omics_contrastive",))
    assert len(result.accepted_plans) == 1
    assert result.api_retry_count == 0
    assert result.validation_revision_count == 1
    assert result.attempts[0]["retry_kind"] == "validation_revision"
    assert len(result.proposals) == 2
    assert any("missing required parameters" in item["reason"] for item in result.rejected_proposals)
    assert calls[1]["validation_feedback"][0]["reason"].startswith("operation 'normalize_counts'")


def test_validation_revision_budget_exhaustion_preserves_rejected_attempts():
    from multimodal_agent.llm_planner import LLMPlanner, LLMPlannerConfig

    profile = inspect_dataset(paired_omics(), "learn a joint embedding")
    invalid = {"plans": [{"strategy": "paired_omics_contrastive", "objective": "joint_embedding", "encoders": {"rna": "scrna_lsi", "atac": "scatac_lsi"}, "fusion": "projection_heads", "preprocessing": [], "rationale": ["Incomplete."]}]}
    calls = []

    def transport(_payload, _config):
        calls.append(1)
        return invalid

    result = LLMPlanner(LLMPlannerConfig(max_retries=1, max_validation_revisions=1), transport=transport).plan(profile, "learn a joint embedding", ("paired_omics_contrastive",))
    assert len(calls) == 2
    assert not result.accepted_plans
    assert result.planning_status == "local_validation_failure"
    assert result.validation_revision_count == 1
    assert result.api_retry_count == 0
    assert [item["retry_kind"] for item in result.attempts] == ["validation_revision", "terminal"]
    assert len(result.rejected_proposals) == 2


def test_llm_accepted_structured_plan_reaches_multiome_training(tmp_path: Path):
    from multimodal_agent.llm_planner import LLMPlanner
    from multimodal_agent.multiome import MultiomeConfig
    from multimodal_agent.multiome_training import MultiomeTrainingConfig
    from multimodal_agent.multiome_workflow import run_multiome_experiment

    _write_sparse_10x_fixture(tmp_path, n_cells=12)
    operations = [
        {"modality": "rna", "operation": "quality_control", "parameters": {"count_aware": True}},
        {"modality": "rna", "operation": "normalize_counts", "parameters": {"method": "library_size_log1p"}},
        {"modality": "rna", "operation": "select_features", "parameters": {"method": "highly_variable", "max_features": 4}},
        {"modality": "atac", "operation": "filter_sparse_features", "parameters": {"min_cells": 2}},
        {"modality": "atac", "operation": "tfidf", "parameters": {}},
        {"modality": "atac", "operation": "lsi", "parameters": {"components": 6}},
    ]
    response = {"plans": [{"strategy": "paired_omics_contrastive", "objective": "joint_embedding", "encoders": {"rna": "scrna_lsi", "atac": "scatac_lsi"}, "fusion": "projection_heads", "preprocessing": operations, "training_parameters": {"latent_dim": 4, "epochs": 1, "batch_size": 4, "learning_rate": 0.001}, "rationale": ["Paired sparse modalities support alignment."]}]}
    planner = LLMPlanner(transport=lambda _payload, _config: response)
    output = tmp_path / "llm-training"
    result = run_multiome_experiment(MultiomeConfig(tmp_path, rna_path=tmp_path / "rna", atac_path=tmp_path / "atac", max_rna_features=6, max_atac_features=8, latent_dim=4), "learn a joint embedding", output, planner=planner, training=MultiomeTrainingConfig(output, epochs=1, batch_size=4, latent_dim=4))
    applied = result["training"]["preprocessing"]
    assert result["llm_planning"]["accepted_plans"]
    assert applied["parameters_applied"]["rna_max_features"] == 4
    assert applied["parameters_applied"]["atac_min_cells"] == 2
    assert applied["parameters_applied"]["lsi_components"] == 6
    assert result["training"]["metrics"]["n_test_cells"] == 1


def test_llm_planner_retries_one_truncated_response_then_succeeds():
    from multimodal_agent.llm_planner import LLMPlanner, LLMPlannerConfig, LLMTransportText

    profile = inspect_dataset(paired_image_text(), "image-text retrieval")
    valid = {"plans": [{"strategy": "clip_contrastive", "objective": "retrieval", "encoders": {"images": "image_resnet_frozen", "reports": "text_biomedical_frozen"}, "fusion": "projection_heads", "preprocessing": ["resize", "normalize", "tokenize", "truncate", "handle_missing_text"], "training_objective": "paired contrastive retrieval", "evaluation_metrics": ["cross_modal_retrieval"], "downstream_analysis": ["retrieval"], "rationale": ["Paired observations support retrieval."]}], "assumptions": []}
    calls = []

    def transport(payload, _config):
        calls.append(payload)
        if len(calls) == 1:
            return LLMTransportText('{"plans":[{"strategy":"clip_contrastive"', metadata={"status": "api_success", "stop_reason": "max_tokens", "usage": {"output_tokens": 1600}})
        return valid

    planner = LLMPlanner(LLMPlannerConfig(max_retries=1), transport=transport)
    result = planner.plan(profile, "image-text retrieval", ("clip_contrastive",))
    assert len(calls) == 2
    assert result.retry_count == 1
    assert result.api_retry_count == 1
    assert result.validation_revision_count == 0
    assert [item.get("retry_kind") for item in result.attempts] == ["api_retry", None]
    assert result.accepted_plans[0].strategy == "clip_contrastive"


def test_llm_planner_malformed_json_failure_is_bounded_and_diagnostic(tmp_path: Path):
    from multimodal_agent.llm_planner import LLMPlanner, LLMPlannerConfig, LLMPlanningError, LLMTransportText, write_planning_diagnostic

    profile = inspect_dataset(paired_image_text(), "image-text retrieval")
    calls = []

    def transport(_payload, _config):
        calls.append(1)
        return LLMTransportText('{"plans":[}', metadata={"status": "api_success", "stop_reason": "end_turn", "usage": {"output_tokens": 10}})

    planner = LLMPlanner(LLMPlannerConfig(max_retries=1), transport=transport)
    with pytest.raises(LLMPlanningError) as raised:
        planner.plan(profile, "image-text retrieval", ("clip_contrastive",))
    assert len(calls) == 2
    assert raised.value.diagnostics["status"] == "json_parse_failure"
    diagnostic = write_planning_diagnostic(raised.value, tmp_path, provider="anthropic", model="claude-haiku-5-5", response_source="injected_transport")
    saved = json.loads(diagnostic.read_text())
    assert saved["diagnostics"]["retry_count"] == 1
    assert "test-secret" not in diagnostic.read_text()


def test_multimodal_autoencoder_has_reconstruction_gradients_and_is_registered():
    import torch
    from multimodal_agent.multiome_training import MultiomeAutoencoder, _autoencoder_loss
    from multimodal_agent.registry import strategy

    model = MultiomeAutoencoder(rna_dim=5, atac_dim=7, hidden_dim=8, latent_dim=3)
    rna = torch.randn(4, 5)
    atac = torch.randn(4, 7)
    loss, components = _autoencoder_loss(model(rna, atac), rna, atac, 1.0, 0.1)
    loss.backward()
    assert torch.isfinite(loss)
    assert components["rna_reconstruction_mse"] >= 0
    assert any(parameter.grad is not None for parameter in model.parameters())
    assert strategy("multimodal_autoencoder").implemented is True


def test_llm_planner_can_select_multimodal_autoencoder_for_multiome():
    from multimodal_agent.llm_planner import LLMPlanner

    profile = inspect_dataset(paired_omics(), "learn a joint embedding and cluster cells")
    response = {"plans": [{"strategy": "multimodal_autoencoder", "objective": "clustering", "encoders": {"rna": "scrna_lsi", "atac": "scatac_lsi"}, "fusion": "shared_space", "preprocessing": ["quality_control", "normalize_counts", "select_features", "filter_sparse_features", "tfidf", "lsi"], "training_parameters": {"latent_dim": 4, "hidden_dim": 8, "epochs": 2, "learning_rate": 0.001, "batch_size": 4}, "rationale": ["Reconstruction preserves modality-specific structure while the shared latent supports clustering."], "assumptions": ["The train-fitted LSI inputs are available."]}]}
    planner = LLMPlanner(transport=lambda _payload, _config: response)
    result = planner.plan(profile, "learn a joint embedding and cluster cells", ("paired_omics_contrastive", "multimodal_autoencoder"))
    assert [plan.strategy for plan in result.accepted_plans] == ["multimodal_autoencoder"]
    assert result.accepted_plans[0].training_parameters["hidden_dim"] == 8


def test_compact_llm_profile_excludes_high_cardinality_identifiers():
    from multimodal_agent.llm_planner import compact_llm_profile

    barcodes = [f"cell-{index:05d}" for index in range(5000)]
    profile = inspect_dataset({"modalities": {"rna": {"type": "scrna", "sample_ids": barcodes, "n_features": 2000, "sparse": True}, "atac": {"type": "scatac", "sample_ids": barcodes, "n_features": 5000, "sparse": True}}}, "cluster cells")
    compact = compact_llm_profile(profile, AgentConfig(compute="cpu", memory_gb=4.0))
    serialized = json.dumps(compact)
    assert len(serialized) < 3000
    assert "cell-00001" not in serialized
    assert "sample_ids" not in serialized
    assert compact["pairing"]["shared_count"] == 5000
    assert compact["modalities"][0]["feature_count"] in {2000, 5000}


def test_llm_payload_uses_compact_profile_and_canonical_capability_catalog():
    from multimodal_agent.llm_planner import LLMPlanner

    profile = inspect_dataset(paired_omics(), "learn a joint embedding")
    planner = LLMPlanner()
    payload = planner._payload(profile, "learn a joint embedding", ("paired_omics_contrastive", "multimodal_autoencoder"), AgentConfig())
    user_text = payload["messages"][1]["content"]
    assert "sample_ids" not in user_text
    assert "c1" not in user_text
    assert "preprocessing_capabilities" in user_text
    assert '"operation": "normalize_counts"' in user_text


def test_llm_planner_feedback_retry_rejects_prose_preprocessing_then_accepts_canonical_plan():
    from multimodal_agent.llm_planner import LLMPlanner, LLMPlannerConfig

    profile = inspect_dataset(paired_omics(), "learn a joint embedding and cluster cells")
    valid_operations = ["quality_control", "normalize_counts", "select_features", "filter_sparse_features", "tfidf", "lsi"]
    valid = {"plans": [{"strategy": "paired_omics_contrastive", "objective": "clustering", "encoders": {"rna": "scrna_lsi", "atac": "scatac_lsi"}, "fusion": "projection_heads", "preprocessing": valid_operations, "training_objective": "paired contrastive alignment", "evaluation_metrics": ["embedding_alignment"], "downstream_analysis": ["clustering"], "rationale": ["Paired sparse modalities support joint cell representations."]}], "assumptions": []}
    first = {"plans": [{**valid["plans"][0], "preprocessing": ["library-size normalization", "TF-IDF and LSI", "quality control"]}], "assumptions": []}
    calls = []

    def transport(payload, _config):
        calls.append(json.loads(payload["messages"][1]["content"]))
        return first if len(calls) == 1 else valid

    result = LLMPlanner(LLMPlannerConfig(max_retries=1), transport=transport).plan(profile, "learn a joint embedding and cluster cells", ("paired_omics_contrastive", "multimodal_autoencoder"))
    assert len(calls) == 2
    assert result.retry_count == 1
    assert result.api_retry_count == 0
    assert result.validation_revision_count == 1
    assert result.attempts[0]["retry_kind"] == "validation_revision"
    assert result.accepted_plans[0].strategy == "paired_omics_contrastive"
    assert any("canonical operations" in str(item["reason"]) for item in result.rejected_proposals)
    assert calls[1]["validation_feedback"]


def test_accepted_preprocessing_matches_existing_executable_plan():
    from multimodal_agent.llm_planner import LLMPlanner
    from multimodal_agent.preprocessing import plan_preprocessing

    profile = inspect_dataset(paired_omics(), "learn a joint embedding")
    operations = [step.operation for step in plan_preprocessing(profile)]
    response = {"plans": [{"strategy": "multimodal_autoencoder", "objective": "joint_embedding", "encoders": {"rna": "scrna_lsi", "atac": "scatac_lsi"}, "fusion": "shared_space", "preprocessing": operations, "training_objective": "reconstruction and alignment", "evaluation_metrics": ["embedding_alignment"], "downstream_analysis": ["joint_embedding_visualization"], "rationale": ["The shared latent reconstructs both paired modalities."]}], "assumptions": []}
    result = LLMPlanner(transport=lambda _payload, _config: response).plan(profile, "learn a joint embedding", ("multimodal_autoencoder",))
    assert len(result.accepted_plans) == 1
    assert [step.operation for step in result.accepted_plans[0].preprocessing] == operations


def test_structured_preprocessing_is_accepted_and_parameters_are_preserved():
    from multimodal_agent.llm_planner import LLMPlanner

    profile = inspect_dataset(paired_omics(), "learn a joint embedding")
    response = {"plans": [{"strategy": "paired_omics_contrastive", "objective": "joint_embedding", "encoders": {"rna": "scrna_lsi", "atac": "scatac_lsi"}, "fusion": "projection_heads", "preprocessing": [
        {"modality": "rna", "operation": "quality_control", "parameters": [{"name": "count_aware", "value": "true", "value_type": "boolean"}]},
        {"modality": "rna", "operation": "normalize_counts", "parameters": [{"name": "method", "value": "library_size_log1p", "value_type": "string"}]},
        {"modality": "rna", "operation": "select_features", "parameters": [{"name": "method", "value": "highly_variable", "value_type": "string"}, {"name": "max_features", "value": "500", "value_type": "integer"}]},
        {"modality": "atac", "operation": "filter_sparse_features", "parameters": [{"name": "min_cells", "value": "2", "value_type": "integer"}]},
        {"modality": "atac", "operation": "tfidf", "parameters": []},
        {"modality": "atac", "operation": "lsi", "parameters": [{"name": "components", "value": "12", "value_type": "integer"}]},
    ], "rationale": ["Sparse paired modalities support alignment."]}]}
    result = LLMPlanner(transport=lambda _payload, _config: response).plan(profile, "learn a joint embedding", ("paired_omics_contrastive",))
    assert len(result.accepted_plans) == 1
    steps = result.accepted_plans[0].preprocessing
    assert next(step for step in steps if step.operation == "lsi").parameters["components"] == 12
    assert next(step for step in steps if step.operation == "select_features").parameters["max_features"] == 500


def test_structured_preprocessing_rejects_unknown_parameters_modalities_and_order():
    from multimodal_agent.preprocessing import normalize_preprocessing_steps

    profile = inspect_dataset(paired_omics(), "learn a joint embedding")
    valid = [{"modality": "rna", "operation": "quality_control", "parameters": {"count_aware": True}}, {"modality": "rna", "operation": "normalize_counts", "parameters": {"method": "library_size_log1p"}}, {"modality": "rna", "operation": "select_features", "parameters": {"method": "highly_variable", "max_features": 2000}}, {"modality": "atac", "operation": "filter_sparse_features", "parameters": {"min_cells": 3}}, {"modality": "atac", "operation": "tfidf", "parameters": {}}, {"modality": "atac", "operation": "lsi", "parameters": {"components": 50}}]
    with pytest.raises(ValueError, match="unsupported parameters"):
        normalize_preprocessing_steps(profile, [{**valid[0], "parameters": {"count_aware": True, "invented": 1}}, *valid[1:]])
    with pytest.raises(ValueError, match="incompatible"):
        normalize_preprocessing_steps(profile, [{**valid[0], "modality": "atac"}, *valid[1:]])
    with pytest.raises(ValueError, match="must follow dependency"):
        normalize_preprocessing_steps(profile, [valid[1], valid[0], *valid[2:]])


def test_multiome_trainer_consumes_structured_preprocessing_parameters(tmp_path: Path):
    from multimodal_agent.multiome import MultiomeConfig, load_multiome, multiome_bundle
    from multimodal_agent.multiome_training import MultiomeTrainingConfig, _preprocessing_parameters
    from multimodal_agent.preprocessing import plan_preprocessing

    _write_sparse_10x_fixture(tmp_path, n_cells=12)
    data = load_multiome(MultiomeConfig(tmp_path, rna_path=tmp_path / "rna", atac_path=tmp_path / "atac", max_rna_features=6, max_atac_features=8))
    profile = inspect_dataset(multiome_bundle(data), "learn a joint embedding")
    canonical = plan_preprocessing(profile)
    config = MultiomeTrainingConfig(tmp_path / "training", latent_dim=4, preprocessing=tuple(
        step if step.operation not in {"select_features", "filter_sparse_features", "lsi"} else type(step)(step.modality, step.operation, {**step.parameters, **({"max_features": 4} if step.operation == "select_features" else {"min_cells": 2} if step.operation == "filter_sparse_features" else {"components": 6})}, step.rationale)
        for step in canonical
    ))
    parameters = _preprocessing_parameters(data, config)
    assert parameters["rna_max_features"] == 4
    assert parameters["atac_min_cells"] == 2
    assert parameters["lsi_components"] == 6


def test_roco_planning_only_writes_injected_transport_trace_without_training(tmp_path: Path):
    from multimodal_agent.llm_planner import LLMPlanner
    from multimodal_agent.roco import ROCOConfig
    from multimodal_agent.roco_workflow import run_roco_planning_only

    _make_roco_fixture(tmp_path, n_train=2, n_valid=1, n_test=1)
    response = {"plans": [{"strategy": "clip_contrastive", "objective": "retrieval", "encoders": {"images": "image_resnet_frozen", "reports": "text_biomedical_frozen"}, "fusion": "projection_heads", "preprocessing": ["resize", "normalize", "tokenize", "truncate", "handle_missing_text"], "rationale": ["Paired image-text observations support contrastive retrieval."]}]}
    planner = LLMPlanner(transport=lambda _payload, _config: response)
    result = run_roco_planning_only(ROCOConfig(tmp_path), "image-text retrieval", tmp_path / "planning", planner=planner)
    trace = json.loads((tmp_path / "planning" / "llm_planning_trace.json").read_text())
    assert result["training_executed"] is False
    assert trace["response_source"] == "injected_transport"
    assert trace["accepted_plans"][0]["strategy"] == "clip_contrastive"
    assert not (tmp_path / "planning" / "checkpoints").exists()


def test_unified_cli_dispatches_metadata_mode(tmp_path: Path, monkeypatch, capsys):
    import sys
    from multimodal_agent.cli import main

    config = tmp_path / "dataset.json"
    config.write_text(json.dumps(paired_image_text()))
    monkeypatch.setattr(sys, "argv", ["multimodal-agent", "--dataset-type", "metadata", "--dataset-config", str(config), "--objective", "image-text retrieval", "--output-dir", str(tmp_path / "output")])
    main()
    result = json.loads(capsys.readouterr().out)
    assert result["valid"] is True
    assert result["strategy"] == "clip_contrastive"


def test_bayesian_engine_uses_objective_specific_posteriors_and_chance_aware_rates():
    from multimodal_agent.bayesian_decision import BayesianDecisionEngine

    engine = BayesianDecisionEngine(seed=7)
    candidates = [
        {"candidate_id": "clip", "strategy": "clip_contrastive", "objective": "retrieval", "compute_cost": 1.0},
        {"candidate_id": "fusion", "strategy": "multimodal_fusion", "objective": "retrieval", "compute_cost": 0.5},
    ]
    from multimodal_agent.bayesian_decision import BayesianCandidate

    typed = [BayesianCandidate(**item) for item in candidates]
    first = engine.decide(typed, "retrieval", budget=2.0)
    assert first.action == "explore"
    assert first.candidate_id in {"clip", "fusion"}
    engine.update(first.candidate_id, "retrieval", {"recall@10": 0.5}, sample_size=10)
    posterior = engine.posterior_snapshot(typed, "retrieval")[first.candidate_id]["recall@10"]
    assert posterior["likelihood"] == "binomial"
    assert posterior["trials"] == 10
    assert posterior["variance"] < 0.1


def test_bayesian_engine_uses_normal_model_for_silhouette_and_can_stop():
    from multimodal_agent.bayesian_decision import BayesianCandidate, BayesianDecisionEngine

    engine = BayesianDecisionEngine(seed=3)
    candidate = BayesianCandidate("omics", "paired_omics_contrastive", "clustering", compute_cost=1.0)
    for _ in range(5):
        engine.update("omics", "clustering", {"silhouette": 0.8}, sample_size=200)
    posterior = engine.posterior_snapshot([candidate], "clustering")["omics"]["silhouette"]
    assert posterior["likelihood"] == "normal"
    assert posterior["mean"] > 0.8
    decision = engine.decide([candidate], "clustering", budget=2.0)
    assert decision.action == "stop"


def test_bayesian_posteriors_expose_valid_intervals_predictive_and_missing_metric_semantics():
    from multimodal_agent.bayesian_decision import BayesianCandidate, BayesianDecisionEngine

    engine = BayesianDecisionEngine(seed=11)
    update = engine.update("clip", "retrieval", {"recall@10": 0.5}, sample_size=10, evidence_id="heldout-1")
    assert update["missing_metrics"] == []
    posterior = engine.posterior_snapshot([BayesianCandidate("clip", "clip", "retrieval")], "retrieval")["clip"]["recall@10"]
    assert 0.0 < posterior["credible_interval_95"][0] < posterior["credible_interval_95"][1] < 1.0
    assert posterior["posterior_predictive"]["distribution"] == "beta_binomial"
    with pytest.raises(ValueError, match="already applied"):
        engine.update("clip", "retrieval", {"recall@10": 0.8}, sample_size=10, evidence_id="heldout-1")


def test_bayesian_normal_metric_does_not_treat_cells_as_independent_observations():
    from multimodal_agent.bayesian_decision import BayesianCandidate, BayesianDecisionEngine

    one = BayesianDecisionEngine(seed=1)
    many = BayesianDecisionEngine(seed=1)
    one.update("omics", "clustering", {"silhouette": 0.8}, sample_size=1)
    many.update("omics", "clustering", {"silhouette": 0.8}, sample_size=10000)
    candidate = BayesianCandidate("omics", "omics", "clustering")
    one_post = one.posterior_snapshot([candidate], "clustering")["omics"]["silhouette"]
    many_post = many.posterior_snapshot([candidate], "clustering")["omics"]["silhouette"]
    assert many_post["variance"] == pytest.approx(one_post["variance"])


def test_bayesian_engine_rejects_incompatible_and_over_budget_candidates():
    from multimodal_agent.bayesian_decision import BayesianCandidate, BayesianDecisionEngine

    engine = BayesianDecisionEngine(seed=1)
    candidates = [
        BayesianCandidate("invalid", "unsupported", "retrieval", compatible=False, incompatibility_reason="validation failed"),
        BayesianCandidate("expensive", "clip_contrastive", "retrieval", compute_cost=3.0),
    ]
    decision = engine.decide(candidates, "retrieval", budget=1.0)
    assert decision.action == "stop"
    assert decision.candidate_id is None
    assert len(decision.rejected_candidates) == 2


def test_bayesian_adapter_preserves_validated_plan_interface():
    from multimodal_agent.bayesian_decision import BayesianDecisionEngine
    from multimodal_agent.planning import select_plan_with_bayesian_decision

    profile = inspect_dataset(paired_image_text(), objective="image-text retrieval")
    plan = plan_representation(profile, "image-text retrieval")
    selected, decision = select_plan_with_bayesian_decision([plan], "retrieval", BayesianDecisionEngine(seed=9), budget=1.0)
    assert selected == plan
    assert decision.candidate_id == plan.candidate_id
    assert decision.action == "explore"
