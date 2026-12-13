"""Run-bound generation with a stub model: resume, cross-run refusal and legacy files."""

import io
import json
from pathlib import Path
import threading
from typing import Any

import pytest

from evalkit import generation
from evalkit.contract import read_predictions, run_record_path
from evalkit.score import score_files

IDENTITY = {"task": "toy", "model": {"name": "stub", "weights_sha256": "a"}, "decoding": {"max_tokens": 8}}


def _stub(calls: list[str]) -> Any:
    def generate(eval_id: str) -> dict[str, Any]:
        calls.append(eval_id)
        return {"status": "ok", "content": eval_id.upper()}
    return generate


def test_same_run_resumes_and_skips_written_ids(tmp_path: Path) -> None:
    out, calls = tmp_path / "responses.jsonl", list[str]()
    first = generation.run(["a", "b"], _stub(calls), out, IDENTITY, workers=2)
    second = generation.run(["a", "b", "c"], _stub(calls), out, IDENTITY, workers=2)
    assert sorted(calls) == ["a", "b", "c"] and second["skipped_existing"] == 2
    predictions = read_predictions(out)
    assert predictions.run_ids == (first["run_id"],) and set(predictions.latest) == {"a", "b", "c"}
    assert json.loads(run_record_path(out).read_text())["identity"] == IDENTITY


def test_other_model_or_weights_cannot_reuse_the_output(tmp_path: Path) -> None:
    out = tmp_path / "responses.jsonl"
    generation.run(["a"], _stub([]), out, IDENTITY)
    changed = {**IDENTITY, "model": {"name": "stub", "weights_sha256": "b"}}
    with pytest.raises(ValueError, match="another run"):
        generation.run(["a", "b"], _stub([]), out, changed)


def test_legacy_unbound_file_is_scorable_but_not_resumable(tmp_path: Path) -> None:
    out = tmp_path / "responses.jsonl"
    out.write_text(json.dumps({"eval_id": "a", "content": "x", "status": "ok"}) + "\n")
    with pytest.raises(ValueError, match="1 without run_id"):
        generation.run(["a", "b"], _stub([]), out, IDENTITY)
    assert read_predictions(out).unbound == 1


def test_scoring_rejects_files_that_mix_runs(tmp_path: Path) -> None:
    out = tmp_path / "responses.jsonl"
    out.write_text("".join(json.dumps(r) + "\n" for r in (
        {"eval_id": "a", "content": "x", "run_id": "r1"}, {"eval_id": "b", "content": "y", "run_id": "r2"})))
    with pytest.raises(ValueError, match="mixes records"):
        score_files("scits-neu06", tmp_path / "unused.jsonl", out)


def test_question_seed_matches_recorded_historical_seed() -> None:
    assert generation.question_seed(20261103, "NEU06:EEG_test_9054599") == 850466649


def test_completion_maps_finish_reason_and_transport_errors(monkeypatch: pytest.MonkeyPatch) -> None:
    class HttpResponse(io.BytesIO):
        status = 200

    def reply(finish: str) -> Any:
        body = {"choices": [{"text": "</think><answer>N2</answer>", "finish_reason": finish}], "usage": {}}
        return lambda request, timeout: HttpResponse(json.dumps(body).encode())

    monkeypatch.setattr("urllib.request.urlopen", reply("stop"))
    ok = generation.completion("http://x/v1", {}, 1)
    assert ok["status"] == "ok" and ok["http_status"] == 200
    monkeypatch.setattr("urllib.request.urlopen", reply("length"))
    assert generation.completion("http://x/v1", {}, 1)["status"] == "truncated"

    def refuse(request: Any, timeout: float) -> Any:
        raise ConnectionRefusedError("down")
    monkeypatch.setattr("urllib.request.urlopen", refuse)
    failed = generation.completion("http://x/v1", {}, 1)
    assert failed["status"] == "api_error" and failed["content"] == "" and failed["http_status"] is None


def _inputs(ids: list[str]) -> dict[str, Any]:
    return {**IDENTITY, "inputs": generation.input_binding(ids, len(ids), "same-tensor")}


def test_input_binding_checks_rows_and_unique_ids() -> None:
    with pytest.raises(ValueError, match="2 eval_ids for 3 input rows"):
        generation.input_binding(["a", "b"], 3, "x")
    with pytest.raises(ValueError, match="not unique"):
        generation.input_binding(["a", "a"], 2, "x")


def test_reordered_id_to_row_mapping_is_another_run(tmp_path: Path) -> None:
    out = tmp_path / "responses.jsonl"
    generation.run(["a"], _stub([]), out, _inputs(["a", "b"]))
    with pytest.raises(ValueError, match="another run"):
        generation.run(["a", "b"], _stub([]), out, _inputs(["b", "a"]))


def test_service_identity_strips_credentials_and_binds_address_and_model(tmp_path: Path) -> None:
    # Synthetic placeholder userinfo and query; the identity drops both and needs no network call.
    raw = "http://synthetic-user:synthetic-placeholder@service-a.example:8000/v1/?q=synthetic-query#frag"
    first = generation.service_identity(raw, "m")
    assert first == {"api_base": "http://service-a.example:8000/v1", "model": "m"}
    out = tmp_path / "responses.jsonl"
    generation.run(["a"], _stub([]), out, {**IDENTITY, "service": first})
    assert generation.run(["a", "b"], _stub([]), out, {**IDENTITY, "service": first})["skipped_existing"] == 1
    for moved in (generation.service_identity("http://service-b.example:8000/v1", "m"),
                  generation.service_identity("http://service-a.example:8000/v1", "other")):
        with pytest.raises(ValueError, match="another run"):
            generation.run(["a", "c"], _stub([]), out, {**IDENTITY, "service": moved})


def test_generate_cannot_override_reserved_fields(tmp_path: Path) -> None:
    out = tmp_path / "responses.jsonl"
    result = generation.run(["a"], lambda eval_id: {"eval_id": "b", "run_id": "forged", "content": ""}, out, IDENTITY)
    record = read_predictions(out).latest["a"]
    assert (record["eval_id"], record["run_id"]) == ("a", result["run_id"])


def test_second_process_cannot_write_the_same_output(tmp_path: Path) -> None:
    out = tmp_path / "responses.jsonl"
    started, release = threading.Event(), threading.Event()

    def slow(eval_id: str) -> dict[str, Any]:
        started.set()
        release.wait(5)
        return {"status": "ok", "content": eval_id}

    holder = threading.Thread(target=generation.run, args=(["a"], slow, out, IDENTITY))
    holder.start()
    started.wait(5)
    with pytest.raises(ValueError, match="another generation holds"):
        generation.run(["a", "b"], _stub([]), out, IDENTITY)
    release.set()
    holder.join()
    assert not out.with_suffix(".lock").exists()
    assert generation.run(["a", "b"], _stub([]), out, IDENTITY)["skipped_existing"] == 1
    assert len(out.read_text().splitlines()) == 2
