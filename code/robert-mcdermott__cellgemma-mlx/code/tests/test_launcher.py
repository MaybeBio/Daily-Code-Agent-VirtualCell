"""Check launcher decisions without launchd, model weights or a browser."""

import json
from pathlib import Path
from types import SimpleNamespace

import pytest

from scripts import cellgemma_app as demo


def write_files(root, *names):
    root.mkdir(parents=True, exist_ok=True)
    for name in names:
        (root / name).write_text("{}")


def weights(root):
    write_files(root, "config.json", "tokenizer.json", "tokenizer_config.json", "model.safetensors")


@pytest.fixture
def setup_env(monkeypatch, tmp_path):
    monkeypatch.setattr(demo, "ROOT", tmp_path)
    monkeypatch.setattr(demo.shutil, "disk_usage", lambda path: SimpleNamespace(free=30 * demo.GB))
    helpers, model = tmp_path / "source", tmp_path / "converted"
    calls = []
    monkeypatch.setattr(demo, "has_dependencies", lambda: any(args[0] == "pip" for args in calls))

    def fake_uv(*args, **env):
        calls.append(args)
        if args[0] == "venv":
            write_files(tmp_path / ".venv", "pyvenv.cfg")

    def fake_run(*args, **env):
        args = tuple(str(a) for a in args)
        calls.append(args)
        if "scripts/download_model.py" in args:
            assert env["HF_HUB_DISABLE_IMPLICIT_TOKEN"] == "1"
            write_files(helpers, "controls_sample.json", "kg_sentences.json")
            (helpers / ".cellgemma_revision").write_text(demo.TESTED_REVISION)
            for name in ("tahoe", "k562"):
                write_files(helpers / "decoders" / name, "config.json", "mean_delta_global.json", "model.safetensors")
            if "--helpers-only" not in args:
                weights(helpers)
        elif args[0].endswith("mlx_lm.convert"):
            assert env["HF_HUB_OFFLINE"] == "1"
            bits.append(args[args.index("--q-bits") + 1])
            weights(Path(args[args.index("--mlx-path") + 1]))

    bits = []
    monkeypatch.setattr(demo, "run_uv", fake_uv)
    monkeypatch.setattr(demo, "run", fake_run)
    return helpers, model, calls


def test_setup_once_and_reuse_offline(setup_env, monkeypatch):
    helpers, model, calls = setup_env
    monkeypatch.setattr(demo.sys.stdin, "isatty", lambda: True)
    monkeypatch.setattr("builtins.input", lambda _: "y")
    assert demo.setup(helpers, model) is True
    assert [Path(args[0]).name for args in calls] == ["venv", "pip", "python", "mlx_lm.convert"]
    assert "requirements/macos-arm64-py312.txt" in calls[1]
    assert calls[3][calls[3].index("--q-bits") + 1] == "8"
    assert demo.has_weights(model) and demo.has_weights(helpers)
    assert not (helpers / ".cellgemma_setup").exists()
    monkeypatch.setattr(demo.sys.stdin, "isatty", lambda: False)
    assert demo.setup(helpers, model) is False
    assert len(calls) == 4


def test_space_check_combines_destinations_before_install_or_prompt(setup_env, monkeypatch):
    helpers, model, calls = setup_env
    needed = demo.ENV_SIZE + demo.SOURCE_SIZE + demo.MLX_SIZE[8]
    monkeypatch.setattr(demo.shutil, "disk_usage", lambda path: SimpleNamespace(free=needed - 1))
    with pytest.raises(RuntimeError, match="disk space"):
        demo.setup(helpers, model, yes=True)
    assert not calls and not helpers.exists()


@pytest.mark.parametrize("interactive", [True, False])
def test_setup_needs_affirmative_consent(setup_env, monkeypatch, interactive):
    helpers, model, calls = setup_env
    monkeypatch.setattr(demo.sys.stdin, "isatty", lambda: interactive)
    monkeypatch.setattr("builtins.input", lambda _: "")
    with pytest.raises(RuntimeError, match="declined" if interactive else "terminal"):
        demo.setup(helpers, model)
    assert not calls and not helpers.exists()


def test_existing_conversion_needs_only_helpers(setup_env, monkeypatch):
    helpers, model, calls = setup_env
    weights(model)
    monkeypatch.setattr(demo, "has_dependencies", lambda: True)
    monkeypatch.setattr(demo.shutil, "disk_usage", lambda path: SimpleNamespace(free=demo.GB))
    demo.setup(helpers, model, yes=True)
    assert len(calls) == 1 and "--helpers-only" in calls[0]


def test_failed_conversion_can_retry_without_download(setup_env, monkeypatch):
    helpers, model, calls = setup_env
    run = demo.run

    def fail(*args, **env):
        run(*args, **env)
        if str(args[0]).endswith("mlx_lm.convert"):
            raise RuntimeError("interrupted")

    monkeypatch.setattr(demo, "run", fail)
    with pytest.raises(RuntimeError, match="interrupted"):
        demo.setup(helpers, model, yes=True)
    assert not model.exists()
    monkeypatch.setattr(demo, "run", run)
    demo.setup(helpers, model, yes=True)
    assert len(calls) == 5 and calls[-1][0].endswith("mlx_lm.convert")


def test_incomplete_shards_are_never_reused_or_overwritten(setup_env):
    helpers, model, calls = setup_env
    weights(model)
    (model / "model.safetensors.index.json").write_text(json.dumps({
        "weight_map": {"a": "model.safetensors", "b": "missing.safetensors"}, "metadata": {"total_size": 2}
    }))
    with pytest.raises(RuntimeError, match="Incomplete MLX"):
        demo.setup(helpers, model, yes=True)
    assert not calls


def test_refuse_unrelated_source_files(setup_env):
    helpers, model, calls = setup_env
    write_files(helpers, "README.md")
    with pytest.raises(RuntimeError, match="unrecognized"):
        demo.setup(helpers, model, yes=True)
    assert not calls


def test_retry_recognizes_partial_download(setup_env):
    helpers, model, calls = setup_env
    write_files(helpers, "config.json")
    pending = helpers / ".cellgemma_setup"
    pending.write_text("other-revision")
    with pytest.raises(RuntimeError, match="different model revision"):
        demo.setup(helpers, model, yes=True)
    assert not calls
    pending.write_text(demo.TESTED_REVISION)
    demo.setup(helpers, model, yes=True)
    assert demo.has_weights(model) and not pending.exists()


def test_new_setup_prefers_repo_but_reuses_existing_home_download(tmp_path, monkeypatch):
    monkeypatch.setattr(demo, "ROOT", tmp_path)
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    monkeypatch.delenv("CELLGEMMA_MODEL_DIR", raising=False)
    monkeypatch.delenv("CELLGEMMA_MLX_MODEL", raising=False)
    monkeypatch.setattr(demo, "ram_bytes", lambda: 32 * 2**30)
    assert demo.model_paths() == (tmp_path / "models/cellgemma-e4b", tmp_path / "models/cellgemma-mlx-8bit", 8)
    existing = tmp_path / "home/models/cellgemma-e4b"
    existing.mkdir(parents=True)
    assert demo.model_paths()[0] == existing


def test_precision_follows_memory_unless_chosen_or_already_converted(tmp_path, monkeypatch):
    monkeypatch.setattr(demo, "ROOT", tmp_path)
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    monkeypatch.delenv("CELLGEMMA_MODEL_DIR", raising=False)
    monkeypatch.delenv("CELLGEMMA_MLX_MODEL", raising=False)
    monkeypatch.setattr(demo, "ram_bytes", lambda: 8 * 2**30)
    assert demo.model_paths()[1:] == (tmp_path / "models/cellgemma-mlx-4bit", 4)
    assert demo.model_paths(8)[1:] == (tmp_path / "models/cellgemma-mlx-8bit", 8)
    monkeypatch.setattr(demo, "ram_bytes", lambda: 16 * 2**30)
    assert demo.model_paths()[2] == 8
    weights(tmp_path / "models/cellgemma-mlx-4bit")  # an earlier 4-bit setup keeps being used
    assert demo.model_paths()[1:] == (tmp_path / "models/cellgemma-mlx-4bit", 4)


def test_four_bit_conversion_needs_less_space(setup_env, monkeypatch):
    helpers, model, calls = setup_env
    needed = demo.ENV_SIZE + demo.SOURCE_SIZE + demo.MLX_SIZE[4]
    monkeypatch.setattr(demo.shutil, "disk_usage", lambda path: SimpleNamespace(free=needed))
    demo.setup(helpers, model, bits=4, yes=True)
    assert calls[-1][calls[-1].index("--q-bits") + 1] == "4"
    assert demo.has_weights(model)


def test_slim_removes_only_source_weights_after_conversion(setup_env, monkeypatch, capsys):
    helpers, model, calls = setup_env
    with pytest.raises(RuntimeError, match="No converted MLX model"):
        demo.slim(helpers, model, yes=True)
    demo.setup(helpers, model, yes=True)
    monkeypatch.setattr(demo.sys.stdin, "isatty", lambda: True)
    monkeypatch.setattr("builtins.input", lambda _: "n")
    with pytest.raises(RuntimeError, match="Nothing was deleted"):
        demo.slim(helpers, model)
    assert demo.has_weights(helpers)
    demo.slim(helpers, model, yes=True)
    assert not (helpers / "model.safetensors").exists()
    assert demo.has_helpers(helpers) and demo.has_weights(model) and (helpers / "tokenizer.json").exists()
    before = len(calls)
    assert demo.setup(helpers, model, yes=True) is False  # the app still has everything it needs
    assert len(calls) == before
    demo.slim(helpers, model, yes=True)
    assert "Nothing to remove" in capsys.readouterr().out


def test_readiness_requires_real_app_and_expected_model(monkeypatch):
    info = {"service": "cellgemma", "mock_mode": False, "backend": "mlx-server"}
    endpoints = {
        (demo.WEB_PORT, "/v1/info"): info,
        (demo.MLX_PORT, "/v1/models"): {"data": [{"id": "/local/model"}]},
    }
    monkeypatch.setattr(demo, "get_json", lambda port, path: endpoints[port, path])
    assert demo.ready(Path("/local/model"))
    assert not demo.ready(Path("/another/model"))
    info["backend"] = "mock"
    assert not demo.ready(Path("/local/model"))
    info["backend"] = "mlx-server"
    info["mock_mode"] = True
    assert not demo.ready(Path("/local/model"))


def test_start_does_not_replace_a_registered_job(monkeypatch):
    calls = []
    monkeypatch.setattr(demo, "loaded", lambda _: True)
    monkeypatch.setattr(demo.subprocess, "run", lambda args, **kw: calls.append(args))
    monkeypatch.setattr(demo, "ready", lambda _: False)
    monkeypatch.setattr(demo, "model_paths", lambda bits=None: (Path("/h"), Path("/m"), 8))
    with pytest.raises(RuntimeError, match="already running, but not from this folder"):
        demo.start("domain", "target", True)
    monkeypatch.setattr(demo, "ready", lambda _: True)
    demo.start("domain", "target", False)
    demo.start("domain", "target", True)
    assert calls == [["open", demo.URL]]


def test_stop_waits_for_ports_and_is_repeatable(monkeypatch):
    states = iter([True, False, False, False])
    ports = iter([demo.WEB_PORT, None])
    calls = []
    monkeypatch.setattr(demo, "loaded", lambda _: next(states))
    monkeypatch.setattr(demo, "busy_port", lambda: next(ports))
    monkeypatch.setattr(demo.subprocess, "run", lambda args, **kw: calls.append(args))
    monkeypatch.setattr(demo.time, "sleep", lambda _: calls.append("wait"))
    demo.stop("target")
    demo.stop("target")
    assert calls == [["launchctl", "bootout", "target"], "wait"]
