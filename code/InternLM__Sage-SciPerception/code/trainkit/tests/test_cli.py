import json
from pathlib import Path
import sys
import types
from typing import Any

import pytest

from trainkit import cli


@pytest.mark.parametrize("subcommand", ["preflight", "neu06-preflight"])
def test_cli_preflight_and_alias_dispatch(
    subcommand: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    calls: list[dict[str, Any]] = []

    def fake_run(*args: Any, **kwargs: Any) -> dict[str, Any]:
        calls.append({"args": args, "kwargs": kwargs})
        return {
            "manifest_revision": "rev-1",
            "tokens": {"samples": 2},
            "packing": {"16384": {}},
            "sizing": {"total_step": 4},
            "collate": {"packs": []},
        }

    fake_packing = types.ModuleType("trainkit.xtuner_ext.packing")
    fake_preflight = types.ModuleType("trainkit.xtuner_ext.preflight")
    fake_preflight.run = fake_run  # type: ignore[attr-defined]
    fake_ext = types.ModuleType("trainkit.xtuner_ext")
    fake_ext.packing = fake_packing  # type: ignore[attr-defined]
    fake_ext.preflight = fake_preflight  # type: ignore[attr-defined]
    monkeypatch.setitem(sys.modules, "trainkit.xtuner_ext", fake_ext)
    monkeypatch.setitem(sys.modules, "trainkit.xtuner_ext.packing", fake_packing)
    monkeypatch.setitem(sys.modules, "trainkit.xtuner_ext.preflight", fake_preflight)

    cli.main([
        subcommand,
        "--manifest", str(tmp_path / "dataset.json"),
        "--model", str(tmp_path / "model"),
        "--projector-config", str(tmp_path / "config.json"),
        "--work-dir", str(tmp_path / "work"),
        "--pack-chunk-size", "50000",
        "--sp-size", "4",
    ])
    assert len(calls) == 1
    assert calls[0]["args"][10] == 4
    assert calls[0]["kwargs"]["pack_chunk_size"] == 50000
    out = json.loads(capsys.readouterr().out)
    assert out["manifest_revision"] == "rev-1"


def test_cli_build_parser_defaults() -> None:
    parser = cli.build_parser()
    args = parser.parse_args([
        "preflight",
        "--manifest", "m.json",
        "--model", "m",
        "--projector-config", "c.json",
        "--work-dir", "w",
    ])
    assert args.pack_chunk_size == 100_000
    assert args.pack_max_length == 16384
    assert args.global_batch_size == 2
