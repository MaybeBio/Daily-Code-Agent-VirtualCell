"""``scripts/publish/submit.py``: the draft-only Zenodo path the deposit uses (HACA-492).

The HTTP layer is a stub ``httpx`` that records every call and fails the test on a publish
action, so no test here reaches a venue.
"""

from __future__ import annotations

import importlib.util
import json
import sys
import types
from pathlib import Path

import pytest
import yaml

REPO_ROOT = Path(__file__).resolve().parents[4]
SUBMIT = REPO_ROOT / "scripts" / "publish" / "submit.py"


class _Resp:
    def __init__(self, payload: dict, status: int = 200) -> None:
        self._payload, self.status_code = payload, status

    def json(self) -> dict:
        return self._payload

    def raise_for_status(self) -> None:
        if self.status_code >= 400:
            raise RuntimeError(f"HTTP {self.status_code}")


class _Zenodo:
    """A fake Zenodo: one deposition, a reserved DOI, and a publish action that must not run."""

    def __init__(self) -> None:
        self.calls: list[tuple[str, str, object]] = []

    def handle(self, method: str, url: str, body: object = None) -> _Resp:
        self.calls.append((method, url, body))
        if "/actions/publish" in url:
            if "sandbox" not in url:
                pytest.fail(f"publish action called: {url}")
            return _Resp(
                {
                    "doi": "10.5072/zenodo.7",
                    "links": {"latest_html": "https://sandbox.zenodo.org/records/7"},
                }
            )
        if method == "GET":
            return _Resp({})
        if method == "POST" and url.endswith("/deposit/depositions"):
            return _Resp(
                {
                    "id": 7,
                    "links": {
                        "bucket": "https://files/bucket/7",
                        "html": "https://zenodo.org/deposit/7",
                    },
                },
                201,
            )
        if method == "PUT" and url.endswith("/deposit/depositions/7"):
            return _Resp(
                {
                    "id": 7,
                    "state": "unsubmitted",
                    "submitted": False,
                    "metadata": {"prereserve_doi": {"doi": "10.5281/zenodo.7", "recid": 7}},
                    "links": {"html": "https://zenodo.org/deposit/7"},
                }
            )
        return _Resp({})


def _stub_httpx(server: _Zenodo) -> types.ModuleType:
    mod = types.ModuleType("httpx")

    class Client:
        def __init__(self, base_url: str = "", **_: object) -> None:
            self.base = base_url

        def __enter__(self) -> Client:  # noqa: PYI034
            return self

        def __exit__(self, *_: object) -> None:
            return None

        def _url(self, path: str) -> str:
            return path if path.startswith("http") else self.base + path

        def get(self, path: str, **_: object) -> _Resp:
            return server.handle("GET", self._url(path))

        def post(self, path: str, json: object = None, **_: object) -> _Resp:
            return server.handle("POST", self._url(path), json)

        def put(self, path: str, json: object = None, content: object = None, **_: object) -> _Resp:
            return server.handle("PUT", self._url(path), json if json is not None else content)

    mod.Client = Client
    mod.get = lambda url, **_: server.handle("GET", url)
    mod.put = lambda url, **_: server.handle("PUT", url)
    return mod


@pytest.fixture
def env(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    server = _Zenodo()
    monkeypatch.setitem(sys.modules, "httpx", _stub_httpx(server))
    spec = importlib.util.spec_from_file_location("submit_under_test", SUBMIT)
    submit = importlib.util.module_from_spec(spec)
    monkeypatch.setitem(sys.modules, "submit_under_test", submit)  # dataclasses resolve it here
    spec.loader.exec_module(submit)
    monkeypatch.setenv("ZENODO_TOKEN", "t" * 20)
    monkeypatch.chdir(tmp_path)
    art = tmp_path / "paper.pdf"
    art.write_bytes(b"%PDF-1.5\n")
    cfg_dir = tmp_path / "proj"
    cfg_dir.mkdir()
    cfg = {
        "title": "T",
        "description": "D",
        "version": "draft",
        "license": "CC-BY-4.0",
        "authors": [{"name": "Mo, Mang-yin", "orcid": "0009-0009-5233-3142"}],
        "keywords": ["k"],
        "state_file": "publish.state.json",
        "artifacts": [{"path": "paper.pdf", "description": "the PDF"}],
        "venues": {"zenodo": {"enabled": True, "draft_only": True, "zenodo_license": "cc-by-4.0"}},
    }
    (cfg_dir / "publish.yml").write_text(yaml.safe_dump(cfg))
    return submit, server, cfg_dir


def _state(cfg_dir: Path) -> dict:
    return json.loads((cfg_dir / "publish.state.json").read_text())


def test_draft_reserves_a_doi_records_it_and_never_publishes(env) -> None:
    submit, server, cfg_dir = env
    assert submit.main(["zenodo", "--draft", "--config", str(cfg_dir / "publish.yml")]) == 0
    assert not any("/actions/publish" in url for _, url, _ in server.calls)
    meta_puts = [
        b for m, u, b in server.calls if m == "PUT" and u.endswith("/deposit/depositions/7")
    ]
    assert meta_puts and meta_puts[0]["metadata"]["prereserve_doi"] is True
    state = _state(cfg_dir)["zenodo"]
    assert state["deposit_id"] == 7
    assert state["reserved_doi"] == "10.5281/zenodo.7"
    assert state["published"] is False
    assert state["files"][0]["name"] == "paper.pdf"
    assert len(state["files"][0]["sha256"]) == 64


def test_draft_only_refuses_a_production_publish_before_any_call(env) -> None:
    submit, server, cfg_dir = env
    assert submit.main(["zenodo", "--config", str(cfg_dir / "publish.yml")]) == 1
    assert server.calls == []


def test_a_second_draft_is_refused_when_one_is_recorded(env) -> None:
    submit, server, cfg_dir = env
    (cfg_dir / "publish.state.json").write_text(json.dumps({"zenodo": {"deposit_id": 1}}))
    assert submit.main(["zenodo", "--draft", "--config", str(cfg_dir / "publish.yml")]) == 1
    assert server.calls == []


def test_sandbox_publish_is_allowed_and_recorded_apart(env) -> None:
    submit, _server, cfg_dir = env
    assert submit.main(["zenodo", "--sandbox", "--config", str(cfg_dir / "publish.yml")]) == 0
    state = _state(cfg_dir)
    assert "zenodo" not in state
    assert state["zenodo_sandbox"]["doi"] == "10.5072/zenodo.7"
    assert state["zenodo_sandbox"]["published"] is True


def test_draft_is_zenodo_only(env) -> None:
    submit, _server, cfg_dir = env
    assert submit.main(["figshare", "--draft", "--config", str(cfg_dir / "publish.yml")]) == 2


def _guard_figshare(cfg_dir: Path) -> None:
    cfg = yaml.safe_load((cfg_dir / "publish.yml").read_text())
    cfg["venues"]["figshare"] = {"enabled": True, "dry_run_only": True}
    (cfg_dir / "publish.yml").write_text(yaml.safe_dump(cfg))


def test_dry_run_only_refuses_a_figshare_publish_before_any_call(env, monkeypatch) -> None:
    # QG F1: Figshare is the mirror, dry-run only in this task; nothing else may reach /publish.
    submit, server, cfg_dir = env
    _guard_figshare(cfg_dir)
    monkeypatch.setenv("FIGSHARE_TOKEN", "f" * 20)
    assert submit.main(["figshare", "--config", str(cfg_dir / "publish.yml")]) == 1
    assert server.calls == []


def test_all_refuses_a_real_run_when_a_venue_is_guarded(env, monkeypatch) -> None:
    # QG F1: `all --sandbox` passes the Zenodo guard; it must not go on to a production venue.
    submit, server, cfg_dir = env
    _guard_figshare(cfg_dir)
    monkeypatch.setenv("FIGSHARE_TOKEN", "f" * 20)
    assert submit.main(["all", "--sandbox", "--config", str(cfg_dir / "publish.yml")]) == 1
    assert server.calls == []


def test_a_draft_that_fails_mid_upload_is_already_recorded(env) -> None:
    # QG F3: the deposition id is recorded straight after the create call, so a rerun after a
    # failed upload refuses instead of creating a second production draft.
    submit, server, cfg_dir = env
    original = server.handle

    def failing(method, url, body=None):
        if method == "PUT" and url.startswith("https://files/"):
            server.calls.append((method, url, body))
            return _Resp({}, 500)
        return original(method, url, body)

    server.handle = failing
    with pytest.raises(RuntimeError):
        submit.main(["zenodo", "--draft", "--config", str(cfg_dir / "publish.yml")])
    assert _state(cfg_dir)["zenodo"]["deposit_id"] == 7
    assert _state(cfg_dir)["zenodo"]["published"] is False
    server.calls.clear()
    assert submit.main(["zenodo", "--draft", "--config", str(cfg_dir / "publish.yml")]) == 1
    assert server.calls == []


def test_draft_requires_a_state_file(env) -> None:
    # QG F3: without a state file there is no record, so the duplicate guard cannot hold.
    submit, server, cfg_dir = env
    cfg = yaml.safe_load((cfg_dir / "publish.yml").read_text())
    del cfg["state_file"]
    (cfg_dir / "publish.yml").write_text(yaml.safe_dump(cfg))
    assert submit.main(["zenodo", "--draft", "--config", str(cfg_dir / "publish.yml")]) == 1
    assert server.calls == []
