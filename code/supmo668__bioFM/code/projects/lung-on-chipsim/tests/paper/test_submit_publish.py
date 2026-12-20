"""``scripts/publish/submit.py``: publishing and re-filing the recorded Zenodo draft (HACA-520).

``zenodo-publish`` publishes the draft the state file records (it never creates a deposit);
``zenodo-replace-files`` swaps the draft's files on the same deposit and reserved DOI.

The HTTP layer is a stub ``httpx`` module (no socket is opened): a fake Zenodo that holds one
unsubmitted deposition. Nothing here reaches a venue.
"""

from __future__ import annotations

import hashlib
import importlib.util
import json
import sys
import types
from pathlib import Path

import pytest
import yaml

REPO_ROOT = Path(__file__).resolve().parents[4]
SUBMIT = REPO_ROOT / "scripts" / "publish" / "submit.py"

DEP = 25265659
RESERVED = f"10.5281/zenodo.{DEP}"
PROD = "https://zenodo.org/api"
SANDBOX = "https://sandbox.zenodo.org/api"
BUCKET = "https://files.example/bucket/b1"


def _sha(raw: bytes) -> str:
    return hashlib.sha256(raw).hexdigest()


class _Resp:
    def __init__(self, payload: object = None, status: int = 200, content: bytes = b"") -> None:
        self._payload, self.status_code, self.content = payload, status, content

    def json(self) -> object:
        return self._payload

    def raise_for_status(self) -> None:
        if self.status_code >= 400:
            raise RuntimeError(f"HTTP {self.status_code}")


class _Zenodo:
    """One deposition, its files (name -> bytes), its state and a publish action."""

    def __init__(
        self,
        base: str,
        files: dict[str, bytes],
        *,
        state: str = "unsubmitted",
        submitted: bool | None = None,
    ) -> None:
        self.base = base
        self.files = dict(files)
        self.state = state
        self.submitted = submitted
        self.corrupt_checksum: str | None = None
        self.no_bucket = False
        self.no_download: str | None = None
        self.published_doi: str | None = None
        self.reserved = RESERVED if base == PROD else f"10.5072/zenodo.{DEP}"
        self.calls: list[tuple[str, str]] = []
        self.fail_upload: str | None = None

    def _deposition(self) -> dict:
        return {
            "id": DEP,
            "state": self.state,
            "submitted": (
                self.state != "unsubmitted" if self.submitted is None else self.submitted
            ),
            "metadata": {"prereserve_doi": {"doi": self.reserved, "recid": DEP}},
            "links": {
                **({} if self.no_bucket else {"bucket": BUCKET}),
                "html": f"https://zenodo.org/deposit/{DEP}",
            },
        }

    def _file_rows(self) -> list[dict]:
        return [
            {
                "id": f"f-{name}",
                "filename": name,
                "filesize": len(raw),
                "checksum": hashlib.md5(raw).hexdigest(),
                "links": {
                    "self": f"{self.base}/deposit/depositions/{DEP}/files/f-{name}",
                    **(
                        {}
                        if name == self.no_download
                        else {"download": f"{self.base}/records/{DEP}/draft/files/{name}/content"}
                    ),
                },
            }
            for name, raw in self.files.items()
        ]

    def handle(self, method: str, url: str, body: object = None) -> _Resp:
        self.calls.append((method, url))
        dep = f"{self.base}/deposit/depositions/{DEP}"
        if method == "GET" and url == dep:
            return _Resp(self._deposition())
        if method == "GET" and url == f"{dep}/files":
            return _Resp(self._file_rows())
        if method == "GET" and "/draft/files/" in url:
            name = url.split("/draft/files/")[1].rsplit("/content", 1)[0]
            return _Resp(content=self.files[name])
        if method == "DELETE" and url.startswith(f"{dep}/files/f-"):
            self.files.pop(url.rsplit("/f-", 1)[1])
            return _Resp(status=204)
        if method == "PUT" and url.startswith(f"{BUCKET}/"):
            name = url.rsplit("/", 1)[1]
            if name == self.fail_upload:
                return _Resp(status=500)
            raw = body if isinstance(body, bytes) else b""
            self.files[name] = raw
            if name == self.corrupt_checksum:
                return _Resp({"key": name, "checksum": "md5:" + "0" * 32})
            return _Resp({"key": name, "checksum": "md5:" + hashlib.md5(raw).hexdigest()})
        if method == "POST" and url == f"{dep}/actions/publish":
            self.state = "done"
            return _Resp(
                {
                    "id": DEP,
                    "state": "done",
                    "submitted": True,
                    "doi": self.published_doi or self.reserved,
                    "links": {
                        "record_html": f"{self.base.removesuffix('/api')}/records/{DEP}",
                        "latest_html": f"{self.base.removesuffix('/api')}/records/{DEP}",
                    },
                },
                202,
            )
        return _Resp({"message": f"unexpected {method} {url}"}, 404)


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

        def delete(self, path: str, **_: object) -> _Resp:
            return server.handle("DELETE", self._url(path))

    mod.Client = Client
    return mod


ARTIFACTS = {"paper.pdf": b"%PDF-1.5 the paper\n", "claims.json": b'{"n": 1}\n'}


def _setup(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    *,
    base: str = PROD,
    deposited: dict[str, bytes] | None = None,
    state: str = "unsubmitted",
    submitted: bool | None = None,
    recorded: dict | None = None,
):
    server = _Zenodo(
        base, ARTIFACTS if deposited is None else deposited, state=state, submitted=submitted
    )
    monkeypatch.setitem(sys.modules, "httpx", _stub_httpx(server))
    monkeypatch.setitem(sys.modules, "dotenv", None)  # tokens come from this test's env only
    spec = importlib.util.spec_from_file_location("submit_publish_under_test", SUBMIT)
    submit = importlib.util.module_from_spec(spec)
    monkeypatch.setitem(sys.modules, "submit_publish_under_test", submit)
    spec.loader.exec_module(submit)
    monkeypatch.setenv("ZENODO_TOKEN", "t" * 20)
    monkeypatch.setenv("ZENODO_SANDBOX_TOKEN", "s" * 20)
    monkeypatch.chdir(tmp_path)
    for name, raw in ARTIFACTS.items():
        (tmp_path / name).write_bytes(raw)
    cfg_dir = tmp_path / "proj"
    cfg_dir.mkdir()
    cfg = {
        "title": "T",
        "description": "D",
        "version": "draft",
        "license": "CC-BY-4.0",
        "authors": [{"name": "Mo, Mang-yin"}],
        "keywords": ["k"],
        "state_file": "publish.state.json",
        "artifacts": [{"path": name} for name in ARTIFACTS],
        "venues": {"zenodo": {"enabled": True, "draft_only": True}},
    }
    (cfg_dir / "publish.yml").write_text(yaml.safe_dump(cfg))
    key = "zenodo" if base == PROD else "zenodo_sandbox"
    record = {
        "deposit_id": DEP,
        "reserved_doi": server.reserved,
        "published": False,
        "state": "unsubmitted",
        "sandbox": base != PROD,
        "url": f"https://zenodo.org/deposit/{DEP}",
        "files": [{"name": n, "sha256": _sha(raw)} for n, raw in ARTIFACTS.items()],
    }
    if recorded is not None:
        record.update(recorded)
    (cfg_dir / "publish.state.json").write_text(json.dumps({key: record}))
    return submit, server, cfg_dir


def _run(submit, cfg_dir: Path, *argv: str) -> int:
    return submit.main([*argv, "--config", str(cfg_dir / "publish.yml")])


def _state(cfg_dir: Path) -> dict:
    return json.loads((cfg_dir / "publish.state.json").read_text())


def _published(server: _Zenodo) -> bool:
    return any(u.endswith("/actions/publish") for _, u in server.calls)


# --------------------------------------------------------------------------- publish: refusals


def test_publish_refuses_without_the_confirm_flag_before_any_call(tmp_path, monkeypatch) -> None:
    submit, server, cfg_dir = _setup(tmp_path, monkeypatch)
    assert _run(submit, cfg_dir, "zenodo-publish") == 1
    assert server.calls == []


def test_publish_refuses_a_confirm_naming_another_deposit(tmp_path, monkeypatch) -> None:
    submit, server, cfg_dir = _setup(tmp_path, monkeypatch)
    assert _run(submit, cfg_dir, "zenodo-publish", "--confirm-publish", str(DEP + 1)) == 1
    assert server.calls == []


def test_publish_refuses_when_no_deposit_is_recorded(tmp_path, monkeypatch) -> None:
    submit, server, cfg_dir = _setup(tmp_path, monkeypatch)
    (cfg_dir / "publish.state.json").write_text("{}")
    assert _run(submit, cfg_dir, "zenodo-publish", "--confirm-publish", str(DEP)) == 1
    assert server.calls == []


def test_publish_refuses_without_a_state_file(tmp_path, monkeypatch) -> None:
    submit, server, cfg_dir = _setup(tmp_path, monkeypatch)
    cfg = yaml.safe_load((cfg_dir / "publish.yml").read_text())
    del cfg["state_file"]
    (cfg_dir / "publish.yml").write_text(yaml.safe_dump(cfg))
    assert _run(submit, cfg_dir, "zenodo-publish", "--confirm-publish", str(DEP)) == 1
    assert server.calls == []


def test_publish_refuses_a_record_already_marked_published(tmp_path, monkeypatch) -> None:
    submit, server, cfg_dir = _setup(tmp_path, monkeypatch, recorded={"published": True})
    assert _run(submit, cfg_dir, "zenodo-publish", "--confirm-publish", str(DEP)) == 1
    assert server.calls == []


def test_publish_refuses_a_deposit_that_is_not_unsubmitted(tmp_path, monkeypatch) -> None:
    submit, server, cfg_dir = _setup(tmp_path, monkeypatch, state="done")
    assert _run(submit, cfg_dir, "zenodo-publish", "--confirm-publish", str(DEP)) == 1
    assert not _published(server)


def test_publish_refuses_when_the_reserved_doi_differs(tmp_path, monkeypatch) -> None:
    submit, server, cfg_dir = _setup(
        tmp_path, monkeypatch, recorded={"reserved_doi": "10.5281/zenodo.1"}
    )
    assert _run(submit, cfg_dir, "zenodo-publish", "--confirm-publish", str(DEP)) == 1
    assert not _published(server)


def test_publish_refuses_a_deposited_file_whose_bytes_changed(tmp_path, monkeypatch) -> None:
    deposited = {**ARTIFACTS, "paper.pdf": b"%PDF-1.5 another paper\n"}
    submit, server, cfg_dir = _setup(tmp_path, monkeypatch, deposited=deposited)
    assert _run(submit, cfg_dir, "zenodo-publish", "--confirm-publish", str(DEP)) == 1
    assert not _published(server)


def test_publish_refuses_an_extra_file_on_the_deposit(tmp_path, monkeypatch) -> None:
    deposited = {**ARTIFACTS, "stray.txt": b"x"}
    submit, server, cfg_dir = _setup(tmp_path, monkeypatch, deposited=deposited)
    assert _run(submit, cfg_dir, "zenodo-publish", "--confirm-publish", str(DEP)) == 1
    assert not _published(server)


def test_publish_refuses_a_recorded_file_missing_from_the_deposit(tmp_path, monkeypatch) -> None:
    deposited = {"paper.pdf": ARTIFACTS["paper.pdf"]}
    submit, server, cfg_dir = _setup(tmp_path, monkeypatch, deposited=deposited)
    assert _run(submit, cfg_dir, "zenodo-publish", "--confirm-publish", str(DEP)) == 1
    assert not _published(server)


def test_publish_refuses_an_empty_recorded_file_list(tmp_path, monkeypatch) -> None:
    # An interrupted replace leaves the list empty; an empty deposit must not match it vacuously.
    submit, server, cfg_dir = _setup(tmp_path, monkeypatch, deposited={}, recorded={"files": []})
    assert _run(submit, cfg_dir, "zenodo-publish", "--confirm-publish", str(DEP)) == 1
    assert not _published(server)


def test_publish_refuses_while_a_replace_is_pending(tmp_path, monkeypatch) -> None:
    submit, server, cfg_dir = _setup(tmp_path, monkeypatch, recorded={"replace_pending": True})
    assert _run(submit, cfg_dir, "zenodo-publish", "--confirm-publish", str(DEP)) == 1
    assert server.calls == []


def test_publish_refuses_without_a_token(tmp_path, monkeypatch) -> None:
    submit, server, cfg_dir = _setup(tmp_path, monkeypatch)
    monkeypatch.delenv("ZENODO_TOKEN")
    assert _run(submit, cfg_dir, "zenodo-publish", "--confirm-publish", str(DEP)) == 1
    assert server.calls == []


def test_draft_only_still_refuses_the_ordinary_zenodo_run(tmp_path, monkeypatch) -> None:
    submit, server, cfg_dir = _setup(tmp_path, monkeypatch)
    assert _run(submit, cfg_dir, "zenodo") == 1
    assert server.calls == []


# --------------------------------------------------------------------------- publish: success


def test_publish_publishes_the_recorded_draft_and_records_it(tmp_path, monkeypatch) -> None:
    # Production URLs, stubbed httpx: no socket is opened.
    submit, server, cfg_dir = _setup(tmp_path, monkeypatch)
    assert _run(submit, cfg_dir, "zenodo-publish", "--confirm-publish", str(DEP)) == 0
    assert ("POST", f"{PROD}/deposit/depositions/{DEP}/actions/publish") in server.calls
    assert not any(u == f"{PROD}/deposit/depositions" for m, u in server.calls if m == "POST")
    state = _state(cfg_dir)["zenodo"]
    assert state["published"] is True
    assert state["doi"] == RESERVED
    assert state["url"] == f"https://zenodo.org/records/{DEP}"
    assert state["deposit_id"] == DEP
    assert state["state"] == "done"
    assert [f["name"] for f in state["files"]] == list(ARTIFACTS)


def test_publish_on_the_sandbox_uses_the_sandbox_record(tmp_path, monkeypatch) -> None:
    submit, server, cfg_dir = _setup(tmp_path, monkeypatch, base=SANDBOX)
    assert _run(submit, cfg_dir, "zenodo-publish", "--sandbox", "--confirm-publish", str(DEP)) == 0
    assert all(u.startswith(SANDBOX) for _, u in server.calls)
    state = _state(cfg_dir)
    assert "zenodo" not in state
    assert state["zenodo_sandbox"]["doi"] == f"10.5072/zenodo.{DEP}"
    assert state["zenodo_sandbox"]["published"] is True


def test_a_published_record_refuses_a_second_publish(tmp_path, monkeypatch) -> None:
    submit, server, cfg_dir = _setup(tmp_path, monkeypatch)
    assert _run(submit, cfg_dir, "zenodo-publish", "--confirm-publish", str(DEP)) == 0
    server.calls.clear()
    assert _run(submit, cfg_dir, "zenodo-publish", "--confirm-publish", str(DEP)) == 1
    assert server.calls == []


# --------------------------------------------------------------------------- replace files


def test_replace_swaps_the_files_on_the_same_deposit_and_rewrites_the_list(
    tmp_path, monkeypatch
) -> None:
    submit, server, cfg_dir = _setup(tmp_path, monkeypatch)
    rebuilt = b"%PDF-1.5 the rebuilt paper\n"
    (tmp_path / "paper.pdf").write_bytes(rebuilt)
    assert _run(submit, cfg_dir, "zenodo-replace-files", "--confirm-replace", str(DEP)) == 0
    assert not _published(server)
    assert not any(u == f"{PROD}/deposit/depositions" for m, u in server.calls if m == "POST")
    assert server.files == {**ARTIFACTS, "paper.pdf": rebuilt}
    state = _state(cfg_dir)["zenodo"]
    assert state["deposit_id"] == DEP
    assert state["reserved_doi"] == RESERVED
    assert state["published"] is False
    assert "replace_pending" not in state
    assert {f["name"]: f["sha256"] for f in state["files"]} == {
        "paper.pdf": _sha(rebuilt),
        "claims.json": _sha(ARTIFACTS["claims.json"]),
    }
    # The rewritten list is one the publish check accepts.
    server.calls.clear()
    assert _run(submit, cfg_dir, "zenodo-publish", "--confirm-publish", str(DEP)) == 0


def test_replace_removes_a_file_no_longer_listed(tmp_path, monkeypatch) -> None:
    deposited = {**ARTIFACTS, "old.txt": b"gone"}
    submit, server, cfg_dir = _setup(tmp_path, monkeypatch, deposited=deposited)
    assert _run(submit, cfg_dir, "zenodo-replace-files", "--confirm-replace", str(DEP)) == 0
    assert set(server.files) == set(ARTIFACTS)


def test_replace_refuses_without_the_confirm_flag(tmp_path, monkeypatch) -> None:
    submit, server, cfg_dir = _setup(tmp_path, monkeypatch)
    assert _run(submit, cfg_dir, "zenodo-replace-files") == 1
    assert _run(submit, cfg_dir, "zenodo-replace-files", "--confirm-replace", "1") == 1
    assert server.calls == []


def test_replace_refuses_a_missing_local_artifact_before_any_call(tmp_path, monkeypatch) -> None:
    submit, server, cfg_dir = _setup(tmp_path, monkeypatch)
    (tmp_path / "claims.json").unlink()
    assert _run(submit, cfg_dir, "zenodo-replace-files", "--confirm-replace", str(DEP)) == 1
    assert server.calls == []
    assert server.files == ARTIFACTS


def test_replace_refuses_a_published_deposit(tmp_path, monkeypatch) -> None:
    submit, server, cfg_dir = _setup(tmp_path, monkeypatch, state="done")
    assert _run(submit, cfg_dir, "zenodo-replace-files", "--confirm-replace", str(DEP)) == 1
    assert not any(m in ("DELETE", "PUT") for m, _ in server.calls)
    assert server.files == ARTIFACTS


def test_replace_refuses_when_no_deposit_is_recorded(tmp_path, monkeypatch) -> None:
    submit, server, cfg_dir = _setup(tmp_path, monkeypatch)
    (cfg_dir / "publish.state.json").write_text("{}")
    assert _run(submit, cfg_dir, "zenodo-replace-files", "--confirm-replace", str(DEP)) == 1
    assert server.calls == []


def test_an_interrupted_replace_blocks_publish_until_rerun(tmp_path, monkeypatch) -> None:
    submit, server, cfg_dir = _setup(tmp_path, monkeypatch)
    server.fail_upload = "claims.json"
    with pytest.raises(RuntimeError):
        _run(submit, cfg_dir, "zenodo-replace-files", "--confirm-replace", str(DEP))
    state = _state(cfg_dir)["zenodo"]
    assert state["replace_pending"] is True
    assert state["files"] == []
    assert _run(submit, cfg_dir, "zenodo-publish", "--confirm-publish", str(DEP)) == 1
    assert not _published(server)
    server.fail_upload = None
    assert _run(submit, cfg_dir, "zenodo-replace-files", "--confirm-replace", str(DEP)) == 0
    assert "replace_pending" not in _state(cfg_dir)["zenodo"]
    assert _run(submit, cfg_dir, "zenodo-publish", "--confirm-publish", str(DEP)) == 0


# --------------------------------------------------------------------------- QG findings (F2-F5)


@pytest.mark.parametrize("reserved", ["", None])
def test_publish_refuses_a_record_without_a_reserved_doi(tmp_path, monkeypatch, reserved) -> None:
    # QG F2: an interrupted or DOI-less --draft record must not publish unchecked.
    submit, server, cfg_dir = _setup(tmp_path, monkeypatch)
    state = _state(cfg_dir)
    if reserved is None:
        del state["zenodo"]["reserved_doi"]
    else:
        state["zenodo"]["reserved_doi"] = reserved
    (cfg_dir / "publish.state.json").write_text(json.dumps(state))
    assert _run(submit, cfg_dir, "zenodo-publish", "--confirm-publish", str(DEP)) == 1
    assert server.calls == []
    assert _run(submit, cfg_dir, "zenodo-replace-files", "--confirm-replace", str(DEP)) == 1
    assert server.calls == []


def test_replace_refuses_a_deposit_whose_reserved_doi_differs(tmp_path, monkeypatch) -> None:
    submit, server, cfg_dir = _setup(
        tmp_path, monkeypatch, recorded={"reserved_doi": "10.5281/zenodo.1"}
    )
    assert _run(submit, cfg_dir, "zenodo-replace-files", "--confirm-replace", str(DEP)) == 1
    assert not any(m in ("DELETE", "PUT") for m, _ in server.calls)


def test_replace_refuses_a_record_marked_published(tmp_path, monkeypatch) -> None:
    submit, server, cfg_dir = _setup(tmp_path, monkeypatch, recorded={"published": True})
    assert _run(submit, cfg_dir, "zenodo-replace-files", "--confirm-replace", str(DEP)) == 1
    assert server.calls == []


def test_a_stored_checksum_mismatch_is_a_refusal_that_blocks_publish(
    tmp_path, monkeypatch, capsys
) -> None:
    # QG F3: printed refusal and rc 1, not a traceback; the replace stays pending.
    submit, server, cfg_dir = _setup(tmp_path, monkeypatch)
    server.corrupt_checksum = "claims.json"
    assert _run(submit, cfg_dir, "zenodo-replace-files", "--confirm-replace", str(DEP)) == 1
    assert "ERROR: claims.json" in capsys.readouterr().out
    state = _state(cfg_dir)["zenodo"]
    assert state["replace_pending"] is True and state["files"] == []
    assert _run(submit, cfg_dir, "zenodo-publish", "--confirm-publish", str(DEP)) == 1
    assert not _published(server)


@pytest.mark.parametrize("command", ["zenodo-publish", "zenodo-replace-files"])
def test_sandbox_commands_never_use_the_production_token(tmp_path, monkeypatch, command) -> None:
    # QG F4: the production token must not reach sandbox.zenodo.org.
    submit, server, cfg_dir = _setup(tmp_path, monkeypatch, base=SANDBOX)
    monkeypatch.delenv("ZENODO_SANDBOX_TOKEN")
    flag = "--confirm-publish" if command == "zenodo-publish" else "--confirm-replace"
    assert _run(submit, cfg_dir, command, "--sandbox", flag, str(DEP)) == 1
    assert server.calls == []


@pytest.mark.parametrize(
    ("state", "submitted"),
    [("inprogress", True), ("unsubmitted", True), ("done", False)],
)
def test_each_half_of_the_draft_check_refuses(tmp_path, monkeypatch, state, submitted) -> None:
    # A published record opened for edit reads state=inprogress, submitted=True.
    submit, server, cfg_dir = _setup(tmp_path, monkeypatch, state=state, submitted=submitted)
    assert _run(submit, cfg_dir, "zenodo-publish", "--confirm-publish", str(DEP)) == 1
    assert _run(submit, cfg_dir, "zenodo-replace-files", "--confirm-replace", str(DEP)) == 1
    assert not _published(server)
    assert not any(m in ("DELETE", "PUT") for m, _ in server.calls)
    assert server.files == ARTIFACTS


@pytest.mark.parametrize(
    "argv",
    [
        ("zenodo-publish", "--dry-run", "--confirm-publish", str(DEP)),
        ("zenodo-replace-files", "--dry-run", "--confirm-replace", str(DEP)),
        ("zenodo", "--confirm-publish", str(DEP)),
        ("zenodo-publish", "--confirm-replace", str(DEP)),
        ("zenodo-replace-files", "--confirm-publish", str(DEP)),
    ],
)
def test_misused_flags_are_refused_before_any_call(tmp_path, monkeypatch, argv) -> None:
    submit, server, cfg_dir = _setup(tmp_path, monkeypatch)
    assert _run(submit, cfg_dir, *argv) == 2
    assert server.calls == []


def test_replace_refuses_a_deposit_with_no_bucket_before_touching_state(
    tmp_path, monkeypatch
) -> None:
    submit, server, cfg_dir = _setup(tmp_path, monkeypatch)
    server.no_bucket = True
    before = (cfg_dir / "publish.state.json").read_text()
    assert _run(submit, cfg_dir, "zenodo-replace-files", "--confirm-replace", str(DEP)) == 1
    assert not any(m == "DELETE" for m, _ in server.calls)
    assert (cfg_dir / "publish.state.json").read_text() == before


def test_publish_refuses_a_file_it_cannot_download(tmp_path, monkeypatch) -> None:
    submit, server, cfg_dir = _setup(tmp_path, monkeypatch)
    server.no_download = "claims.json"
    assert _run(submit, cfg_dir, "zenodo-publish", "--confirm-publish", str(DEP)) == 1
    assert not _published(server)


@pytest.mark.parametrize(
    ("name", "raw"), [("empty.txt", b""), ("sub/paper.pdf", b"%PDF-1.5 again\n")]
)
def test_replace_refuses_bad_local_artifacts_before_any_call(
    tmp_path, monkeypatch, name, raw
) -> None:
    submit, server, cfg_dir = _setup(tmp_path, monkeypatch)
    (tmp_path / name).parent.mkdir(exist_ok=True)
    (tmp_path / name).write_bytes(raw)
    cfg = yaml.safe_load((cfg_dir / "publish.yml").read_text())
    cfg["artifacts"].append({"path": name})
    (cfg_dir / "publish.yml").write_text(yaml.safe_dump(cfg))
    assert _run(submit, cfg_dir, "zenodo-replace-files", "--confirm-replace", str(DEP)) == 1
    assert server.calls == []
    assert "replace_pending" not in _state(cfg_dir)["zenodo"]


def test_publish_records_the_doi_zenodo_returns_and_warns(tmp_path, monkeypatch, capsys) -> None:
    submit, server, cfg_dir = _setup(tmp_path, monkeypatch, base=SANDBOX)
    server.published_doi = f"10.5072/zenodo.{DEP}"
    server.reserved = f"10.5281/zenodo.{DEP}"  # the sandbox reserves one prefix, mints another
    state = _state(cfg_dir)
    state["zenodo_sandbox"]["reserved_doi"] = server.reserved
    state["zenodo"] = {"deposit_id": 1, "published": False, "note": "untouched"}
    (cfg_dir / "publish.state.json").write_text(json.dumps(state))
    assert _run(submit, cfg_dir, "zenodo-publish", "--sandbox", "--confirm-publish", str(DEP)) == 0
    assert "WARNING: published DOI" in capsys.readouterr().out
    after = _state(cfg_dir)
    assert after["zenodo_sandbox"]["doi"] == f"10.5072/zenodo.{DEP}"
    assert after["zenodo"] == state["zenodo"]
