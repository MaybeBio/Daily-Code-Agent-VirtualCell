"""Checkpoint resolution (local path / released-model name / hf:// URL)."""
import pytest

from spatialformer import checkpoint as C


def test_local_path_is_returned_unchanged(tmp_path):
    f = tmp_path / "model.ckpt"
    f.write_bytes(b"not a real checkpoint")
    assert C.resolve_checkpoint(str(f)) == str(f)


def test_unknown_name_lists_released_models():
    with pytest.raises(FileNotFoundError, match="single_input_checkpoint_5k"):
        C.resolve_checkpoint("does_not_exist.ckpt")


def test_released_name_downloads_from_hub(monkeypatch):
    import huggingface_hub

    calls = []

    def fake_download(repo_id, filename, cache_dir=None, revision=None):
        calls.append((repo_id, filename, cache_dir, revision))
        return "/cache/" + filename

    monkeypatch.setattr(huggingface_hub, "hf_hub_download", fake_download)
    # with or without the .ckpt suffix
    assert C.resolve_checkpoint("single_input_checkpoint_5k") == "/cache/single_input_checkpoint_5k.ckpt"
    assert C.resolve_checkpoint("61slides.ckpt", cache_dir="/tmp/x") == "/cache/legacy/61slides.ckpt"
    assert calls == [
        (C.HF_REPO_ID, "single_input_checkpoint_5k.ckpt", None, None),
        (C.HF_REPO_ID, "legacy/61slides.ckpt", "/tmp/x", None),
    ]


def test_hf_url(monkeypatch):
    import huggingface_hub

    calls = []
    monkeypatch.setattr(huggingface_hub, "hf_hub_download",
                        lambda repo_id, filename, cache_dir=None, revision=None: calls.append((repo_id, filename)) or "/f")
    assert C.resolve_checkpoint("hf://someone/repo/sub/dir/model.ckpt") == "/f"
    assert calls == [("someone/repo", "sub/dir/model.ckpt")]


def test_malformed_hf_url():
    with pytest.raises(ValueError, match="hf://"):
        C.resolve_checkpoint("hf://repo-only")


def test_registry_is_well_formed():
    assert len(set(C.RELEASED_CHECKPOINTS.values())) == len(C.RELEASED_CHECKPOINTS)
    for name, path in C.RELEASED_CHECKPOINTS.items():
        assert path.endswith(".ckpt"), name
        assert not path.startswith("/"), name
    assert "single_input_checkpoint_5k" in C.RELEASED_CHECKPOINTS
    assert "pair_input_checkpoint_5k" in C.RELEASED_CHECKPOINTS
