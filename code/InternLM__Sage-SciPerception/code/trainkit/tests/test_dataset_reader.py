"""One reader feeds the training sample encoder and any later consumer of the same export.

The training run reaches the manifest, the split rows and the frozen states through
`trainkit.dataset`. This drives a small `sage-training-data-v1` export through that reader and the
prompt encoder, and checks the rows stay bound to the states their `array_index` names.
"""

import json
from pathlib import Path
from typing import Any

from fixtures import PROMPT, Tokenizer
import numpy as np

from trainkit import dataset, neu06

STAGE = {"question": "Classify this segment.", "answer": "<answer>N2</answer>",
         "think": "Compare slow-wave power.", "system": "Row system text.", "family": "main"}


def write_json(path: Path, value: Any) -> None:
    path.write_text(json.dumps(value, indent=2) + "\n", encoding="utf-8")


def write_rows(path: Path, rows: list[dict[str, Any]]) -> None:
    path.write_text("".join(json.dumps(row) + "\n" for row in rows), encoding="utf-8")


def write_export(root: Path, rows: tuple[int, ...] = (34, 34, 34), width: int = 8) -> Path:
    features = root / "features"
    features.mkdir(parents=True)
    offsets = np.concatenate([[0], np.cumsum(rows)]).astype(np.int64)
    np.save(features / "offsets.npy", offsets)
    states = np.arange(int(offsets[-1]) * width, dtype=np.float16).reshape(-1, width)
    np.save(features / "nodes.npy", states)
    write_json(features / "features.json", {
        "feature_dim": width, "rows": len(rows), "encoder": {"name": "reve-base", "revision": "test"},
        "generator": {"trainkit": "0.1.0"}})
    # Two training objects, and one validation object a held-out consumer selects.
    write_rows(root / "train.jsonl", [
        {**STAGE, "task_id": "sc01:0", "array_index": [0]},
        {**STAGE, "task_id": "sc01:1", "array_index": [1], "family": "delta"},
    ])
    write_rows(root / "validation.jsonl", [{**STAGE, "task_id": "sc09:0", "array_index": [2],
                                            "reference": [0.0, 1.0]}])
    write_json(root / "dataset.json", {
        "schema": dataset.SCHEMA, "revision": "trainkit-reader-test",
        "features": "features/features.json",
        "splits": {"train": ["train.jsonl"], "validation": ["validation.jsonl"]}})
    return root / "dataset.json"


def read_split(manifest: Path, split: str) -> list[dict[str, Any]]:
    return [row for path in dataset.split_files(manifest, split) for row in dataset.read_rows(path)]


def test_one_reader_feeds_training_samples_and_a_held_out_split(tmp_path: Path) -> None:
    manifest = write_export(tmp_path)
    cache = dataset.feature_cache(manifest)

    # Training path: the tokenize function's two inputs are this cache and the prompt.
    tokenizer = Tokenizer()
    encoded = [neu06.encode(tokenizer, row, PROMPT, cache.lengths(row)) for row in read_split(manifest, "train")]
    assert [sample["payload_spans"][0][1] for sample in encoded] == [34, 34]
    for sample in encoded:
        start, length = sample["payload_spans"][0]
        assert sample["labels"][start:start + length] == [neu06.IGNORE_INDEX] * length
        assert sample["prompt_tokens"] + sample["target_tokens"] == len(sample["input_ids"])

    # Held-out path: the same reader, the validation split's main family, by task_id.
    validation = sorted((row for row in read_split(manifest, "validation") if row["family"] == "main"),
                        key=lambda row: row["task_id"])
    assert [row["task_id"] for row in validation] == ["sc09:0"]
    states = np.stack([cache.states(row["array_index"][0]) for row in validation])
    assert states.shape == (1, 34, cache.feature_dim)

    # Both paths address the same cache rows, so a training row and a held-out row never collide.
    assert cache.rows == 3
    assert np.array_equal(states[0], cache.states(2))
    assert not np.array_equal(cache.states(0), cache.states(2))
    assert dataset.read_manifest(manifest)["revision"] == "trainkit-reader-test"


def test_a_manifest_of_another_schema_is_rejected(tmp_path: Path) -> None:
    write_json(tmp_path / "dataset.json", {"schema": "something-else", "splits": {}})
    try:
        dataset.read_manifest(tmp_path / "dataset.json")
    except ValueError as error:
        assert dataset.SCHEMA in str(error)
    else:
        raise AssertionError("a foreign manifest must be rejected")
