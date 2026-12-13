"""Score a predictions JSONL with a registered dataset; dataset-specific logic stays in the dataset."""

import json
from pathlib import Path
from typing import Any

from evalkit.contract import read_predictions
from evalkit.datasets import DATASETS


def score_files(task: str, references: Path, responses: Path, *,
                only_responded: bool = False, workers: int = 1) -> dict[str, Any]:
    """Score one predictions JSONL.

    `only_responded` limits the scope to frozen IDs that have at least one record in the file, whatever its
    status or content; the summary is then labelled a subset.
    """
    predictions = read_predictions(responses)
    result = DATASETS[task].score(references, predictions.latest, only_responded=only_responded, workers=workers)
    summary = {
        "task": task,
        **result.protocol,
        "scope": "subset: frozen IDs with a response record" if only_responded else "full frozen test set",
        "responses": {"path": str(responses), "unique_ids": len(predictions.latest),
                      "superseded_records": predictions.superseded,
                      "unexpected_ids": len(predictions.latest.keys() - result.expected_ids)},
        "run": {"bound": bool(predictions.run_ids), "run_id": next(iter(predictions.run_ids), None),
                "unbound_records": predictions.unbound},
        **result.metrics,
    }
    return {"summary": summary, "metrics": result.metrics, "rows": result.rows}


def write_outputs(result: dict[str, Any], out_dir: Path) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "summary.json").write_text(json.dumps(result["summary"], indent=2) + "\n", encoding="utf-8")
    with (out_dir / "scores.jsonl").open("w", encoding="utf-8") as stream:
        for row in result["rows"]:
            stream.write(json.dumps(row, ensure_ascii=False) + "\n")
