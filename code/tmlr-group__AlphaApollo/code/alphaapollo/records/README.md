# Records module map

Versioned trajectory logs, environment captures, workflow results, checkpoints, and run summaries.

| Owner | Responsibility |
| --- | --- |
| [trajectory/episode.py](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/alphaapollo/records/trajectory/episode.py), [events.py](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/alphaapollo/records/trajectory/events.py) | Episode records, versioned trajectory events, and persistence contracts. |
| [trajectory/store.py](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/alphaapollo/records/trajectory/store.py) | Append-only JSONL trajectory log with `ArtifactStore`-backed blob offload. |
| [trajectory/recorder/](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/alphaapollo/records/trajectory/recorder) | Episode recording, capture sanitization, sinks, and typed replay read-back. |
| [trajectory/metrics.py](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/alphaapollo/records/trajectory/metrics.py) | Evaluation and cost metrics rebuilt from durable trajectory evidence. |
| [trajectory/schemas/](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/alphaapollo/records/trajectory/schemas) | Packaged JSON schemas and compatibility imports for trajectory events. |
| [workflow/models.py](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/alphaapollo/records/workflow/models.py), [summary.py](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/alphaapollo/records/workflow/summary.py) | Workflow inputs, step/selected outputs, `RunRecord`, and summary rows. |
| [workflow/storage.py](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/alphaapollo/records/workflow/storage.py), [checkpoints.py](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/alphaapollo/records/workflow/checkpoints.py) | Durable workflow persistence, historical read-back, and atomic step checkpoints. |
| [_json.py](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/alphaapollo/records/_json.py) | Immutable JSON value helpers shared across configuration and durable records. |

Execution orchestration lives in [workflows/](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/alphaapollo/workflows/README.md); this package defines only data contracts and persistence.
See [implementation ownership](https://github.com/tmlr-group/AlphaApollo/blob/HEAD/docs/architecture/layout.md).
