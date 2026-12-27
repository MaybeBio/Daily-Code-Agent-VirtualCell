# Agent adapter — Biological Foundation Models

> **Querying this catalog (read-only)?** Read [`llms.txt`](https://github.com/MichaLie/bio-foundation-models-wiki/blob/HEAD/llms.txt) or the "Querying this catalog" section in [`README.md`](https://github.com/MichaLie/bio-foundation-models-wiki/blob/HEAD/README.md). The protocol below applies when editing or maintaining the repository.

Read [MAINTENANCE.md](https://github.com/MichaLie/bio-foundation-models-wiki/blob/HEAD/MAINTENANCE.md) completely before acting. It is the single canonical protocol for any coding or research agent working in this repository.

Edit `models_final.json` or a reviewed dated migration; never hand-edit generated HTML, Markdown, JSON-LD, schema copies, or `docs/` distributions. Preserve stable IDs and real evidence dates, verify current primary sources, and prefer HOLD over unsupported inclusion.

Required local gate: `python3 build.py`, `python3 validate_catalog.py`, full URL audit, rendered preview review, then `python3 validate_catalog.py --release`. Publication always requires explicit human approval.
