# lung-on-chipsim pre-print

Draft. The text is agent-drafted and **unratified** until the author of record ratifies it; the
title page says so.

## What is generated, what is hand-written

| path | made by |
|---|---|
| `data/claims.json` | GENERATED: the claims manifest (`chipsim.paper.claims`) |
| `sections/generated_claims.tex` | GENERATED: one subject-carrying macro per claim |
| `tables/*.tex`, `figures/*.tex` | GENERATED: booktabs tables and pgfplots figures |
| `paper.tex`, `sections/*.tex` (others), `references.bib` | hand-written |
| `arxiv.toml`, `../CITATION.cff` | hand-written packaging metadata |

No count is typed by hand: results use `\claim<Key>` macros, and a line that states a numeral
declares it with a trailing `% claim: <key>` comment.

## Rebuild and check

From `projects/lung-on-chipsim`:

```bash
uv run python -m chipsim.paper generate              # manifest, macros, tables, figures
uv run python -m chipsim.paper check --base origin/main
```

`check` exits 1 with each finding named (file, line, quantity). CI runs it in
`.github/workflows/chipsim-m1-inputs.yml`. The PDF and the arXiv bundle are built in CI by
`.github/workflows/arxiv-package.yml` (no TeX toolchain is assumed locally); submitting is a
separate act by the author of record.
