

This page documents the export layer of Awesome-Virtual-Cell: the committed machine-readable artifacts `exports/papers.csv` and `exports/papers.bib`, the single generator that produces them (`scripts/build_exports.py`), their exact schemas and escaping rules, the browser-side filtered exports that mirror the same formats, and the CI gate that keeps everything in sync. By the end you will know how to regenerate, consume, and safely extend both export formats.

The core design principle is stated directly in the data file itself: `data/papers.json` is the "structured source of truth… README, web catalog, CSV, and BibTeX are generated views." The exports are therefore derived artifacts — you never edit them by hand, and any change to paper data flows through the generator before it reaches consumers.

Sources: [data/papers.json](data/papers.json#L1-L5), [docs/architecture.md](docs/architecture.md#L93-L95)

## Architectural Position: Generated Views, Not a Source

The export layer sits at the end of the build pipeline. `scripts/build_exports.py` is roughly 30 lines of Python with a deliberately narrow contract: read `data/papers.json`, write two files into `exports/`, print the paper count. It is the only code path that writes to `exports/`, which makes the artifacts fully reproducible from the source of truth.

```mermaid
flowchart LR
    A["data/papers.json — source of truth"] --> B["scripts/validate_catalog.py"]
    B --> C["scripts/build_exports.py"]
    B --> F["build_readme / build_catalog /<br/>build_landscape / build_facets_doc"]
    C --> D["exports/papers.csv"]
    C --> E["exports/papers.bib"]
    D --> G["CI: byte-identical rebuild check"]
    E --> G
    F --> G
    G --> H["merge to main — Pages site + raw exports"]
```

Each artifact serves a distinct consumer class: the CSV targets programmatic analysis (spreadsheets, pandas, benchmark harnesses), the BibTeX targets citation tooling (Zotero, JabRef, LaTeX bibliographies), and the web UI adds a third, runtime path — downloading *the currently filtered subset* in the same two formats. The build commands in the architecture doc list `build_exports.py` alongside the README and catalog generators, confirming it is a first-class generated view rather than an afterthought.

| Artifact | Producer | Invocation | Primary consumer |
| --- | --- | --- | --- |
| `exports/papers.csv` | `build_exports.py` → `csv_text()` | `python scripts/build_exports.py` | Data analysis, filtering pipelines |
| `exports/papers.bib` | `build_exports.py` → `bib()` | `python scripts/build_exports.py` | Reference managers, LaTeX |
| Browser downloads | `filteredCsv()` / `filteredBib()` in the catalog UI | "Download filtered CSV/BibTeX" buttons | Interactive subset export |

Sources: [scripts/build_exports.py](scripts/build_exports.py#L5-L6), [scripts/build_exports.py](scripts/build_exports.py#L27-L29), [docs/architecture.md](docs/architecture.md#L32-L41), [docs/architecture.md](docs/architecture.md#L4-L24)

## The CSV Export: A Flattened Analysis Table

`csv_text()` flattens the nested Schema v2 paper records into a wide, single-header table of **21 columns**. Two kinds of flattening happen per row: the `tags` array is joined with the pipe character `|`, and each of the five evidence-backed facet dimensions (`task`, `modality`, `perturbation_type`, `generalization`, `paper_type`) — collected from the nested `facets` object via the `FF` tuple — is likewise pipe-joined. Any `None` value becomes an empty string, so optional fields like `preprint_url` or `code_url` simply render blank.

The writer uses Python's `csv.DictWriter` with `fieldnames` fixed in code and `lineterminator="\n"`, which pins Unix-style newlines regardless of the generating platform. Combined with the fact that rows are emitted in the JSON file's order, this makes the output a deterministic function of `data/papers.json` — a property the CI gate depends on (see below).

| # | Column | Source in JSON | Multi-value encoding | Notes |
| --- | --- | --- | --- | --- |
| 1–3 | `id`, `label`, `title` | top-level | — | stable row key is `id` |
| 4–6 | `year`, `venue`, `status` | top-level | — | `status` ∈ `published` / `preprint` |
| 7 | `tags` | `tags` | `\|`-joined | controlled topic vocabulary |
| 8–12 | `task` … `paper_type` | `facets.*` | `\|`-joined | one column per facet dimension |
| 13–16 | `doi`, `paper_url`, `preprint_url`, `code_url` | top-level | — | blank when absent |
| 17–18 | `added_at`, `updated_at` | top-level | — | ISO dates |
| 19–21 | `code_status`, `tag_review_basis`, `facet_review_basis` | top-level | — | provenance/evidence columns |

As a concrete reading: the `nov26-superb-seq` row exports `tags` as `Perturbation|Multimodal|Gene Regulation` and its facets as `Data Resource|Tooling` (task), `Transcriptomics|Sequence|Multimodal` (modality), `Genetic` (perturbation type), blank (generalization) and `Method` (paper type). Note that the two `*_review_basis` columns travel with the facets — downstream consumers can distinguish abstract-backed classifications from metadata-only provisional ones, which links this export to the evidence model described in [Evidence-Backed Facets](8-evidence-backed-facets).

> [!TIP]
> When loading `papers.csv` with pandas, pass `keep_default_na=False`. Otherwise the empty cells that represent *absent* facets (`perturbation_type`, `generalization`, `preprint_url`) are silently coerced to `NaN`, and code like `row["facets"]["generalization"].split("|")` throws instead of returning an empty list. Split multi-value cells on `|`, never on `,` — commas only appear inside quoted titles.

Sources: [scripts/build_exports.py](scripts/build_exports.py#L5-L13), [exports/papers.csv](exports/papers.csv#L1-L3), [data/papers.json](data/papers.json#L13-L18), [data/papers.json](data/papers.json#L32-L47)

## The BibTeX Export: Citations for Reference Managers

`bib()` emits one entry per paper with a minimal, citation-grade field set. The entry type is derived from publication status: `status == "published"` produces `@article`, everything else (i.e., preprints) produces `@misc`. The citekey is the paper `id` sanitized by replacing every character outside `[A-Za-z0-9:_-]` with a hyphen (and falling back to `"paper"` for degenerate ids) — so the JSON identifier doubles as a stable citation key.

Field inclusion is conditional and ordered: `title` and `year` are always present; `venue` is written as `journal` for articles or `howpublished` for misc entries; `doi` is included when present; and `url` falls back through `paper_url` → `preprint_url`, so every entry carries at least one resolvable link whenever the catalog record has one. What is intentionally *excluded* is just as important: abstracts, tags, facets, and `code_url` never enter the `.bib` file — it stays a clean bibliography, while analytical fields belong to the CSV.

LaTeX special-character handling lives in the small `esc()` helper, applied to every field value: the backslash is doubled first, then `&`, `%`, `#`, and `_` are each backslash-escaped.

| JSON field | BibTeX field | Condition | Entry type dependence |
| --- | --- | --- | --- |
| `id` | citekey | always | sanitized `[A-Za-z0-9:_-]` slug |
| `title` | `title` | always | — |
| `year` | `year` | always | stringified |
| `venue` | `journal` / `howpublished` | if present | `@article` → `journal`, `@misc` → `howpublished` |
| `doi` | `doi` | if present | — |
| `paper_url`, else `preprint_url` | `url` | if either present | fallback order |

The first committed entry shows the shape: `nov26-comm-sis` (published in *Nature Machine Intelligence*) becomes an `@article` with `title`, `year = {2026}`, `journal`, `doi`, and a `url` equal to the DOI link.

> [!TIP]
> Escape order matters: `esc()` replaces backslashes **before** the special characters. A single-pass implementation that prepends `\` to `&` mid-string would then double the backslash it just inserted on a later pass (or corrupt existing `\\` sequences). Note also the deliberate scope: `$`, `~`, and `^` are *not* escaped here — the helper protects only the four characters that break BibTeX keys/labels most reliably, keeping titles otherwise verbatim.

Sources: [scripts/build_exports.py](scripts/build_exports.py#L14-L17), [scripts/build_exports.py](scripts/build_exports.py#L18-L26), [exports/papers.bib](exports/papers.bib#L1-L7)

## Filtered Exports in the Web Catalog: Same Formats, Live Subset

The searchable catalog ships two buttons — "Download filtered CSV" and "Download filtered BibTeX" — in the results meta bar. They are wired to `filteredCsv(filteredRows())` and `filteredBib(filteredRows())`, meaning the download always reflects the active query state: text search, year/status filters, AND/OR topic matching, the five facet dropdowns, and code-availability filters. Both buttons are disabled whenever the current filter matches zero papers.

The JavaScript implementations are deliberate ports of the Python generator, and the correspondence is line-for-line inspectable:

| Dimension | `build_exports.py` (Python, build time) | Catalog UI (JavaScript, runtime) |
| --- | --- | --- |
| Scope | all papers | current `filteredRows()` subset |
| CSV columns | 21-field list in `csv_text()` | same 21 names in `filteredCsv()` |
| Multi-value encoding | `\|`-joined tags/facets | same `\|`-joining |
| CSV quoting | `csv.DictWriter` minimal quoting | `csvEscape()` quotes on `"`, newline, CR; doubles quotes |
| Entry type | `article` / `misc` by `status` | identical ternary |
| Venue field | `journal` / `howpublished` | identical switch |
| Citekey | id sanitized via regex | id embedded verbatim (identical for current slug-style ids) |
| Escaping | `\` first, then `& % # _` | same order via chained `replace` |
| Delivery | committed files in `exports/` | `Blob` + object URL, filenames `awesome-virtual-cell-filtered.csv` / `.bib` |

Because the browser copy is a re-implementation, parity is enforced by tests rather than trust. `tests/test_catalog_ui.cjs` runs the exact shipped JavaScript in a VM, asserts that the empty state disables the CSV button, that `filteredCsv` output contains the provenance columns (`code_status`, `facet_review_basis`), and that `filteredBib` produces exactly `paper_count` `@`-entries — plus a byte-equality check that the generated catalog pages are identical across `index.html`, `docs/index.html` and `docs/catalog.html`. The UI details around these buttons belong to [Searchable Catalog Web UI](12-searchable-catalog-web-ui); here we treat only the export contract.

Sources: [docs/catalog.template.html](docs/catalog.template.html#L76), [docs/catalog.template.html](docs/catalog.template.html#L151), [docs/catalog.template.html](docs/catalog.template.html#L172-L186), [tests/test_catalog_ui.cjs](tests/test_catalog_ui.cjs#L29-L36)

## Regenerating the Exports (How-To)

Exports follow the same contributor contract as every other generated view: edit the JSON, regenerate everything, commit data and views together. `CONTRIBUTING.md` spells out the sequence — `build_exports.py` is step 4 of the structured workflow, and the Schema v2 note explicitly says "regenerate README, catalog, CSV, and BibTeX outputs before submitting a PR."

```mermaid
flowchart TD
    S1["1. Edit data/papers.json"] --> S2["2. python scripts/validate_catalog.py"]
    S2 --> S3["3. Rebuild all views including<br/>python scripts/build_exports.py"]
    S3 --> S4["4. Run unittest suite + node tests/test_catalog_ui.cjs"]
    S4 --> S5["5. Commit JSON + all generated views in one change"]
    S5 --> S6{"CI rebuild byte-identical?"}
    S6 -- "yes" --> S7["PR can merge"]
    S6 -- "no" --> S3
```

The exact command block from the automation docs is:

```bash
python scripts/build_readme.py && python scripts/build_catalog.py && python scripts/build_landscape.py
python scripts/build_exports.py && python scripts/build_facets_doc.py
python scripts/validate_catalog.py && python -m unittest discover -s tests && node tests/test_catalog_ui.cjs
```

| Symptom | Cause | Fix |
| --- | --- | --- |
| CI reports generated view out of sync | Exports committed stale after a `papers.json` edit | Rerun the full build chain; commit regenerated `exports/` with the data change |
| `exports/papers.csv` shows `\r\n` endings | File edited by hand or by a Windows-aware tool | Never hand-edit; regenerate with `build_exports.py` (writer pins `lineterminator="\n"`) |
| New paper missing from `.bib` | Generator not run, or `status`/`doi`/URL fields left null | Rebuild, and confirm the record passes validation first |
| Filtered download button greyed out | Current query matches zero papers — by design | Relax a filter; the UI disables exports on the empty state |

Sources: [CONTRIBUTING.md](CONTRIBUTING.md#L38-L45), [CONTRIBUTING.md](CONTRIBUTING.md#L66), [docs/automation.md](docs/automation.md#L70-L76), [docs/architecture.md](docs/architecture.md#L43-L48)

## The CI Gate: Byte-Identical Rebuilds

Export freshness is not enforced by convention but by the Validate Catalog workflow, which on every push and pull request runs "validation, tests and **byte-identical rebuilds of every generated view**." Operationally, CI regenerates `exports/papers.csv` and `exports/papers.bib` from the committed `data/papers.json` and fails if the result differs by even one byte from what is committed. This is only sound because the generator is deterministic: fixed field order, file-order row emission, pinned `\n` line terminators, and pure string transforms.

The validation that runs *before* generation also protects export quality indirectly: `validate_catalog.py` rejects duplicate ids, duplicate DOIs, malformed URLs, and bad statuses in the source data, so a paper can never reach the exports in an inconsistent state. The deeper mechanics of the gate itself are covered in [Validation & CI Gates](11-validation-and-ci-gates).

Sources: [docs/automation.md](docs/automation.md#L5-L9), [scripts/validate_catalog.py](scripts/validate_catalog.py#L55-L60)

## Consuming the Exports

For analysis, treat the CSV as the analysis-grade surface: each row is one paper, multi-value cells split on `|`, and the `code_status` column carries the same semantics the UI uses — `not_found`, `related_only`, `release_pending`, and `data_only` all mean "no established code link," while `paper_linked`, `repository_linked`, and `project_match` mean a link exists (with the first two additionally qualifying as "documented correspondence"). Replicating the UI's `hasCode()` predicate against the exported `code_status`/`code_url` pair gives you byte-consistent results with the website's "code available" counters.

For citations, drop `papers.bib` straight into Zotero, JabRef, or a LaTeX `\bibliography` — citekeys are the sanitized paper ids, so `\cite{nov26-comm-sis}` style keys are stable across regenerations as long as the id is stable. When you need *only a slice* of the catalog (say, all genetic-perturbation preprints), prefer the web UI's filtered download over post-filtering the full CSV: it guarantees the subset was produced by exactly the same field mapping and escaping rules.

Sources: [docs/catalog.template.html](docs/catalog.template.html#L89-L90), [exports/papers.csv](exports/papers.csv#L1), [scripts/build_exports.py](scripts/build_exports.py#L21)

## Where to Go Next

- [Paper Catalog Schema v2](6-paper-catalog-schema-v2) — the field semantics behind every CSV column and BibTeX mapping.
- [Evidence-Backed Facets](8-evidence-backed-facets) — how the five facet columns and their `*_review_basis` provenance fields are assigned.
- [Validation & CI Gates](11-validation-and-ci-gates) — the byte-identical rebuild mechanism and the full validation rule set.
- [Searchable Catalog Web UI](12-searchable-catalog-web-ui) — the filter pipeline that feeds `filteredRows()` and the export buttons.
- [Generators & Bilingual README](10-generators-and-bilingual-readme) — the sibling generators that share the same rebuild contract.