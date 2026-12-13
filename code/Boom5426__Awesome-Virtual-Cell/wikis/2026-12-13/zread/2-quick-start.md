

This page gets you from a fresh clone to a fully rebuilt, validated, and tested catalog in about ten minutes — with **no dependency installation**. You will verify the catalog's health, regenerate every published view (README, searchable web UI, landscape map, CSV/BibTeX exports), preview everything locally, run the test suite, and walk through the minimal end-to-end contribution loop. It covers *how to operate the pipeline*; the *why* behind each design choice lives in [Architecture Overview](5-architecture-overview), and *what the data means* lives in [Paper Catalog Schema v2](6-paper-catalog-schema-v2).

Sources: [docs/architecture.md](docs/architecture.md#L1-L24), [CONTRIBUTING.md](CONTRIBUTING.md#L32-L47)

## Prerequisites & Environment

The entire toolchain is deliberately **stdlib-only**: every script in `scripts/` imports nothing beyond Python's standard library (`json`, `re`, `pathlib`, `argparse`, `collections`, `csv`), and the Python test suite uses `unittest` with no external packages. This means there is no `requirements.txt`, no virtual environment is required, and cloning the repository is the only setup step. One version constraint matters: the generators use `str.removesuffix()`, which requires **Python 3.9 or newer**. Node.js is optional and only needed for the catalog UI smoke test; a browser is optional and only needed for local HTML preview.

| Tool | Version | Required? | Used for |
| --- | --- | --- | --- |
| Python | 3.9+ | Yes | All build/validation scripts and the Python test suite |
| Git | any recent | Yes | Cloning the repository, committing changes |
| Node.js | 16+ | Optional | Running `tests/test_catalog_ui.cjs` smoke test |
| Browser | any | Optional | Previewing the generated web UI locally |

Sources: [scripts/validate_catalog.py](scripts/validate_catalog.py#L1-L12), [scripts/build_readme.py](scripts/build_readme.py#L1-L13), [scripts/build_readme.py](scripts/build_readme.py#L40), [tests/test_venue_policy.py](tests/test_venue_policy.py#L1-L3), [tests/test_catalog_ui.cjs](tests/test_catalog_ui.cjs#L1-L2)

> [!TIP]
> The stdlib-only design is the single most beginner-friendly property of this repo: if `python --version` reports 3.9+, you already have a working build environment. There is nothing else to install.

## The Big Picture: One Source of Truth, Many Views

Before running commands, internalize the core mental model: **`data/papers.json` is the single source of truth** for the Research Papers section, and everything user-facing is a *generated view* derived from it. The diagram below shows the flow (it is a Mermaid `flowchart LR` — boxes are files/scripts, arrows mean "is read by" or "is written by", and the `subgraph` boxes group the three pipeline stages):

```mermaid
flowchart LR
    subgraph Sources["Source of Truth"]
        PJ["data/papers.json<br/>(Schema v2)"]
        CJ["data/challenges.json"]
    end
    subgraph Config["Config (read-only rules)"]
        TX["config/taxonomy.json"]
        FC["config/facets.json"]
        VP["config/venue_policy.json"]
    end
    V["validate_catalog.py<br/>(the gate)"]
    subgraph Gen["Generators"]
        R["build_readme.py"]
        C["build_catalog.py"]
        L["build_landscape.py"]
        E["build_exports.py"]
        F["build_facets_doc.py"]
    end
    subgraph Views["Generated Views"]
        RM["README.md<br/>README_CN.md"]
        CT["index.html<br/>docs/catalog.html"]
        LS["landscape.html"]
        EX["exports/papers.csv<br/>exports/papers.bib"]
        FD["docs/facets.md"]
    end
    PJ --> V
    TX --> V
    FC --> V
    VP --> V
    V --> R
    V --> C
    V --> L
    V --> E
    V --> F
    CJ --> R
    R --> RM
    C --> CT
    L --> LS
    E --> EX
    F --> FD
```

The practical consequence: **you never hand-edit a generated view**. Open `README.md` and look for HTML comments like `<!-- GENERATED:RESEARCH-PAPERS:START -->` — content between these markers is owned by the generators and will be overwritten (or flagged as stale by CI) on the next build. To change catalog content, you edit the JSON source and regenerate. Markdown is intentionally *not* stored in the data layer; README entries are rendered from structured fields such as `title`, `venue`, `tags`, and `code_url`.

Sources: [docs/architecture.md](docs/architecture.md#L26-L41), [data/README.md](data/README.md#L1-L19), [README.md](README.md#L54-L58), [scripts/build_readme.py](scripts/build_readme.py#L17-L24)

### The six commands you will use

| Command | Writes | Purpose |
| --- | --- | --- |
| `python scripts/validate_catalog.py` | Nothing (read-only) | Gate: exits 0 on success, 1 on any error |
| `python scripts/build_readme.py` | `README.md` (papers + live challenges blocks), `README_CN.md` (recent-papers index) | Regenerate the Awesome List views |
| `python scripts/build_catalog.py` | `index.html`, `docs/index.html`, `docs/catalog.html` | Regenerate the searchable web UI |
| `python scripts/build_landscape.py` | `landscape.html`, `docs/landscape.html` | Regenerate the interactive research map |
| `python scripts/build_exports.py` | `exports/papers.csv`, `exports/papers.bib` | Regenerate citation-ready exports |
| `python scripts/build_facets_doc.py` | `docs/facets.md` | Regenerate the facet reference document |

Sources: [data/README.md](data/README.md#L21-L39), [scripts/build_landscape.py](scripts/build_landscape.py#L6-L15), [scripts/build_exports.py](scripts/build_exports.py#L27-L28), [tests/test_catalog_ui.cjs](tests/test_catalog_ui.cjs#L36)

## Project Layout: What You Will Actually Touch

A newcomer only needs four areas of the tree. `data/` holds what you edit, `config/` holds rules you read but rarely edit, `scripts/` holds the tools you run, and everything else (`README.md`, `index.html`, `exports/`, `docs/*.html`) is output you regenerate rather than author:

```
Awesome-Virtual-Cell/
├── data/
│   ├── papers.json            ← EDIT: source of truth for papers (Schema v2)
│   ├── challenges.json        ← EDIT: live competitions table
│   └── curation/
│       └── 2026-09-26.json    ← EDIT: per-paper curation receipts
├── config/
│   ├── taxonomy.json          ← READ: allowed topic tags
│   ├── facets.json            ← READ: allowed facet values
│   └── venue_policy.json      ← READ: allowlisted venues
├── scripts/                   ← RUN: validate + 5 generators
├── tests/                     ← RUN: unittest + Node smoke test
├── README.md / README_CN.md   ← GENERATED (do not hand-edit papers block)
├── index.html / docs/*.html   ← GENERATED
└── exports/papers.csv|bib     ← GENERATED
```

Sources: [data/README.md](data/README.md#L2-L18), [docs/architecture.md](docs/architecture.md#L26-L31)

## Step 1 — Clone and Run Your First Health Check

From your terminal:

```bash
git clone https://github.com/Boom5426/Awesome-Virtual-Cell.git
cd Awesome-Virtual-Cell
python scripts/validate_catalog.py
```

On a healthy checkout you will see a one-line summary followed by zero errors — for example `Catalog: 578 papers | 0 errors | 0 warnings`. The validator is your primary feedback loop: it checks that `schema_version` is 2, that every paper has all required fields, that `tags` are drawn from `config/taxonomy.json`, that facet values match `config/facets.json`, that published venues appear in `config/venue_policy.json`, that published records never use a preprint DOI, that IDs/titles/DOIs are unique, and that reviewed papers carry a curation receipt. The exit code encodes the verdict — **warnings never fail the run; any `ERROR:` line makes the script exit with code 1**, which is exactly what the CI gate enforces on pull requests.

Sources: [scripts/validate_catalog.py](scripts/validate_catalog.py#L20-L65), [docs/architecture.md](docs/architecture.md#L34-L35), [CONTRIBUTING.md](CONTRIBUTING.md#L45)

## Step 2 — Rebuild Every Generated View

Run the full build sequence in order (validation first, then all five generators):

```bash
python scripts/validate_catalog.py
python scripts/build_readme.py
python scripts/build_catalog.py
python scripts/build_landscape.py
python scripts/build_exports.py
python scripts/build_facets_doc.py
```

Each generator is idempotent: running it on an already-synced repository rewrites the same bytes. Two of them also support a **`--check`** mode that *modifies nothing* and instead exits 1 if a generated view has drifted from the data — this is the mode CI uses to catch contributors who edited JSON but forgot to rebuild:

```bash
python scripts/build_readme.py --check
python scripts/build_facets_doc.py --check
```

In write mode, `build_readme.py` replaces the text between the `GENERATED` markers in both `README.md` and `README_CN.md` and prints `Updated README.md and README_CN.md from structured data`; in check mode it prints `README.md and README_CN.md are synchronized with structured data` on success, or the exact repair command when stale. A neat detail: when the script detects it is running inside GitHub Actions (via the `GITHUB_ACTIONS` environment variable), warnings are prefixed with `::warning::` so they surface as annotations in the PR.

Sources: [docs/architecture.md](docs/architecture.md#L32-L48), [scripts/build_readme.py](scripts/build_readme.py#L193-L219)

## Step 3 — Preview Locally

The generated web views are plain static HTML, so any static file server works — and Python ships with one:

```bash
python -m http.server 8000
# open http://localhost:8000/docs/
```

You should see the searchable catalog with combined filtering (free text, year, published vs. preprint, multi-label topics with AND/OR matching, and evidence-backed facets). The repository root also serves `landscape.html` (the interactive research map) and the freshly regenerated `index.html`. This is exactly how the production site works: GitHub Pages serves these same generated files at `https://boom5426.github.io/Awesome-Virtual-Cell/`, with the root `index.html` opening directly into the searchable interface.

Sources: [docs/architecture.md](docs/architecture.md#L50-L73)

## Step 4 — Run the Test Suite

Tests come in two flavors, neither of which needs a package manager. The Python suite uses **stdlib `unittest`** and performs **no network calls**, making it fast and deterministic. Run it from the repository root (important: one test imports `from scripts import validate_catalog`, which resolves only when your working directory is the repo root):

```bash
python -m unittest discover -s tests -v
```

The Node suite is a single-file smoke test that extracts the exact `<script>` shipped inside `index.html` and executes it in a `vm` sandbox — verifying, without a browser, that the shipped filtering logic loads the right paper count, applies AND/OR topic matching, respects code-status filters, and produces valid CSV/BibTeX downloads:

```bash
node tests/test_catalog_ui.cjs
```

Both suites exit 0 on success. Together with the validator and the `--check` modes, they form the four gates CI applies before merging.

Sources: [tests/test_venue_policy.py](tests/test_venue_policy.py#L1-L6), [tests/test_venue_policy.py](tests/test_venue_policy.py#L27-L29), [tests/test_catalog_ui.cjs](tests/test_catalog_ui.cjs#L1-L6)

## Your First End-to-End Contribution

The fastest way to make the pipeline concrete is a dry run. Suppose you want to add one paper. The loop below is the entire workflow (a Mermaid `flowchart TD` — read top to bottom, with the left-side arrows being rejection loops back to an earlier step):

```mermaid
flowchart TD
    A["Edit data/papers.json<br/>(add paper with all required fields)"] --> B["Add curation receipt<br/>to data/curation/2026-09-26.json"]
    B --> C["python scripts/validate_catalog.py"]
    C -- "errors" --> A
    C -- "clean" --> D["Run the 5 build scripts"]
    D --> E["--check on build_readme.py<br/>and build_facets_doc.py"]
    E -- "out of sync" --> D
    E -- "synchronized" --> F["Commit data + ALL generated views<br/>in one commit"]
```

Step by step: (1) edit `data/papers.json` — never the README block; (2) add a matching receipt record with tags, evidence basis, and sources, because **the validator rejects any reviewed paper that lacks a receipt**; (3) validate and fix any `ERROR:` lines; (4) run all five generators; (5) confirm sync with the two `--check` commands; (6) commit the structured data and every regenerated view together, since CI fails a PR whose views are out of sync with the data. A second lightweight scenario follows the same shape: adding a competition means editing `data/challenges.json` and running `python scripts/build_readme.py` to refresh the `Live challenges` table.

Sources: [CONTRIBUTING.md](CONTRIBUTING.md#L32-L47), [CONTRIBUTING.md](CONTRIBUTING.md#L56), [scripts/validate_catalog.py](scripts/validate_catalog.py#L54), [data/README.md](data/README.md#L45-L47)

> [!TIP]
> The most common beginner mistake is editing the rendered Markdown in `README.md` directly. The `--check` gate will flag it as out of date on the very next CI run, and your manual edit is silently discarded by any rebuild. Treat everything between `<!-- GENERATED:... -->` markers as machine-owned.

## Troubleshooting First Runs

Almost every first-run failure maps to one of the patterns below. The validator's error messages are deliberately self-describing — read them before searching:

| Symptom (validator/CI message) | Root cause | Fix |
| --- | --- | --- |
| `expected schema_version=2` | Wrong file or wrong branch edited | Confirm you are editing `data/papers.json` on the v2 structured branch |
| `paper_count mismatch` | Papers added/removed but the count field not updated | Set `paper_count` equal to the actual number of entries |
| `published venue 'X' is not in config/venue_policy.json` | Venue not on the allowlist | See the quality bar in Contributing; venue acceptance is a policy decision, not a code fix |
| `published record uses preprint DOI ...` | DOI belongs to bioRxiv/arXiv/Research Square | Move the preprint DOI to `preprint_url`; use the publisher DOI for `doi` |
| `missing curation receipt in data/curation/2026-09-26.json` | Reviewed paper without provenance record | Add a receipt entry matching the paper's `id` |
| `duplicate title` / `duplicate doi` | Near-duplicate entry | Deduplicate titles after normalization; one record per paper |
| `README.md is out of date. Run: python scripts/build_readme.py` | JSON edited but views not rebuilt | Run the command the message prints, then commit together |

Sources: [scripts/validate_catalog.py](scripts/validate_catalog.py#L24-L26), [scripts/validate_catalog.py](scripts/validate_catalog.py#L49-L54), [scripts/build_readme.py](scripts/build_readme.py#L207-L213), [CONTRIBUTING.md](CONTRIBUTING.md#L24-L29)

## Where to Go Next

You can now operate the full pipeline. Recommended progression from here: if your goal is to *read the research*, go straight to [Guided Reading Tracks](3-guided-reading-tracks). If your goal is to *contribute*, read [Contributing & House Style](4-contributing-and-house-style) before your first PR, then study the data contract in [Paper Catalog Schema v2](6-paper-catalog-schema-v2). To understand *how* the machinery works internally, continue with [Architecture Overview](5-architecture-overview) and the deep dives in [Generators & Bilingual README](10-generators-and-bilingual-readme), [Validation & CI Gates](11-validation-and-ci-gates), [Searchable Catalog Web UI](12-searchable-catalog-web-ui), and [Interactive Landscape Map](13-interactive-landscape-map). For the citation outputs you just generated, see [Exports: CSV & BibTeX](18-exports-csv-and-bibtex); for the Monday automation that feeds candidates into this same pipeline, see [Weekly Candidate Digest](15-weekly-candidate-digest).
