# A&D — lung-on-chipsim pre-print (HACA-158 / HACA-159)

Workstream `lung-on-chipsim-preprint` · branch `lung-on-chipsim-preprint` · written 2026-11-30 by the
worktree agent from [`PVR.md`](https://github.com/supmo668/bioFM/blob/HEAD/airdlc/context/lung-on-chipsim-preprint/PVR.md). Status: **drafted for the blueprint review**. Design lane
only; no feature code, no paper prose beyond the outline in §6.

This document states no biological number. Quantities are named by their manifest key (§3); the
values are whatever the tracked files yield at build time.

## 1. Shape of the solution

```text
tracked, ratified files ──► chipsim.paper.claims ──► manifest (JSON)
   configs/poc_compounds.yaml                          │
   configs/pgp_adjudication.csv                        ├─► render ──► sections/generated_claims.tex
   data/processed/drugbank_compounds.sha256            ├─► generate ─► tables/*.tex, figures/*.tex
   workstreams/lung-on-chipsim/approvals.md            └─► checks ───► findings (empty = pass)
staged ledgers (unedited) ──► chipsim.paper.ledgers ──┘
paper/*.tex + references.bib ───────────────────────────► checks
paper/arxiv.toml + CITATION.cff ──► CI arxiv-package ──► bundle (.bbl, metadata, PDF)
```

One command per stage: `python -m chipsim.paper claims|generate|check`. Every check fails closed and
names the file, line or quantity it found. The module loop and CI both run `check`.

## 2. Paper directory layout

Mirrors `projects/perturb-seq-eval/paper/` so the repository's generic arXiv pipeline
(`scripts/arxiv_package.py`, `.github/workflows/arxiv-package.yml`) needs no code change.

```text
projects/lung-on-chipsim/
├── CITATION.cff                 title, abstract, the principal as sole author (PVR A4/A8)   [U-008]
├── paper/
│   ├── README.md                what is generated, what is hand-written, how to rebuild
│   ├── arxiv.toml               root_tex, bundle_name, citation_cff = "../CITATION.cff",
│   │                            categories q-bio.QM primary (PVR A3), license               [U-008]
│   ├── paper.tex                preamble + \input of every section
│   ├── references.bib           entries whose DOIs all occur in EVIDENCE_FILES              [U-003]
│   ├── data/claims.json         GENERATED manifest                                          [U-001]
│   ├── sections/
│   │   ├── generated_claims.tex GENERATED subject-named macros                              [U-002]
│   │   ├── introduction.tex · method.tex · application.tex · results.tex · audit.tex
│   │   ├── exploratory.tex      OCT1, labelled exploratory                                  [U-005]
│   │   └── limitations.tex      zero runs, scope                                            [U-007]
│   ├── tables/adjudication_outcome.tex, evidence_bars.tex   GENERATED                       [U-006]
│   └── figures/fig_adjudication_outcome.tex, fig_evidence_bars.tex   GENERATED pgfplots     [U-006]
├── chipsim/paper/               the package (skeleton committed with this A&D)
└── scripts/sealed_suite_results.sh, referee_plugin.py   reviewed source of the referee (§8)
```

The sealed suite is not in the module. It sits at `tests/sealed/lung-on-chipsim-preprint/` from the
repository root (CONA-171), with `_referee/` under it: the plugin, the conftest and the runner the
referee runs (§8).

`arxiv.toml` is **not** committed by the skeleton: the packaging workflow triggers on any
`**/arxiv.toml`, and a paper with no manuscript would turn CI red. U-008 adds it with the
manuscript.

Figures are pgfplots source, not matplotlib PDFs: the module carries no plotting dependency, the
output is a deterministic text file (R6's byte-identity holds for figures too), and `pgfplots`/`tikz`
are already in the pipeline's vouched TeX Live set (`scripts/arxiv_package.py`).

## 3. The claims manifest (`chipsim.paper.claims`, U-001)

`Claim(key, value, subject, source, ratified, derivation)`; `ClaimsManifest` is an ordered tuple
with deterministic JSON (`to_json`/`from_json`, unknown key refused). The key set is closed
(`CLAIM_KEYS`); adding one is a design change.

| key | subject noun (rendered) | derived from | by |
|---|---|---|---|
| `roster_compounds` | compounds in the roster | `configs/poc_compounds.yaml` | `load_poc_roster` |
| `roster_searched` | compounds searched | `configs/pgp_adjudication.csv` (rows with a verdict) | `label_counts` |
| `pgp_yes` / `pgp_no` / `pgp_unknown` | compounds adjudicated P-gp substrate / non-substrate / unknown | `configs/pgp_adjudication.csv` | `label_counts`, `pgp_groups_usable` |
| `roster_measured_target_site` | roster rows resting on measured target-site exposure | the re-audit ledger, count cross-checked against the ruling | `ledgers.evidence_bar_rows` |
| `roster_wrong_source_defects` | roster rows retained as disclosed wrong-source defects | the re-audit ledger | `ledgers.evidence_bar_rows` |
| `snapshot_distinct_identities` | distinct canonical identities | snapshot parquet if its sha256 matches the tracked sidecar; else `pinned` | `len(unique(canonical_inchikey))` |
| `snapshot_rows` | rows | as above | `len(frame)` |
| `simulation_runs` / `fit_runs` / `evaluation_runs` | simulation / fit / evaluation runs | the module's tracked run-record roots | file count (a missing root fails) |

**Derivation honesty.** The snapshot parquet is an untracked build output (`.gitignore:
data/processed/**`). CI never has it, so those two claims are `derivation="pinned"`: the value is
the one `tests/test_published_snapshot_claims.py` pins against the sidecar digest, and the source
field names both. When the parquet is present and matches the digest, the claim is re-derived and
marked `derived`. The manifest never fills a value for an artifact it cannot read.

`ratified` comes from the source: the two configs and the ruled counts are ratified; any value
taken from a ledger whose front matter says unratified is `ratified=False`, and the label check
(§4.4) then requires a label wherever it is used.

## 4. The checks (`chipsim.paper.checks`)

All return `list[Finding(check, path, line, message)]`; `run_all` runs them in order.

1. **Numbers (R1, U-001).** In `RESULTS_SECTIONS`, every numeral is either a claim macro or sits on
   a line whose declared manifest key holds that value. A manifest value differing from the
   written number fails naming the key; an unmanifested numeral fails naming file and line.
   Exempt by rule, not by list: section/figure/table numbering, citation keys, years inside a
   `\cite`, and TeX lengths. Anything else is a finding.
2. **References (R2, U-003).** Every `references.bib` entry has a `doi` field; that DOI
   (case-folded, `https://doi.org/` stripped) occurs in one of `EVIDENCE_FILES`; every `\cite` key
   used has an entry. Evidence set: the two configs and `workstreams/lung-on-chipsim/approvals.md`
   (see open question Q2 on whether ledger DOIs count).
3. **Forbidden content (R3, U-004).** Over every text file in `paper/` (generated ones included):
   InChIKey shape `\b[A-Z]{14}-[A-Z]{10}-[A-Z]\b`, DrugBank accession `\bDB\d{5}\b`, and any
   `claude.ai/` URL. Binary files are refused, not skipped, so nothing hides in one.
4. **Ratification labels (R4, U-005).** `ledgers.load_ledgers` reads each staged ledger's front
   matter into `Ledger(ratification, exploratory, status_text)`. A section that cites a ledger
   (by path or `\ledger{slug}` macro) whose ratification is not `ratified` must carry
   `\unratified{...}` in its heading or first sentence; a section drawing on an `exploratory`
   ledger (the two OCT1 passes) must say "exploratory" in its heading or first sentence.
5. **Structure (R7, U-007).** A `limitations` section exists and states the three run counts via
   their claim macros (all three zero at build time, or the check fails); a scope statement exists
   that names the literature and the method as the claim's subject and lung biology as not.
6. **Protected files (R9, U-009).** `git diff --name-only <base>...HEAD` intersected with
   `PROTECTED_PATHS`. An unresolvable base is a finding, never a pass. CI passes
   `--base origin/main` after a fetch with depth enough to hold the merge base.

## 5. Generators (`chipsim.paper.render`, `chipsim.paper.generate`, U-002/U-006)

- **Render (R5).** Each claim → `\claim<Key>` expanding to "*value subject*" (thousands separator,
  so the snapshot reads as distinct canonical identities and as rows, never bare) and
  `\claim<Key>Value` for table cells only. Prose using `...Value` outside a table is a number-check
  finding, which is how R5's same-sentence rule is enforced.
  A count of one takes its subject's singular ("1 compound …", never "1 compounds …").
- **Adjudication-outcome table and figure.** Verdict × count, every cell a manifest value.
- **Evidence-bar table and figure.** `ledgers.evidence_bar_rows(reaudit)` parses the re-audit
  ledger's per-compound tables by section heading into `EvidenceBarRow(compound, doi, bar,
  defect)`. It refuses unless every roster compound appears exactly once and the measured bar's
  count equals the ruled count. The table names compounds by their roster public names only, one
  row per roster entry, the two wrong-source rows marked as defects "retained by ruling, not by
  evidence". Its caption states that the per-row verdicts are **drafted and unratified** and only
  the count is ratified — this is the ledger's own three-state status, carried in place.
- Determinism: sorted inputs, no timestamps, `\n` line ends; `generate` twice → identical bytes.

## 6. Manuscript outline (theory first, application second; ruling of 2026-11-04)

Outline only. Prose is written in the build and stays a draft until the principal ratifies it (A4);
`paper.tex` carries a ratification-status line on the title page until then.

1. **Introduction** — the question; the two objectives; the scope statement (literature and
   method, not lung biology).
2. **Method (objective 1, theory)** — no coding agent authors a biological value; provenance
   classes; pre-registration of grouping variables and stopping rules; the record keeps reversals
   beside decisions; the derive-at-build-time discipline this paper itself uses.
3. **Application (objective 2)** — the lung-on-chip question; the roster and how it was derived;
   the pre-registered P-gp grouping variable and its amended bar.
4. **Results** — the adjudication outcome (table, figure): from the literature alone the grouping
   is unpopulatable (3 yes / 0 no / 23 unknown); FDA review documents settle three more rows
   (indacaterol yes; roflumilast, aclidinium no), giving 4 / 2 / 20 and a populated grouping. Each
   verdict names its source class. All regulatory determinations are off-tissue (Caco-2 or
   transfected cells). That the variable was reported, not swapped. *(Revised 2026-12-08, decision
   card 85fa7539, approvals row 6.)*
5. **Audit of the roster's own evidence** — evidence bars per row (table, figure), labelled per §5;
   the two retained wrong-source rows as part of the ruling.
6. **Exploratory: OCT1** — labelled exploratory in its heading; unratified.
7. **Limitations** — zero simulation, fit and evaluation runs; simulator built and unrun; abstract-
   level reading depth of the re-audit; snapshot rows versus distinct identities.
8. **Data and code availability** — repository paths of every source file.

## 7. The staged ledgers

The seven files under `workstreams/lung-on-chipsim/findings-staging/` on
`origin/lung-on-chipsim-staging` are checked out onto this branch **byte-identical** (each blob
hash verified equal to the staging branch's, commit with this A&D). They are not edited. Each
already declares its status in its own front matter (`status:`, and for the OCT1 passes
`EXPLORATORY — UNRATIFIED`); that header is the in-place label the 2026-11-04/05 rulings require.
`ledgers.load_ledgers` reads that header, so the label check depends on what the ledger says about
itself, not on a copy of it. Measured before the copy: none of the seven contains a DrugBank
accession or a `claude.ai` URL. They sit outside `paper/`, so the forbidden-content check does
not scan them; the manuscript cites them by path.

## 8. Independent-test runner (preflight gap closed)

`agency.yaml` → `tests.referee_command_lung-on-chipsim` fetches
`refs/heads/test/lung-on-chipsim-preprint-sealed` and pipes the runner **from that commit** into
`sh -s -- FETCH_HEAD` (HACA-498; before it, the command ran the branch's own copy, so a branch
could plant a forged pass).

- `tools/referee` runs it from the repository root. The runner stages the sealed suite (without
  its `_referee/`), the shared conftest `_referee/tests_conftest.py` and the result plugin
  `_referee/referee_plugin.py`, all from the sealed commit's
  `tests/sealed/lung-on-chipsim-preprint/`, into `<module>/.referee.XXXXXXXX/` (the plugin under a
  per-run module name), writes its own `pytest.ini`, and runs `uv run --frozen --no-sync pytest`
  with `--confcutdir` = the stage,
  `PYTEST_DISABLE_PLUGIN_AUTOLOAD=1`, and `PYTEST_ADDOPTS` / `PYTEST_PLUGINS` / `PYTHONPATH`
  dropped. The runner first lists what it trusts from the sealed commit (the fixtures, the suite
  without `_referee/`, the two helpers' blob ids), then installs the branch's project
  (`uv sync --frozen`), before anything is staged and before the results file exists. Its git
  reads ignore replace refs (`GIT_NO_REPLACE_OBJECTS=1`). After the install, `tests/fixtures`, the
  staged suite and the staged helpers must equal those listings byte for byte (raw blobs, regular
  files only, no `.gitattributes`), so an `export-ignore` or a rewritten object the install step
  leaves in `.git` cannot drop a test; otherwise the run is refused. A `_referee/` helper that is missing, a
  symlink, or not in a real directory is `RESULT fail referee-setup`; there is no fallback to
  `scripts/` or `tests/conftest.py`.
- The plugin appends `PLAN <n>` once after collection and exactly one
  `RESULT pass|fail|skip <category>` per item at session end to the file named by
  `REFEREE_RESULTS_FILE`; pytest's stdout is discarded, and the runner prints only lines from that
  file that match the contract. A pytest exit code of 3 or more is `RESULT fail referee-setup`.
  Category = the test's `@pytest.mark.v2r_category("<category>")`; no marker → `uncategorised`,
  which the register halts on. A collection error is not converted into a result, so the run is
  unaccounted and halts. No assertion text, traceback or test name reaches stdout.
- **Trust anchor (HACA-525, CONA-171).** `tests.sealed_dir` is `tests/sealed`, the one sealed root,
  and this workstream's suite is `tests/sealed/lung-on-chipsim-preprint/` under it (`tools/git-push`
  matches the key from the repository root and takes one value; HACA-525 had
  `projects/lung-on-chipsim/tests/sealed`, and CONA-171 moved the suite so that one key covers the
  perturb-seq suite too).
  `tools/git-push` limits a Test Author push to the sealed branch to the sealed root `tests/sealed`
  (not to this workstream's directory under it; see "Not closed"); every other
  path there is the trunk's copy as of the last re-sync. So the plugin and the shared conftest the
  referee runs live in `tests/sealed/lung-on-chipsim-preprint/_referee/`, copied by the Test Author
  from the reviewed trunk sources `scripts/referee_plugin.py` and `tests/conftest.py`. On `main`,
  the sealed dir is meant to change only by a merge of a `test/*-sealed` branch: the
  `sealed-dir-guard` workflow fails any other PR that touches it, and the CTO refuses the same at
  landing.
- **Not closed:**
  - `tools/referee` reads the command line from the refereed checkout's `agency.yaml`
    (AIR-4491), so a branch that edits it bypasses all of the above. `tools/git-push` and the
    test-seal hook read `tests.sealed_dir` from the same checkout (`tools/referee` does not use
    it), so a branch that widens or moves it unguards the sealed dir after the next re-sync. A
    diff to a `tests.referee_command_*` or `tests.sealed_dir` key, or to
    `.github/workflows/sealed-dir-guard.yml`, is reviewed as a change to the referee.
  - Since CONA-189 `sealed-dir-guard` runs on `pull_request`, so a PR runs its own copy of
    `.github/workflows/sealed-dir-guard.yml` and can edit the check away. The control is the CTO's
    review of any diff to that file at landing, as a change to the referee. Every other workflow
    file also runs from the PR's copy, so a PR that adds or edits any file under
    `.github/workflows/` can defeat the guard without touching it (a workflow in the guard's
    concurrency group cancels its run; one can post a status under its check name): that diff is
    reviewed as a change to the referee too. No run starts on a PR with a merge conflict with
    `main` (`pull_request` needs the merge ref), and a missing run is not a pass.
  - The command's own `git fetch` / `git show` run before the runner's `GIT_NO_REPLACE_OBJECTS=1`,
    so a replace ref a previous run's install step left in the shared `.git` can swap the runner.
    Landing 2 prefixes the command with `GIT_NO_REPLACE_OBJECTS=1`.
  - `sealed-dir-guard` is advisory: `main` has no branch protection or ruleset, so a red run does
    not stop a merge, and nothing on the server stops a direct push to `main`. The CTO's refusal at
    landing is the control until `sealed-dir-guard / sealed-dir` is a required check.
  - Nothing restricts who pushes a `test/*-sealed` branch; `tools/git-push` limits only what a
    Test Author push contains, and `sealed-dir-guard` trusts the branch name. The CTO checks who
    pushed it.
  - One sealed root for every workstream (CONA-171): `tools/git-push` and `sealed-dir-guard` allow
    any `test/*-sealed` head to change any workstream's directory under `tests/sealed/`, so another
    workstream's sealed branch could change this suite or its `_referee/` runner. The CTO checks
    at landing that a sealed branch's diff stays in its own workstream's directory. A guard rule
    tying `test/<ws>-sealed` to `tests/sealed/<ws>/` would close this; it is not built.
  - Until the CONA-171 step-5 trunk PR deletes it, a stale copy of this suite stays at
    `projects/lung-on-chipsim/tests/sealed/` on `main`. Nothing reads it, but it is outside the
    sealed dir: `tools/git-push` and `sealed-dir-guard` no longer guard it, and only the test-seal
    hook's text match keeps agents from reading it.
  - The test-seal hook lets only the Test Author and the referee read `tests/sealed/`, so no
    reviewer or CTO agent can check that the `_referee/` copies match the reviewed trunk sources
    (from landing 2, the runner too). A blob-hash compare in CI on `test/*-sealed` PRs would close
    this without read access; it is not built.
  - The fixtures are compared against `<commit>:tests/fixtures`, a trunk path on the sealed
    branch the guard does not cover: the oracle data is only as trusted as the trunk's reviewed
    copy at the last re-sync.
- **Landing order (HACA-525).** Landing 1 moves `tests.sealed_dir`, adds the CI check and makes the
  runner read `_referee/`; the command still pipes `scripts/sealed_suite_results.sh` from the sealed
  branch. That runner needs `_referee/`, so the Test Author's re-sync of `main` onto the sealed
  branch carries the three `_referee/` files in the same push (`PLAN 171` after). Landing 2 points
  the command at `tests/sealed/_referee/sealed_suite_results.sh` (under the module's sealed dir,
  before CONA-171 moved it); `main` must still report
  `PLAN 171`. Out of order, the referee fails closed (`RESULT fail referee-setup` or no output),
  never open.
- **Landing order (CONA-171).** Step 1 (DevOps, trunk PR) sets `tests.sealed_dir: tests/sealed`,
  points the runner's `sealed_rel` and the configured command at
  `tests/sealed/lung-on-chipsim-preprint/` and moves `sealed-dir-guard` to the new root. Step 2
  (Test Author) copies the suite, its conftest and `_referee/` to that directory on
  `test/lung-on-chipsim-preprint-sealed`. The sealed branch merges step 1 first, so `tools/git-push`
  reads the new root from the pushing checkout; a copy pushed before that merge is checked against
  the old root and refused. Step 3 (DevOps) runs the referee from step 1 and from `main` against
  step 2's head; the two outputs must be identical. Step 4: the CTO lands step 1 and step 2 in one
  run, and checks that step 2's diff over step 1 stays in `tests/sealed/lung-on-chipsim-preprint/`.
  Between the two landings the configured command finds no runner at the new path and prints
  nothing, which the referee refuses (closed, never open). Step 5 (a trunk PR, cut only once step 1
  is on `main`; before that the old directory is still the sealed dir and the guard refuses the
  delete) removes the stale copy at `projects/lung-on-chipsim/tests/sealed/`.
- The module loop's `pytest -q` does not collect `tests/sealed` (`norecursedirs` in
  `pyproject.toml`); the referee passes the directory explicitly, which pytest still collects.
- **Probe, 2026-11-30** (throwaway module, not the sealed tree): four tests across pass, fail,
  skip and no-marker gave `PLAN 4` and four `RESULT` lines; the referee's normaliser reported
  `declared 4, unaccounted 0`; a failing assertion's text did not appear.
- Sealed-test authors: every test carries `v2r_category` equal to its unit's `category` in
  `.aiadlc/v2r/register.json`.

## 9. Worklist

`.aiadlc/v2r/register.json`, nine units U-001..U-009, every R1–R9 named in `satisfies`, sealed
tests under `tests/sealed/lung-on-chipsim-preprint/` (CONA-171;
`projects/lung-on-chipsim/tests/sealed/` before). Proposed ceilings (PVR A7): `max_drains 2`,
`max_attempts 3`, `max_spend_usd 25`, `max_wall_clock_s 21600`. The order is in [`PLAN.md`](https://github.com/supmo668/bioFM/blob/HEAD/airdlc/context/lung-on-chipsim-preprint/PLAN.md).

## 10. Open questions for the CTO

- **Q1 — referee identity.** `tools/referee` picks `tests.referee_command_<agent>` from
  `agent-identity --agent`. In this worktree that resolves to `worktree-agent`, not
  `lung-on-chipsim`, so a drain run under this identity falls back to the empty global command and
  stops at "not configured". The drain needs to run as the `lung-on-chipsim` agent, or the key needs
  a second alias. Not changed here.
- **Q2 — the evidence set for R2.** The DOIs of the methods sources (the amendment and its sources)
  appear in `approvals.md` and in the staged ledgers. The design counts only `approvals.md` and the
  two configs as ratified evidence. If a ledger DOI must be cited, either a ruling moves it into a
  ratified file, or R2 is amended to allow a labelled unratified source.
- **Q3 — the ledgers' own "not for any public surface" wording.** The evidence-assembly ledger's
  header still says "NOT FOR ANY PUBLIC SURFACE OR DEPOSIT", which predates the 2026-11-04 amendment.
  The file is carried unedited as instructed; the manuscript cites it by path with its label. Say if
  the paper may not cite it at all.
- **Q4 — preexisting module-loop state (not introduced here).** `ty check chipsim` reports the same 25
  diagnostics on `origin/main` (none in `chipsim/paper`, and CI type-checks only `chipsim/transport`
  and one file). `test_t4_dvc_pointer_tracks_the_snapshot` fails in this worktree because the
  machine-local `.dvc/config.local` (gitignored by design) is absent. Every other test passes.

## 11. Build deltas (HACA-414, 2026-12-10)

Recorded by the worktree agent while building U-001..U-009; each is for the CTO to accept or reject.

- **D1 — six manifest keys added under approvals row 6.** The revised U-006 needs the literature-only
  counts beside the combined ones and each verdict's source class, so `CLAIM_KEYS` gains
  `pgp_{yes,no,unknown}_literature` and `pgp_{yes,no}_regulatory`. The split is derived from the
  source class of `evidence_doi` (an `FDA NDA` id is regulatory), and a test confirms the
  literature-only counts equal the tracked file before commit 675e70f.
- **D2 — R9 vs row 6.** Commit 675e70f changed `configs/pgp_adjudication.csv`, a protected path, on
  the principal's ruling. As written, R9 could never pass on this branch. `check_protected` now
  accepts exactly that ruled transition, pinned by the git blob before and after
  (`RULED_TRANSITIONS`); any other content, or any other protected change, is still a finding.
- **D3 — ledger front matter is read leniently.** The carried ledgers' front matter is not strict
  YAML (values contain `: `) and they are never edited, so `load_ledger` reads `key: value` lines
  with indented continuations instead of a YAML loader.
- **D4 — number declarations.** A results line states a numeral by declaring it with a trailing
  `% claim: <key>` comment (§4.1 said "a line whose declared manifest key"; this is the syntax).
  Names such as Caco-2, OCT1 and R03 are not numerals.
- **D5 — run counts.** The three run claims count run records under `journal/` whose `command` is a
  simulation, fit or evaluation command; no such command is registered, and the journal root must
  exist.
- **D6 — staleness check.** `check` also refuses a generated file that differs from what
  `generate` would write now, so the committed tables cannot drift from the tracked files.
- **D7 — author line.** `CITATION.cff` and the title page carry the principal only (PVR A8), with
  the name and ORCID from `projects/perturb-seq-eval/CITATION.cff` and no affiliation, for the author
  of record to confirm at ratification.

**CTO ruling (HACA-414, 2026-12-15).** D1 to D7 accepted. D2 admits only the one blob transition
the board ruled on card 85fa7539 (approvals row 6). D7 stays as written; the author of record
confirms it at the delivery review. **D1 was not the cause of the two U-006 failures.** HACA-413
found that the two failing `generate` tests over-specified: they required the written
adjudication table to equal a manifest-only call, which §5 and the revised U-006 do not fix. The
design fixes the content of the file `generate` writes, and the build already met it. The suite
was corrected (`a210c34`) with no code change. After that suite was merged, the referee reported
171/171 (paper/generate 25/25), and U-006 closed with attempts unchanged at 3.
