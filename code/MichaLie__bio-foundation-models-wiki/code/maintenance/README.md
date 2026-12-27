# Reproducible maintenance harness

This directory turns the policy in [`MAINTENANCE.md`](https://github.com/MichaLie/bio-foundation-models-wiki/blob/HEAD/MAINTENANCE.md) into executable, agent-neutral gates. It is safe for a public fork: it does not publish, push, open issues, spend money, or upload catalogue content. The one thing that writes anywhere is the scheduled `live-links` job in `.github/workflows/quality.yml`: when a link needs a person, it opens or updates a single `link-check` issue in the repository it runs in.

## Commands

```bash
python3 -m pip install -r requirements-maintenance.txt
python3 maintenance/run_maintenance.py --mode quick
python3 maintenance/run_maintenance.py --mode full
python3 maintenance/run_maintenance.py --mode release
python3 maintenance/simulate_maintenance.py
python3 -m unittest discover -s maintenance -p "test_*.py"
```

- `quick` rebuilds twice, runs the preview validator, validates the full JSON Schema with format checking, checks stable IDs/names/aliases/dates, checks canonical-data immutability, and runs `git diff --check`.
- `full` adds a live audit of every catalogue URL. HTTP 404/410 is a hard failure; unresolved network/server errors produce `review_required`; authentication, bot protection, and rate limits are recorded as `restricted`, not falsely called broken. Hosts that refuse page requests from shared runners are asked through their own data services: Hugging Face pages at `huggingface.co/api/...` (file pages at `/raw/`), bioRxiv/medRxiv article pages and publisher-refused `doi.org` links at the doi.org handle service. Such rows name the address that was asked in `checked_via` and say in `note` what the answer shows; `reachable` there means the repository or DOI exists, and the human-facing page was not opened. When Hugging Face answers "too many requests" and says how long to wait, the audit waits and asks again (at most 20 minutes of waiting per run). Addresses that do not answer, or whose server reports its own failure (HTTP 5xx), are asked once more at the end of the run. A file in a gated Hugging Face repository counts as present when the repository lists it. `HF_TOKEN` and `GITHUB_TOKEN` are used when set, each sent only to its own host; neither is required.
- `--tolerate-unanswered` is for the scheduled link job and is refused in `release` mode. With it, addresses that never answered or still report a server failure (HTTP 5xx) are listed in `.maintenance-output/link-attention.md` and do not decide the verdict; without it they produce `review_required` as before. That file also lists gone links, server errors, Hugging Face repositories that moved or are no longer public, and DOIs unknown to doi.org; the workflow posts it to the `link-check` issue.
- `release` invokes the strict governance gate as well. It must remain red while publisher, catalogue licence, release version, evidence, or distributions are unresolved.
- `test_link_audit.py` tests the audit's routing, waiting and verdict rules without touching the network.
- `simulate_maintenance.py` copies the repository into isolated temporary directories and proves that a valid synthetic addition passes while invalid vocabulary, alias collisions, impossible dates, stale public distributions, and unresolved release governance are caught. It never adds the synthetic record to the real catalogue.

Reports are written to `.maintenance-output/` and are ignored by Git. CI uploads them as workflow artifacts. A passing automated report is necessary but not sufficient for publication: primary-source appraisal, rendered review, and explicit human approval remain mandatory.

## Checking the interactive reader

Edit `build_html.py`, `index_reader.html`, `index_reader.css`, `index_reader.js` and `reader_links.json`. Run `python3 build.py` to regenerate the two HTML copies. The generated page embeds the records and uses the existing local font. It needs no web server.

The offline tests in `maintenance/test_reader.py` run with the unit tests above. They compare both HTML copies with the current catalogue and keep the register lookup limited to identifiers, names, aliases, reason class and date. They also check local links, access wording, review pairs and annotations.

For optional browser testing, use a local Playwright installation with the browsers you want to test. Set `PLAYWRIGHT_ROOT` to the absolute path of the Playwright package if Node cannot find it.

```bash
node maintenance/check_reader.cjs chromium
node maintenance/check_reader.cjs firefox
node maintenance/check_reader.cjs webkit
```

The browser tests open `docs/index.html` as a file. You can also set `READER_URL` to the equivalent page served on loopback. The harness blocks other destinations. It checks every name, alias, stable ID, task set, pair of filters, year choice and sort control. It opens each record, compares the full access text and visible links, exercises reserved IDs and checks the sticky table and small-screen layout.

When the data change, review dated notices against the cited source and confirm that the edition hints still point to the right sides of the register. A broken secondary citation and a missing project are different questions. Check each companion link on the live site, including the selected anchor. For a comparison, verify the shared publication or repository. A worked example describes a research question and carries no claim about model performance.
