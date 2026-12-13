

This page explains the **contract every contributor works under** in `virtual-tissue`: which actions are forbidden, how changes reach the `main` branch, and what happens between opening a pull request and merging it. These rules are not bureaucratic decoration — they exist because five fellows and three mentors push to the same repository in parallel, and the project's deliverable is itself a piece of shared GitHub infrastructure. If you want the hands-on mechanics (setting up your environment, running your first commit), read [Contributing Workflow](4-contributing-workflow) first; this page is about the *rules of the game* and *how review works*.

## The First Rule: Direct Pushes to `main` Are Blocked

The repository operates on a single protected branch. **No one — including you — can push commits directly to `main`**; every change, no matter how small, must travel through a pull request (PR). For a beginner, a pull request is a proposal: "here are my commits on a side branch, please review them before they become part of `main`". This is called a *trunk-based* workflow, and it guarantees that every line on `main` has passed at least one pair of human eyes plus the automated checks before landing.

The workflow always starts by syncing your local copy against the upstream branch (`git switch main && git pull`) before you cut a new branch — this prevents you from accidentally building on a stale base and creating merge conflicts for yourself later.

Sources: [CONTRIBUTING.md](/CONTRIBUTING.md#L18-L28)

## Branch Naming and Pull Request Size

Every piece of work lives on a named branch that signals its purpose through a prefix. Reviewers use the prefix to set expectations before reading a single line of code, and the history of `main` stays self-documenting. The four sanctioned prefixes are:

| Prefix | Use it for | Example from the docs |
|---|---|---|
| `feat/` | New functionality | `feat/attention-pooling` |
| `fix/` | Bug fixes | `fix/loader-crash` |
| `exp/` | Experiments (benchmarks, probes, ablations) | `exp/leace-probe` |
| `docs/` | Documentation-only changes | `docs/review-guide` |

Size is governed by an explicit target: **keep PRs under roughly 400 lines changed**. This is a social rule rather than a machine-enforced one — a 400-line diff can be meaningfully reviewed in one sitting, while a 2,000-line diff tends to get a rubber-stamp approval, which defeats the entire purpose of review. If your change is naturally larger, split it into a sequence of small PRs that each link back to the same issue.

Sources: [CONTRIBUTING.md](/CONTRIBUTING.md#L21-L22), [CONTRIBUTING.md](/CONTRIBUTING.md#L42)

## The Review Process, Step by Step

The diagram below shows the complete life of a change. Prerequisites for reading it: an **issue** is a tracked unit of work on GitHub; a **draft PR** is a pull request explicitly marked as work-in-progress (visible to the team, but not yet eligible for merge); **CI** (Continuous Integration) refers to automated checks that must pass — shown as "green" — before a merge is allowed; and **squash-merge** means all of your branch's commits are compressed into exactly one commit when they land on `main`.

```mermaid
flowchart TD
    A["Pick or open an issue"] --> B["Sync local main<br/>git switch main, git pull"]
    B --> C["Create named branch<br/>feat/ fix/ exp/ docs/"]
    C --> D["Commit and push<br/>pre-commit may auto-fix formatting"]
    D --> E["Open Draft PR<br/>link the issue with Closes reference"]
    E --> F{"Work complete?"}
    F -- "No, keep pushing" --> D
    F -- "Yes" --> G["Mark PR ready,<br/>request review"]
    G --> H{"One approval<br/>AND green CI?"}
    H -- "Changes requested" --> D
    H -- "main moved meanwhile" --> I["Update branch on PR<br/>or pull main and push"]
    I --> G
    H -- "Approved" --> J["Squash-merge into main"]
    J --> K["Remote branch auto-deleted,<br/>clean up local with git branch -d"]
    K --> L["Linked issue closes<br/>automatically"]
```

Three details in this lifecycle deserve attention. First, the PR **must link its issue** (e.g. `Closes #12` in the description) — this is what makes the issue close itself on merge and keeps the project's issue list an accurate map of reality. Second, review has a **two-key gate**: one human approval *and* green CI are both required; neither alone is sufficient. Third, if `main` moves while your PR is open (someone else merged first), you are responsible for updating your branch — either with the **Update branch** button on GitHub, or locally via `git pull origin main` followed by `git push`.

> [!TIP]
> Because squash-merge compresses your branch into a single commit, intermediate commits like "wip" and "fix typo" never appear on `main`. The durable record of *why* a change was made is therefore the PR description and linked issue — write them as if the commit message were the only thing future-you will ever read.

Sources: [CONTRIBUTING.md](/CONTRIBUTING.md#L19-L28), [CONTRIBUTING.md](/CONTRIBUTING.md#L33-L34)

## What Reviewers and Automation Actually Check

Review in this repository is layered: some rules are enforced by machines, some by the reviewer, and the two complement each other. The automation layer comes from **pre-commit**, a tool you install once during setup (`pre-commit install`) that runs on every `git commit` and automatically reformats your files. When it silently modifies files, your commit aborts — the fix is simply `git add .` and commit again. Style itself is governed by **ruff**, configured to a 100-character line length in `pyproject.toml`. CI additionally runs the default test suite, which excludes GPU and slow-marked tests so that checks stay fast.

| Layer | What it checks | Enforced by |
|---|---|---|
| Pre-commit hooks | Formatting and style; auto-fixes and blocks the commit if it changed files | Local, on every commit |
| Ruff | Lint rules, 100-character line limit | Pre-commit / CI |
| CI test suite | Default (fast) tests pass | GitHub, required for green CI |
| Human reviewer | Correctness, PR size, issue linkage, rule compliance | One required approval |

One obligation falls on *you* rather than the machines: tests marked `@pytest.mark.gpu` or `@pytest.mark.slow` are **excluded from CI by default**, so the rule is that you must run them locally (`pytest -m gpu`, `pytest -m slow`) and confirm they pass **before requesting review**. The reviewer cannot verify what CI never ran. The full marker taxonomy is covered in [Testing Strategy and Pytest Markers](26-testing-strategy-and-pytest-markers).

Sources: [CONTRIBUTING.md](/CONTRIBUTING.md#L15), [CONTRIBUTING.md](/CONTRIBUTING.md#L30-L32), [CONTRIBUTING.md](/CONTRIBUTING.md#L50-L51), [pyproject.toml](/pyproject.toml#L17-L22)

## The Non-Negotiable Rules

Four rules in the repository are absolute, and it is worth understanding the *reason* behind each rather than just the letter:

| Rule | Why it exists | Consequence of breaking it |
|---|---|---|
| **Never push to someone else's branch without asking** | Their branch is their working state; a surprise push can destroy work in progress | Trust damage; potentially lost commits |
| **Keep PRs under ~400 lines changed** | Review quality collapses on large diffs | Rubber-stamp approvals, hidden bugs |
| **No data, model weights, or credentials in the repo — ever** | Research artifacts are huge or secret; Git is neither a file store nor a vault | Bloat, leaked secrets, broken clones |
| **GPU/slow tests run locally before review** | CI never executes them by default | Untested code merged on green CI |

The "no data or credentials" rule deserves emphasis for beginners coming from other fields: a wandb API key, a downloaded `.h5` dataset, or a trained checkpoint must never enter a commit, even temporarily. Git history is effectively permanent — removing a secret from a later commit does not remove it from the repository's past. Large artifacts belong in external storage; credentials belong in environment variables or secret managers.

Sources: [CONTRIBUTING.md](/CONTRIBUTING.md#L40-L43), [CONTRIBUTING.md](/CONTRIBUTING.md#L50-L51)

## Dependency Changes: Two Files, One Pull Request

Adding a package is the one change type with its own mandatory procedure, because this project pins its environment through a lockfile. The process: add the dependency to `environment.yml` (the human-readable declaration), then regenerate `conda-lock.yml` for all three supported platforms (`osx-arm64`, `linux-64`, `linux-aarch64`), and finally **commit both files together in the same PR**. The lockfile is what every teammate installs from (`conda-lock install -n virtual-tissue conda-lock.yml`), so it — not `environment.yml` — is the actual source of truth for what runs on anyone's machine.

```mermaid
flowchart LR
    A["Edit environment.yml<br/>add the package"] --> B["Regenerate lockfile<br/>conda-lock with 3 platforms"]
    B --> C["Commit BOTH files<br/>in the same PR"]
    C --> D["Review + merge"]
    D --> E["Teammates resync:<br/>conda-lock install after pulling"]
```

> [!TIP]
> The two-file rule exists because `environment.yml` and `conda-lock.yml` describe the same environment at different resolutions — the former is your *intent*, the latter the *fully resolved result* for every platform. Committing only one means the next `conda-lock install` silently produces a different environment than yours, which is one of the hardest classes of bug to trace. If you ever pull and find imports failing, the first reflex is to re-run `conda-lock install` and check whether `conda-lock.yml` moved in the latest commits.

The environment pinning strategy itself — why a lockfile, what the platform targets mean — is documented in [Reproducible Environment with Conda-Lock](25-reproducible-environment-with-conda-lock).

Sources: [CONTRIBUTING.md](/CONTRIBUTING.md#L35-L36), [CONTRIBUTING.md](/CONTRIBUTING.md#L44-L49), [environment.yml](/environment.yml#L1-L13)

## Where Review Authority Lives and Where Questions Go

The reviewing pool is the five-person fellow team (Gary Klajer, Christian Langridge, Faith Ogundimu, Amine Ould, Raphaël Rubrice), with the three mentors — Jérémie Kalfon, Cécile Badoual, and Quentin Garrido — available for scientific direction. The team also practices what it preaches at the document level: the project proposal itself is labelled "Draft for team review" before anything becomes final, mirroring the draft-PR habit of the code workflow. This matters because the proposal commits the team to delivering reproducible infrastructure — "data loaders, a fixed evaluation protocol, integration metrics" — on this GitHub repository, which is exactly what the review process protects.

When the workflow itself is confusing, the sanctioned channel is not a side conversation but a **GitHub issue labelled `documentation`** — this keeps questions visible to everyone and, when resolved, turns them into permanent documentation improvements (typically via a `docs/` branch through the same PR process described above).

Sources: [CONTRIBUTING.md](/CONTRIBUTING.md#L52), [project_proposal.md](/project_proposal.md#L1-L5), [project_proposal.md](/project_proposal.md#L24-L28), [README.md](/README.md#L97-L109)

## Quick Reference: The Rules at a Glance

For day-to-day use, here is the complete rule set compressed into one table you can keep open while working:

| Situation | Rule | Action |
|---|---|---|
| Want to change code on `main` | Direct pushes blocked | Branch → PR → review → squash-merge |
| Starting work | Always branch from fresh `main` | `git switch main && git pull` first |
| Naming your branch | Prefix + short description | `feat/…`, `fix/…`, `exp/…`, `docs/…` |
| PR still in progress | Open it as a **draft** | Mark ready only when reviewable |
| Pre-commit rewrote your files | That is normal auto-formatting | `git add .` and commit again |
| Conflicts after `main` moved | You update your branch | **Update branch** button, or pull + push |
| Adding a dependency | Two files, one PR | `environment.yml` + regenerated `conda-lock.yml` |
| Environment broken after pulling | Lockfile probably changed | `conda-lock install -n virtual-tissue conda-lock.yml` |
| Slow or GPU test written | CI will not run it | `pytest -m slow` / `pytest -m gpu` locally, pre-review |
| Workflow question | Open an issue | Label it `documentation` |

Sources: [CONTRIBUTING.md](/CONTRIBUTING.md#L18-L53)

## Where to Go Next

This page closes the Engineering Practices arc, but the rules here only make sense alongside the practices they protect. If you have not yet made your first contribution, walk through [Contributing Workflow](4-contributing-workflow), which covers the one-time setup (`conda-lock install`, `pre-commit install`) that this page assumes. To understand *why* the two-file dependency rule is so strict, read [Reproducible Environment with Conda-Lock](25-reproducible-environment-with-conda-lock), and to see what the gpu/slow markers actually gate, continue to [Testing Strategy and Pytest Markers](26-testing-strategy-and-pytest-markers). For the people behind the approvals — who reviews what, and how the five research workstreams divide the labour — see [Team Structure and Research Workstreams](9-team-structure-and-research-workstreams).
