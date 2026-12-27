

This page covers the integrity gate of the VCDesign release pipeline: downloading the frozen processed-data snapshot from the companion Hugging Face dataset and proving — byte for byte — that what landed on disk matches the published SHA-256 manifest. The entire mechanism is one 53-line, standard-library-only script, `tools/verify_processed_data.py`, plus one JSON manifest. Understanding it is a prerequisite for trusting every downstream number: training, evaluation, and the paper results all consume the artifacts this tool validates.

## Why Verification Exists: The Two-Repository Split

VCDesign deliberately splits its distribution. The GitHub repository holds source code, configuration, the synthetic demo, and the manuscript; the large, immutable scientific artifacts — frozen response matrices, knowledge features, comparator scores, the selected checkpoint, and run records — live in the companion dataset `Boom5426/VCDesign` on Hugging Face. The bridge between the two halves is `DATA_MANIFEST.json`, a byte-size and SHA-256 catalog of every released file, which the run configuration also references by name. Because training scripts later refuse to overwrite existing output directories, the release is treated as strictly read-only: verification is how you prove your local copy still honors that freeze before anything consumes it.

![VCDesign framework overview](https://github.com/Boom5426/VCDesign/blob/main/assets/vcdesign_overview.png?raw=true)

| Released artifact | Contents |
| :--- | :--- |
| `inputs/` | Frozen response, STRING, MAP-KG, candidate-knowledge, and comparator arrays |
| `checkpoints/` | Selected epoch-8 reference checkpoint |
| `records/` | Training, selection, evaluation, external-baseline, and verification records |
| `DATA_MANIFEST.json` | Byte sizes and SHA-256 digests for release verification |

The integrity relationships form a small, closed graph: the manifest describes every released file, the run configuration points at the manifest and independently pins the checkpoint hash, and the verifier traverses the whole structure.

```mermaid
graph TB
    subgraph HF["Hugging Face dataset: Boom5426/VCDesign"]
        MAN["DATA_MANIFEST.json<br/>schema: VCDESIGN_PROCESSED_DATA_V1<br/>per-file bytes + SHA-256"]
        INPUTS["inputs/<br/>responses, STRING, MAP-KG,<br/>comparators"]
        CKPT["checkpoints/<br/>final_clean_epoch_008.pt"]
        REC["records/<br/>run records"]
    end
    subgraph GH["GitHub repository"]
        CFG["configs/paper_run_v1.json<br/>selected_checkpoint_sha256"]
        VER["tools/verify_processed_data.py"]
    end
    CFG -- "data_manifest pointer" --> MAN
    CFG -- "duplicate hash anchor" --> CKPT
    MAN -- "size + digest per entry" --> INPUTS
    MAN --> CKPT
    MAN --> REC
    VER -- "reads manifest" --> MAN
    VER -- "re-hashes every file" --> INPUTS
```

Sources: [README.md](README.md#L148-L161), [README.md](README.md#L213-L214), [configs/paper_run_v1.json](configs/paper_run_v1.json#L41-L42)

## Verifying in Three Commands

Verification is Step 1 ("Install and verify the data snapshot") of the four-step reproduction guide and reduces to three commands run from the repository root: install the package, pull the release with a scoped `--include` filter, and run the verifier against the root. The `--include` pattern is the entire download scope — only `inputs/**`, `checkpoints/**`, `records/**`, and `DATA_MANIFEST.json` are fetched, so the repository root doubles as the data root and `--root .` is the natural argument.

```bash
python3 -m pip install -e ".[model,data,dev]"
python3 -m pip install "huggingface_hub>=0.35"
hf download Boom5426/VCDesign --repo-type dataset --local-dir . \
  --include 'inputs/**' 'checkpoints/**' 'records/**' 'DATA_MANIFEST.json'
python3 tools/verify_processed_data.py --root .
```

| Parameter | Meaning | Behavior |
| :--- | :--- | :--- |
| `--root` (required) | Directory containing the downloaded `DATA_MANIFEST.json` | Resolved to an absolute path before any file is touched |
| Exit code | Script result propagated through `SystemExit` | `0` when all files verify; `1` when any check fails |

On success the verifier prints a single summary line using its exact template — `verified {seen}/{seen} processed-data files` — and exits cleanly. On failure it prints one `FAIL {reason}` line per corrupted or missing file before the summary, so the summary denominator (total manifest entries) versus numerator (files that passed) quantifies the damage at a glance.

Sources: [REPRODUCE.md](REPRODUCE.md#L6-L14), [README.md](README.md#L165-L174), [tools/verify_processed_data.py](tools/verify_processed_data.py#L20-L25), [tools/verify_processed_data.py](tools/verify_processed_data.py#L45-L48)

## Anatomy of the Verifier: What Gets Checked, and How

The script enforces a **two-tier failure model**. Tier one is structural: violations that mean the manifest itself cannot be trusted — an unrecognized schema, an absolute path, a `..` traversal segment, or a duplicate entry — raise a `ValueError` and abort immediately. Tier two is content: per-file problems are accumulated into a list, reported at the end, and converted into a nonzero exit code. This split is deliberate — you should never waste a full hashing pass over a manifest that is structurally hostile, but you should see *every* corrupted file in a single run rather than discovering them one rerun at a time.

> [!TIP]
> The tier split doubles as a trust boundary: tier-one aborts fire *before* `seen.add(relative)`, so a hostile manifest cannot get the verifier to hash files outside the root, follow symlinks, or double-count entries. Nothing on disk is even opened until the manifest has passed all structural gates.

| # | Check | Trigger condition | Failure tier | Diagnostic |
| :--- | :--- | :--- | :--- | :--- |
| 1 | Manifest schema | `schema` ≠ `VCDESIGN_PROCESSED_DATA_V1` | Abort (`ValueError`) | `unrecognized processed-data manifest schema` |
| 2 | Path safety | Absolute path, `..` part, or duplicate entry | Abort (`ValueError`) | `invalid or duplicate manifest path: ...` |
| 3 | Presence and type | Not a regular file, or is a symlink | Accumulated | `missing or symlink: ...` |
| 4 | Byte size | `stat().st_size` ≠ manifest `bytes` | Accumulated | `size mismatch: ...` |
| 5 | Content digest | Streamed SHA-256 ≠ manifest `sha256` | Accumulated | `SHA-256 mismatch: ...` |

The digest itself is memory-safe by construction: `digest()` streams the file in fixed 16 MiB blocks through `hashlib.sha256`, so multi-gigabyte `.npy`/`.npz` arrays are hashed without ever being resident in RAM. Checks run in ascending cost order — existence (free), size (metadata stat), digest (full read) — which means truncated downloads are caught by the cheap size check before the expensive hashing pass is spent.

```mermaid
flowchart TD
    A["python3 tools/verify_processed_data.py --root ."] --> B["Load DATA_MANIFEST.json"]
    B --> C{"schema == VCDESIGN_PROCESSED_DATA_V1?"}
    C -- "no" --> X1["ValueError: abort"]
    C -- "yes" --> D["For each manifest entry"]
    D --> E{"absolute path / '..' / duplicate?"}
    E -- "yes" --> X2["ValueError: abort"]
    E -- "no" --> F{"regular file present,<br/>not a symlink?"}
    F -- "no" --> G["FAIL: missing or symlink"]
    F -- "yes" --> H{"st_size == entry bytes?"}
    H -- "no" --> I["FAIL: size mismatch"]
    H -- "yes" --> J["Stream 16 MiB blocks<br/>through SHA-256"]
    J --> K{"digest == entry sha256?"}
    K -- "no" --> L["FAIL: SHA-256 mismatch"]
    K -- "yes" --> M["count as verified"]
    G --> N["Print all FAIL lines<br/>+ verified X/Y summary"]
    I --> N
    L --> N
    M --> N
    N --> O{"any failures?"}
    O -- "yes" --> P["exit code 1"]
    O -- "no" --> Q["exit code 0"]
```

Sources: [tools/verify_processed_data.py](tools/verify_processed_data.py#L11-L16), [tools/verify_processed_data.py](tools/verify_processed_data.py#L25-L35), [tools/verify_processed_data.py](tools/verify_processed_data.py#L36-L44), [tools/verify_processed_data.py](tools/verify_processed_data.py#L45-L52)

## Defense in Depth: Cross-Anchored Hashes

Verification is not a single anchor but a lattice of redundant references. The most important instance: the frozen reference checkpoint `checkpoints/final_clean_epoch_008.pt` has its SHA-256 (`58da13d252faf9bcaa74c53345c0afc380882bdd5f410a77cfa5044f9a6e9484`) recorded in **two independent places** — the checked-in run configuration under `selected_checkpoint_sha256`, and the released processed-data manifest. If the manifest and the configuration ever disagree, you have detected tampering or drift in the release machinery itself, not just in one file. The same configuration's `data_manifest` field names `DATA_MANIFEST.json` explicitly, so the config-to-manifest binding is itself part of the frozen contract.

A subtler anchor covers provenance metadata: per the reproduction guide, the manifest includes release hashes for records whose **compute-host paths were replaced by relative release paths**. In other words, `DATA_MANIFEST.json` is not a raw dump of training-time bookkeeping — it is a re-issued artifact with rewritten relative paths, hashed *after* that rewrite, so the verification covers exactly the bytes a reproducer will download, hostnames and home directories scrubbed away.

> [!TIP]
> Hash equality proves byte fidelity, not scientific provenance. A byte-perfect verification confirms your files match the release — it cannot tell you *which* experiment those bytes encode. The release derives from the Replogle et al. K562 **genome-scale** screen, which differs from the K562 essential screen; cross-check `DATA_SOURCES.md` before assuming the candidate universe is correct.

Sources: [configs/paper_run_v1.json](configs/paper_run_v1.json#L28-L32), [configs/paper_run_v1.json](configs/paper_run_v1.json#L41-L42), [REPRODUCE.md](REPRODUCE.md#L16-L17), [REPRODUCE.md](REPRODUCE.md#L37-L39), [README.md](README.md#L185), [DATA_SOURCES.md](DATA_SOURCES.md#L16-L17)

## Reading Failures and Recovering

Every failure mode maps to a distinct root cause and a distinct recovery. The guiding rule: structural `ValueError`s implicate the manifest itself and should never be "fixed" by hand-editing `DATA_MANIFEST.json`; accumulated `FAIL` lines implicate individual files, and the affected path is named in the message.

| Symptom | Root cause | Recovery |
| :--- | :--- | :--- |
| `ValueError: unrecognized processed-data manifest schema` | Wrong or outdated `DATA_MANIFEST.json` at `--root` | Re-download `DATA_MANIFEST.json` from the release; never hand-edit it |
| `ValueError: invalid or duplicate manifest path` | Manifest tampered with or corrupted in transit | Re-download; treat as a release-integrity incident |
| `FAIL missing or symlink: ...` | Interrupted download, or a tool replaced the file with a link | Re-run the scoped `hf download` command |
| `FAIL size mismatch: ...` | Truncated or partial transfer | Re-run `hf download`; the size check fails before any hashing is spent |
| `FAIL SHA-256 mismatch: ...` | Content drift or corruption that preserved length | Re-download the named file; compare against the manifest entry |
| Summary shows `verified X/Y` with `X < Y` | `Y − X` files failed; details are in the `FAIL` lines above | Fix each named path, then rerun until the exit code is `0` |

Because the verifier returns `bool(failures)` through `SystemExit`, it composes cleanly as a CI gate: any nonzero exit blocks the pipeline. The philosophy mirrors the rest of the reproduction workflow, where long-running stages refuse to overwrite an existing output directory — verification failures are treated as hard stops, not warnings.

Sources: [tools/verify_processed_data.py](tools/verify_processed_data.py#L25-L48), [tools/verify_processed_data.py](tools/verify_processed_data.py#L51-L52), [REPRODUCE.md](REPRODUCE.md#L3-L4)

## Where Verification Sits in the Reproduction Workflow

Verification is the first of four ordered stages: **(1)** install and verify the data snapshot, **(2)** run software checks (`examples/ced_demo.py` plus `pytest -q`), **(3)** train the primary base scorer with `final_clean_model_v1.train` against `configs/paper_run_v1.json`, and **(4)** inspect the paper result. This ordering is load-bearing — the demo is synthetic, pytest exercises protocol contracts, and training consumes the frozen `inputs/` assets listed in the run configuration — so no stage runs against bytes that have not been proven identical to the release.

The verifier is also engineered to travel. `tools/build_code_package.py` explicitly includes `tools/verify_processed_data.py` in its `TOOL_FILES`, while simultaneously excluding the data directories (`checkpoints`, `inputs`, `outputs`, `records`) and data file suffixes (`.npy`, `.npz`, `.pt`, …) from the portable package. The result is a code-only archive that always carries the exact tool needed to validate the data it deliberately omits — the two distributions are paired by design.

| Goal | Entry point |
| :--- | :--- |
| Try CED without external data | `examples/ced_demo.py` |
| Verify the processed release | `tools/verify_processed_data.py` |
| Inspect the frozen run contract | `configs/paper_run_v1.json` |
| Run the complete command sequence | `REPRODUCE.md` |

To continue from here, the natural reading progression is: revisit the code-side entry points in [Repository Map and Entry Points](3-repository-map-and-entry-points), then descend into what the verified `inputs/` actually contain in [Four-Context Data Packs](13-four-context-data-packs), see how this manifest-checking discipline generalizes to protocol assertions in [Contract-and-Protocol Testing Pattern](18-contract-and-protocol-testing-pattern), and finally walk the full four-stage pipeline in [Reproduction Pipeline and Run Contracts](20-reproduction-pipeline-and-run-contracts).
