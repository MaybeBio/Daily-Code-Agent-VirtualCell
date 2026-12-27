

The θ₆ vector is the compact biophysical descriptor that PertResolve attaches to every protein-coding variant condition in its benchmark: three physicochemical differences plus three position-based annotations, packed into a length-6 array. This page covers what each component encodes, how `compute_theta` derives them, where they are stored in `pertresolve_bench.csv`, and — critically — why the repository ships a spec-driven rebuilder (`scripts/build_bench_features.py` + `configs/bench_features.yaml`) that can regenerate and audit the committed feature columns. Split design itself is the domain of [Benchmark Metadata & Split Design](18-benchmark-metadata-and-split-design); here we focus on the feature columns that sit alongside those splits.

Sources: [features.py](/pertresolve/features.py#L1-L72), [build_bench_features.py](/scripts/build_bench_features.py#L1-L31), [bench.py](/pertresolve/bench.py#L16)

## What θ₆ Encodes

Each variant condition is reduced to six numbers, organized as two families. The first three components are **substitution-intrinsic**: they depend only on which amino acid replaced which, and are computed from fixed reference scales. The last three are **position-annotated**: they depend on where the substitution lands relative to curated functional regions of the gene. This split matters architecturally — the physicochemical terms come from a closed amino-acid table, while the annotation terms come from an external, human-curated spec that the repository keeps deliberately explicit.

| # | Column | Family | Scale / source | Values |
|---|--------|--------|----------------|--------|
| 1 | `d_hydro` | Physicochemical | Kyte-Doolittle hydrophobicity difference (mut − wt) | Continuous |
| 2 | `d_vol` | Physicochemical | Zamyatnin 1972 side-chain volume difference (Å³) | Continuous |
| 3 | `d_charge` | Physicochemical | Charge at pH 7 difference (D/E −1, K/R +1, H +0.1) | Continuous |
| 4 | `fold_core` | Annotation | Residue falls inside a declared structural-core range | 0.0 / 1.0 / declared tiers (e.g. 0.5) |
| 5 | `cat_switch` | Annotation | Residue is a declared functional-switch/catalytic residue | 0.0 / 1.0 |
| 6 | `is_hotspot` | Annotation | Residue is a declared hotspot codon/region, or the variant is a named hotspot | 0.0 / 1.0 |

The canonical column order is fixed in one place in the builder and mirrored by the loader:

```python
THETA_COLUMNS = ["d_hydro", "d_vol", "d_charge", "fold_core", "cat_switch", "is_hotspot"]
```

Sources: [build_bench_features.py](/scripts/build_bench_features.py#L48-L49), [bench.py](/pertresolve/bench.py#L16), [features.py](/pertresolve/features.py#L4-L23)

## Computation: `compute_theta`

The single computational primitive is `compute_theta(wt_aa, mut_aa, position, protein_length, ...)` in `pertresolve/features.py`. It differences three amino-acid lookup tables — the Kyte-Doolittle hydrophobicity scale for all 20 residues, Zamyatnin side-chain volumes, and pH-7 charges — then gates three binary flags on optional annotation inputs: `domain_ranges` sets `fold_core = 1.0` when the 1-based position falls in any inclusive `(start, end)` range, `catalytic_residues` sets `cat_switch`, and `hotspot_positions` sets `is_hotspot`. The returned array is always shape `(6,)` in the canonical order above.

```python
d_hydro = _KD.get(mut_aa, 0) - _KD.get(wt_aa, 0)
d_vol   = _VOL.get(mut_aa, 0) - _VOL.get(wt_aa, 0)
d_charge = _CHARGE.get(mut_aa, 0) - _CHARGE.get(wt_aa, 0)
```

Note that `protein_length` is accepted but never read; the builder exploits this by passing a sentinel (`PROTEIN_LENGTH_UNUSED = 0`) rather than shipping per-gene lengths that no code path verifies. The function is the declared **single source of truth** for the physicochemical terms — the rebuilder calls it per substitution rather than reimplementing the scales.

Sources: [features.py](/pertresolve/features.py#L26-L71), [features.py](/pertresolve/features.py#L57-L59), [build_bench_features.py](/scripts/build_bench_features.py#L57-L60)

## Where θ Lives: the Benchmark Table and Its Loader

The committed table `data/pertresolve_bench.csv` carries the six θ columns alongside the metadata: gene, protein accession, variant name, cell counts, the measured effect size `r`, split-role columns for splits 1–6, and raw copies of the physicochemical terms (`d_hydro_raw`, `d_vol_raw`, `d_charge_raw`). It holds 472 rows — 470 protein-coding variant conditions plus 2 `WT` reference rows.

```text
gene,protein,variant,n_cells,r,is_heldout_default,dataset,cell_type,
d_hydro,d_vol,d_charge,fold_core,cat_switch,is_hotspot,
d_hydro_raw,d_vol_raw,d_charge_raw,split1_role,...,split6_role
```

The `PertResolveBench` loader exposes the vector as a dictionary keyed by variant name:

```python
bench = PertResolveBench.load()
theta = bench.get_theta("TP53")   # {variant_name: np.array(6,)}
```

By default `get_theta` excludes the `WT` reference rows so that a reference condition is never presented as a scored variant; pass `include_reference=True` to include them as metadata. The loader performs no transformation — it reads the six columns as stored, so the interpretation of the values (raw units, standardization state) is entirely inherited from the table's provenance.

Sources: [bench.py](/pertresolve/bench.py#L132-L150), [bench.py](/pertresolve/bench.py#L40-L62), [pertresolve_bench.csv](/data/pertresolve_bench.csv#L1), [README.md](/data/README.md#L4-L6)

## Why the Table Has a Rebuilder: Two Documented Defects

The committed feature table entered git without a generator — no script in the repository or on the compute server produced it — and the builder's docstring records the two defects that survived in it as a result. This is the central story of this page: θ₆ is not just a vector, it is a *provenance contract*, and the rebuilder exists to make that contract enforceable.

**Defect 1 — `is_hotspot` leaked the measured response.** For GATA1, the committed `is_hotspot` flag was reproduced 255/255 by `(severity_dist >= 80th percentile) OR clinvar_pathogenic`, where `severity_dist` correlates with the measured variant-to-wild-type expression distance at Pearson 1.0000. In other words, a model input was a thresholded readout of the very response being predicted, with the threshold computed across held-out variants. The GATA1 `is_hotspot` column reaches Spearman **+0.74** against the measured effect size `r`.

**Defect 2 — physicochemical terms were unreproducible.** The TP53 and KRAS `d_hydro`/`d_vol`/`d_charge` columns do not reproduce the amino-acid tables in `pertresolve.features`: the same substitution takes different values at different positions, and `d_vol` is compressed onto a near-constant pedestal.

The rebuilder's strategy is deliberately not to invert whatever transform produced the committed values — it **recomputes θ from its definition**: `compute_theta` for the physicochemical terms, plus an explicit annotation spec for the positional flags. Measured columns (`r`), cell counts, and split roles are passed through untouched, because no annotation spec can produce measured quantities.

Sources: [build_bench_features.py](/scripts/build_bench_features.py#L2-L21), [bench_features.yaml](/configs/bench_features.yaml#L3-L8), [build_bench_features.py](/scripts/build_bench_features.py#L22-L25)

> [!TIP]
> The invariant that distinguishes a leak is **provenance, not correlation**. A feature computed without ever reading the response can legitimately correlate with it — the rebuilt KRAS `d_vol` reaches Spearman +0.41 with zero leakage, because variants in structural cores really do have larger effects. A column that cannot be regenerated from the variant name plus the spec is the one carrying foreign information; that is the test `is_hotspot` failed.

## The Annotation Spec: `configs/bench_features.yaml`

The YAML spec is the single source of truth for every position-dependent component of θ. It declares an ordered list of `fold_core` tiers (first matching tier wins, so more specific tiers must come first — declaring a tier is what makes that value *legal*), then per-gene annotation entries for the four benchmark genes. Every range is inclusive and 1-based, matching the residue numbering used in variant names, and provenance is recorded as inline comments next to each entry.

| Gene | Structural core (f_v) | Switch residues (s_v) | Hotspot definition (h_v) |
|------|----------------------|----------------------|--------------------------|
| TP53 | DNA-binding domain 94–293 | none declared | COSMIC/IARC missense hotspot codons (11 codons, e.g. 175, 248, 273) |
| KRAS | G-domain 1–169 | G12, G13, Q61 | COSMIC/IARC hotspot codons [12, 13, 59, 61, 117, 146] |
| GATA1 | Zinc fingers ZF1 204–228, ZF2 258–282 | zinc-coordinating cysteines (8 residues) | same cysteines **plus** 4 named ClinVar-pathogenic variants |
| JAK1 | Kinase domain 866–1154 | *empty (PENDING)* | **range-based**: JH2 pseudokinase 583–855 and JH1 kinase 875–1153 |

The spec is equally explicit about what it refuses to guess. Entries marked **PENDING** — the `interaction_regions` that would justify an f_v = 0.5 tier for all four genes, and JAK1's switch residues — are left empty rather than fabricated, even though the committed table carries 0.5 values for 54 GATA1 rows and an undocumented 0.3 for 3 JAK1 rows. Four open decisions are listed at the bottom of the file, and the builder reports every row that consequently differs from the committed table instead of silently resolving them.

Sources: [bench_features.yaml](/configs/bench_features.yaml#L1-L15), [bench_features.yaml](/configs/bench_features.yaml#L19-L26), [bench_features.yaml](/configs/bench_features.yaml#L28-L90), [bench_features.yaml](/configs/bench_features.yaml#L138-L151)

## The Rebuild Pipeline

The builder turns a variant name plus a gene's spec entry into a six-vector through a small, inspectable pipeline. Name parsing handles three shapes: missense substitutions matching `X123Y` (comma-separated for multi-substitution conditions), position-only conditions such as `Q387*` (stop-gained) or `syn_L158` (synonymous), and wild-type labels (`WT`, `wt`, `WT_control`), which map to an all-zero vector. Missense conditions get `compute_theta` per substitution with the physicochemical terms **averaged across substitutions**; annotation flags are recomputed locally so the declared tiers apply. Non-missense conditions follow the spec's `non_missense` policy: physicochemical terms zeroed (the committed table instead wrote one shared placeholder triple for all eight JAK1 such conditions), annotations assigned by position whenever the name carries a residue.

```mermaid
flowchart LR
    A["pertresolve_bench.csv<br/>(rows + passthrough columns)"] --> B["parse_variant<br/>missense / position_only / wildtype"]
    C["configs/bench_features.yaml<br/>(tiers + per-gene annotations)"] --> D["annotations<br/>f_v, s_v, h_v"]
    B --> E["compute_theta<br/>d_hydro, d_vol, d_charge"]
    E --> F["build_row<br/>θ₆ = concat"]
    D --> F
    F --> G["check_tiers<br/>+ binary fold_core cross-check"]
    G --> H["response_correlation<br/>(advisory diagnostic)"]
    H --> I["audit / compare<br/>(hard gate)"]
    I --> J["rebuilt CSV"]
```

Sources: [build_bench_features.py](/scripts/build_bench_features.py#L51-L61), [build_bench_features.py](/scripts/build_bench_features.py#L103-L126), [build_bench_features.py](/scripts/build_bench_features.py#L157-L184), [bench_features.yaml](/configs/bench_features.yaml#L106-L126)

Two self-consistency checks guard the pipeline's integrity. `check_tiers` asserts that every annotation column takes only values the spec declares legal, so an f_v of 0.5 cannot appear unless an `interaction_region` tier is declared. `cross_check_binary_fold_core` additionally asserts that, for genes with no 0.5 tier, the rebuilt `fold_core` equals `compute_theta`'s answer — keeping `pertresolve.features` the single source of truth for the binary case so that script and package cannot drift apart silently.

Sources: [build_bench_features.py](/scripts/build_bench_features.py#L213-L222), [build_bench_features.py](/scripts/build_bench_features.py#L187-L210)

## Gates: Diagnostic vs. Hard Audit

The builder draws a careful line between two kinds of checks, and conflating them is exactly how the original `is_hotspot` defect would go undetected.

| Check | Function | Severity | What it tests |
|-------|----------|----------|---------------|
| `response_correlation` | Spearman of each feature vs. measured `r`, per gene (≥ `min_variants: 20`) | **Advisory diagnostic** — flags anything above `max_abs_spearman: 0.20`, fails nothing | Whether a feature tracks the response (a correct feature may and should) |
| `audit` | Rebuilds every feature column from the spec and diffs against the candidate table | **Hard gate** — raises `LeakageError` on any differing row | Whether feature columns are *reproducible from the definition* |
| `compare` | Per gene/column count of differing rows vs. a reference table | Informational | Where a rebuild diverges from a committed table |

The provenance logic is worth internalizing: run `--audit data/pertresolve_bench.csv` and the two known defects fail the gate; run it against a table the script itself produced and it passes. Correlation screening would reject the correct KRAS `d_vol`; the audit accepts it because every value traces back to the variant name and the spec.

Sources: [build_bench_features.py](/scripts/build_bench_features.py#L225-L258), [build_bench_features.py](/scripts/build_bench_features.py#L261-L294), [build_bench_features.py](/scripts/build_bench_features.py#L297-L310), [bench_features.yaml](/configs/bench_features.yaml#L128-L136)

## Using the Builder

The CLI supports building, diffing, and auditing in one invocation, with guard rails against contaminating canonical inputs:

```bash
# Rebuild to a new file and diff against the committed tables
python scripts/build_bench_features.py \
    --out /tmp/pertresolve_bench_rebuilt.csv \
    --compare data/pertresolve_bench.csv

# Hard gate: fail unless a table's feature columns reproduce from the spec
python scripts/build_bench_features.py --audit data/pertresolve_bench_v2.csv
```

| Flag | Meaning |
|------|---------|
| `--rows` | Row source supplying condition list + passthrough columns (default `data/pertresolve_bench.csv`) |
| `--spec` | Annotation spec (default `configs/bench_features.yaml`) |
| `--out` | Destination CSV for the rebuild; omitted with `--audit` |
| `--compare` | Repeatable table to diff the rebuild against |
| `--audit` | Repeatable hard gate: fail unless reproducible from the spec |
| `--force` | Only way to write over a table tracked in `data/` — refused by default because canonical tables are inputs to every published number |

Writes into `data/` require `--force`, and output paths are additionally vetted by `reject_repo_results` so the builder cannot clobber analysis outputs. Inputs are validated by `require_inputs` before any work begins, consistent with the repository-wide path contract described in [Explicit Path & Output Guards](22-explicit-path-and-output-guards).

Sources: [build_bench_features.py](/scripts/build_bench_features.py#L313-L342), [build_bench_features.py](/scripts/build_bench_features.py#L323-L334)

## Standardization: A Deliberate Omission

The spec emits the physicochemical terms in physical units — Kyte-Doolittle, cubic angstroms, pH-7 charge — and pointedly does **not** standardize them. The rationale is recorded in the YAML: the paper's Methods state the terms were "standardized across the variant feature table before model fitting," but the standardizer baked into the committed table was fitted on all 444 non-JAK1 non-wild-type rows *at once*, 76 of which are split1 test variants — meaning test variants influenced the normalization of training features. Refitting standardization inside the training loop, on training variants only, removes that leak.

> [!TIP]
> Consumers reading the θ columns must standardize on training variants themselves. The harness's `theta_map` currently performs no standardization at all, so raw physical-unit values flow straight into any model you attach — decide your normalization policy explicitly per training fold.

Sources: [bench_features.yaml](/configs/bench_features.yaml#L92-L104)

## Reading On

θ₆ is one half of each benchmark row's model-facing payload; the other half — how the 470 variant conditions are assigned to the six named splits (Random, OOD-Position, OOD-Mechanism, Cross-Gene, Low-N, PerturbNet-Compat) — is covered in [Benchmark Metadata & Split Design](18-benchmark-metadata-and-split-design). Where the full feature bundle, ESM-1v embeddings and Supplementary Data workbook live, see [Hugging Face Benchmark Assets](20-hugging-face-benchmark-assets). For how variant predictions built on these features are scored end-to-end, continue to [Perturbation Discrimination Score](14-perturbation-discrimination-score) and the metric adapter at [evaluate_variant Metric Adapter](17-evaluate_variant-metric-adapter).
