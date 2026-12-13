

EMBER's benchmark suite does not evaluate models directly — it evaluates *pickles*. The extraction stage distills a checkpoint into a plain Python dictionary of per-gene vectors, and every downstream probe, sweep, and metric consumes exactly that dictionary. This page specifies that serialization contract precisely: the shape of the data, the semantics of its keys, how the producer guarantees it, how the consumers interpret it, and what happens at the edges (missing genes, missing cell lines). If you want to benchmark your own gene embedding model against EMBER — or against scGPT, Geneformer, and the other shipped baselines — this page is the interface definition you must satisfy. The evaluation protocol itself (splits, sweeps, metrics) is covered in [Benchmark Task Design and Splits](12-benchmark-task-design-and-splits).

Sources: [extract_embeddings.py](/extract_embeddings.py#L1-L11), [README.md](/README.md#L105-L116)

## Why a Serialization Contract Exists

The contract exists to decouple two stages with very different resource profiles. Extraction is a GPU-heavy transformer forward pass over thousands of control cells; evaluation trains small MLP probes with hyperparameter sweeps and is fast enough to run on CPU ([README.md](/README.md#L20-L22)). Freezing the exchange point as a pickle means evaluation never touches model weights, tokenizers, or PyTorch inference graphs — it only reads `(gene → vector)` mappings. This is what makes the benchmark *model-agnostic*: any method that can emit one gene vector per symbol, whether it is EMBER, a context-free static embedding, or an external foundation model, can be scored by the identical protocol ([README.md](/README.md#L146-L154)). The released baseline embeddings from the paper are distributed in exactly this format under `gene_embeddings/{ember,baselines}/*.pkl`, so a custom model's pickle is compared side-by-side with `ember_base_lincs` and `scgpt_pan_cancer_lincs` using the same configs, the same folds, and the same test sets.

```mermaid
flowchart LR
    subgraph P["Producer — extract_embeddings.py"]
        CKPT["checkpoint .pt<br/>gene_to_idx + data_config"]:::src
        H5AD["control-cell h5ad<br/>raw counts in .X"]:::src
        TOK["tokenise exactly as pretraining<br/>mask_ratio = 0"]
        AVG["average per (group, gene)<br/>over cells and --n-samples"]
        PKL[("embeddings/*.pkl<br/>{group: {gene: float32[D]}}")]
        CKPT --> TOK
        H5AD --> TOK --> AVG --> PKL
    end
    subgraph C["Consumers — evaluate.py"]
        PAIRS["evaluator: pairs<br/>ember.eval.run_pairs"]
        DRUG["evaluator: drug<br/>ember.eval.run_drug"]
        CSV["*_summary.csv / *_preds.csv"]
        PAIRS --> CSV
        DRUG --> CSV
    end
    PKL --> PAIRS
    PKL --> DRUG
    classDef src fill:#f4f4ff,stroke:#888;
```

Sources: [extract_embeddings.py](/extract_embeddings.py#L1-L11), [README.md](/README.md#L146-L154), [evaluate.py](/evaluate.py#L24-L39)

## The Contract Specification

The canonical statement of the contract is in the extractor's docstring and docstring of the drug evaluator: a pickle holding `embeds[group][gene_symbol] -> np.float32[embed_dim]` for a **nested** (contextual, cell-line-specific) pickle, with a **flat** `{gene_symbol: vector}` dict accepted as a degenerate case where every cell line shares one embedding set ([extract_embeddings.py](/extract_embeddings.py#L10-L11), [run_drug.py](/ember/eval/run_drug.py#L27-L30)). Three properties of the spec matter most in practice, summarized below.

| Contract field | Requirement | Where it is enforced / assumed |
|---|---|---|
| Top-level keys | Group labels: cell-line identifiers expected by the task (see table below) | Looked up via `embeds[cell_type][gene]` in pairs; `embeds.get(ct, {})` in drug tasks |
| Inner keys | HGNC-style gene symbols as strings, matching the task's gene columns and `drug_lookup.csv` targets | Set-membership tests in `filter_missing_rows` / `load_drug_targets` |
| Values | 1-D numeric vectors, all the same length `D`, float32 in practice | `np.stack(..., dtype=np.float32)` in pairs; float32 gene tables in drug tasks |
| Container | Plain `dict` (pickled with `pickle.dump`), nested or flat | Duck-typed by `is_nested_embeds`: first value being a `dict` ⇒ nested |
| Embedding dim `D` | The producer's model `embed_dim` (128 for the released `ember_base`); inferred by consumers from the first vector | `len(next(iter(...)))` in `run_drug.py` |

| Task family | Expected group keys (`cell_line_key`) |
|---|---|
| `pert-response-*` (pairs) | `HepG2`, `Jurkat`, `K562`, `RPE1` |
| `genetic-interaction` (pairs) | `HAP1` |
| `lincs-unseen-drugs` (drug) | DepMap ACH id (`ACH-…`), taken from the split's `ct_label` |
| `tahoe-unseen-drugs` (drug) | Cellosaurus CVCL id (`CVCL_…`) |

Sources: [extract_embeddings.py](/extract_embeddings.py#L10-L11), [ember/eval/pairs.py](/ember/eval/pairs.py#L45-L48), [ember/eval/run_pairs.py](/ember/eval/run_pairs.py#L79-L91), [ember/eval/run_drug.py](/ember/eval/run_drug.py#L27-L30), [ember/eval/drug_lfc.py](/ember/eval/drug_lfc.py#L218-L228), [README.md](/README.md#L118-L125)

## Producer Side: How `extract_embeddings.py` Guarantees the Contract

The producer is deliberately strict because everything downstream inherits its decisions. Loading starts from `load_checkpoint`, which returns the model in eval mode plus two artifacts the contract depends on: `gene_to_idx` (the vocabulary that defines which genes *can* appear in the pickle) and `data_cfg` (the `data` section the model was trained with — `context_length`, `zero_genes`, `prioritize_high_expr`, `log1p`), recovered from the checkpoint itself or from a `config.yaml` sitting beside it ([ember/checkpoint.py](/ember/checkpoint.py#L72-L110)). For each input h5ad, gene symbols come from `--gene-col` or `var_names` (made unique), cell grouping comes from either an `obs` column (`--group-col`, values stringified) or one constant label per file (`--group-const`) ([extract_embeddings.py](/extract_embeddings.py#L153-L163)). Before tokenization, genes absent from the model vocabulary are **dropped** — they will simply never appear as inner keys in the pickle ([extract_embeddings.py](/extract_embeddings.py#L72-L76)).

The numeric guarantee comes from the accumulation loop. Every cell is tokenized exactly as during pretraining — same `context_length` and `zero_genes` slotting, CP10K + log1p normalization, but with `mask_ratio=0.0` — via `SCataset` instantiated directly from `data_cfg`, once per independent context sampling (`--n-samples`, seeded `42 + sample_idx`) ([extract_embeddings.py](/extract_embeddings.py#L86-L97), [ember/data.py](/ember/data.py#L35-L36), [ember/data.py](/ember/data.py#L107-L113)). The model's `embeddings` output — the per-gene vectors after the final LayerNorm, shape `(B, N, embed_dim)` ([ember/model.py](/ember/model.py#L201-L256)) — is cast to float64 and accumulated per `(group, adata-column)` with `np.add.at` into float64 sums and integer counts ([extract_embeddings.py](/extract_embeddings.py#L56-L64)). After all files and samples are processed, the final averaging `sum / count` is cast to `np.float32` per gene, and the whole dict is `pickle.dump`ed ([extract_embeddings.py](/extract_embeddings.py#L170-L177)). Each stored vector is therefore the **mean contextual embedding of one gene across all cells of a group and all context samplings** — not any single cell's representation. Two producer-side safeguards complete the contract: a housekeeping/mitochondrial-gene alignment check runs on every input h5ad and hard-fails if the gene axis looks scrambled (bypassable only with `--skip-alignment-check`), and `--random-init` allows extracting a randomly-initialized baseline through the identical path ([ember/alignment.py](/ember/alignment.py#L30-L45), [ember/alignment.py](/ember/alignment.py#L75-L84), [extract_embeddings.py](/extract_embeddings.py#L127-L128)).

Sources: [ember/checkpoint.py](/ember/checkpoint.py#L72-L110), [extract_embeddings.py](/extract_embeddings.py#L43-L110), [extract_embeddings.py](/extract_embeddings.py#L145-L183), [ember/data.py](/ember/data.py#L107-L113), [ember/model.py](/ember/model.py#L217-L256), [ember/alignment.py](/ember/alignment.py#L30-L84)

## Consumer Side: How the Evaluators Read the Pickle

Both evaluators resolve the pickle path the same way: an explicit `embed_path=/abs/path.pkl` override, or the conventional `embeddings/<embed_name>.pkl` derived from the `embed_name` config key ([ember/eval/run_pairs.py](/ember/eval/run_pairs.py#L52), [README.md](/README.md#L111-L113)). Loading is a bare `pickle.load` — no schema validation, no versioning ([ember/eval/run_pairs.py](/ember/eval/run_pairs.py#L38-L40)). Structure detection is duck-typed: `is_nested_embeds` peeks at the first value and returns `True` if it is a `dict`, so `{cell_line: {gene: vec}}` and `{gene: vec}` are both valid, and nothing else is ([ember/eval/pairs.py](/ember/eval/pairs.py#L45-L48), [ember/eval/run_drug.py](/ember/eval/run_drug.py#L63-L64)).

From there the two consumers index the contract differently. The gene-pair evaluator computes the union of all gene keys across cell lines, filters each task-dataframe row against the gene keys available to it (per cell line when nested), and builds the probe input by stacking the two gene vectors into an `(N, 2, D)` float32 array via `get_embedding`, which resolves `embeds[cell_type][gene]` or `embeds[gene]` ([ember/eval/pairs.py](/ember/eval/pairs.py#L51-L90), [ember/eval/run_pairs.py](/ember/eval/run_pairs.py#L79-L91)). The drug evaluator infers `embed_dim` from the length of the first vector it encounters, intersects the gene keys with drug target annotations to decide which drugs are usable, and materializes a full `(n_atlas_genes, D)` float32 gene table per cell line — missing genes become zero rows, and drug target tensors are zero-padded with a mask ([ember/eval/run_drug.py](/ember/eval/run_drug.py#L162-L177), [ember/eval/drug_lfc.py](/ember/eval/drug_lfc.py#L181-L228)). This is why the contract requires *uniform vector length* and *string symbol keys*: consumers never re-check either, they just index and stack.

Sources: [ember/eval/run_pairs.py](/ember/eval/run_pairs.py#L38-L91), [ember/eval/pairs.py](/ember/eval/pairs.py#L45-L96), [ember/eval/run_drug.py](/ember/eval/run_drug.py#L63-L177), [ember/eval/drug_lfc.py](/ember/eval/drug_lfc.py#L158-L228)

## Coverage Semantics: Missing Genes, Missing Cell Lines, and Imputation

The contract is *tolerant of partial coverage* — by design, so that every embedding is scored on an identical test set rather than silently shrinking it. What happens to a missing key differs per evaluator, and understanding this table is essential when comparing models with different vocabulary coverage.

| Missing item | `evaluator: pairs` behavior | `evaluator: drug` behavior |
|---|---|---|
| Gene missing from embedding | Train/val rows filtered out; **test rows are kept** and scored at the training base rate (predictions flagged `source=imputed`) so all models face the same test set | Gene contributes a zero row to the gene table; a drug is **dropped entirely** if it has no embedded targets or more than half of its targets missing ([drug_lfc.py](/ember/eval/drug_lfc.py#L158-L178)) |
| Cell line missing (nested) | `per_ct_genes` lacks the entry → all rows of that cell line are filtered/imputed | `embeds.get(ct, {})` returns an empty layer → every gene is "missing" → all its cells are filtered or drugs dropped |
| Vector length mismatch | Not checked upfront; surfaces later as an `np.stack` failure | Not checked; surfaces when the first `tbl[gi] = v` assignment hits a shape error |

The critical asymmetry: a *missing gene* is handled gracefully, but a *misnamed group key* is not an error — it silently produces an empty or near-empty layer and degraded scores. This is the single most common failure mode when adapting a custom model's output into the contract.

Sources: [ember/eval/run_pairs.py](/ember/eval/run_pairs.py#L144-L172), [ember/eval/pairs.py](/ember/eval/pairs.py#L58-L77), [ember/eval/run_drug.py](/ember/eval/run_drug.py#L132-L177), [ember/eval/drug_lfc.py](/ember/eval/drug_lfc.py#L158-L178), [ember/eval/drug_lfc.py](/ember/eval/drug_lfc.py#L218-L228), [README.md](/README.md#L146-L154)

> [!TIP]
> The nested-vs-flat decision is made by inspecting only the *first* value of the dict (`isinstance(next(iter(embeds.values())), dict)`). If your "flat" pickle's first value happens to be a dict, or your nested pickle's first cell line maps to something non-dict, detection inverts and every downstream lookup misses. Always build the top level and inner level with the same types throughout the entire dict.

## Writing a Pickle for Your Own Model

To plug a custom embedding model into the benchmark, you need only produce a pickle that satisfies the spec for the tasks you target. The recipe mirrors what `run_extract_all.sh` does for EMBER: pick the group keys the task expects, embed that cell line's own control cells, average per gene, cast to float32, dump ([scripts/run_extract_all.sh](/scripts/run_extract_all.sh#L14-L36)). Note that the contract's *semantics* (not just syntax) presume contextual models: each nested layer should be built from that cell line's control cells, because the drug evaluator explicitly documents that embeddings "come from embeddings built on that cell line's control cells" ([ember/eval/run_drug.py](/ember/eval/run_drug.py#L6-L7)). A context-free model may legitimately use the flat form — the same vector serves every cell line.

```python
import pickle
import numpy as np

# D = your model's embedding dim (e.g. 128 to match ember_base;
# any D works — consumers infer it from the first vector)
embeds = {
    "K562":  {"BRCA1": np.zeros(128, dtype=np.float32), "TP53": np.zeros(128, dtype=np.float32), "...": ...},
    "Jurkat": {"BRCA1": np.zeros(128, dtype=np.float32), "TP53": np.zeros(128, dtype=np.float32), "...": ...},
    # keys must match the task's expected cell-line labels exactly
}
with open("embeddings/my_model_pert_response.pkl", "wb") as f:
    pickle.dump(embeds, f)
```

Then evaluate it exactly like an Ember pickle — by conventional name or absolute path:

```bash
python evaluate.py --config-name pert_response_unseen_pert cell_line=k562 embed_name=my_model_pert_response
python evaluate.py --config-name genetic_interaction embed_path=/abs/path/my_model_gi.pkl embed_name=my_model_gi
```

Before launching a full sweep, validate the pickle against the checklist below — all five checks are pure dictionary introspection and take seconds. The self-verification mirrors the prints the producer itself emits after saving (gene counts per group and embedding dim, via `embeds[group][gene]` access) ([extract_embeddings.py](/extract_embeddings.py#L179-L183)).

```python
embeds = pickle.load(open("embeddings/my_model_pert_response.pkl", "rb"))
assert isinstance(next(iter(embeds.values())), dict), "expected nested {group: {gene: vec}}"
assert set(embeds) == {"HepG2", "Jurkat", "K562", "RPE1"}, f"bad group keys: {sorted(embeds)}"
dims = {len(v) for d in embeds.values() for v in d.values()}
assert dims == {128}, f"ragged vector dims: {dims}"          # uniform length
assert all(isinstance(g, str) for d in embeds.values() for g in d)
```

| Checklist item | Why it matters | Consumer that would otherwise fail/degrade |
|---|---|---|
| Group keys match task's expected labels exactly (`HepG2`/`Jurkat`/`K562`/`RPE1`, `HAP1`, `ACH-…`, `CVCL_…`) | Wrong key ⇒ silently empty layer, not an exception | Both evaluators |
| Uniform vector length across all values | `embed_dim` inferred from the first vector; ragged dims break stacking | `np.stack` in pairs; gene-table fill in drug |
| Gene symbols are strings matching task CSV columns / `drug_lookup.csv` targets | Set-membership filtering and dict lookups | `filter_missing_rows`, `load_drug_targets` |
| float32, 1-D arrays | Probe input is `np.float32`; drug tables are `float32` | `prepare_data`, `_build_gene_table` |
| Coverage documented (which genes, which lines) | Missing genes are imputed at base rate — score gaps are silent, not errors | Both evaluators |

Sources: [scripts/run_extract_all.sh](/scripts/run_extract_all.sh#L14-L36), [extract_embeddings.py](/extract_embeddings.py#L170-L183), [ember/eval/run_pairs.py](/ember/eval/run_pairs.py#L52-L91), [README.md](/README.md#L146-L154), [ember/eval/drug_lfc.py](/ember/eval/drug_lfc.py#L158-L178)

> [!TIP]
> One EMBER-specific property to keep in mind when interpreting your own model's results the same way: because a single vector must encode gene identity, function, and cellular state simultaneously, cosine similarity of the same gene across cell types is typically high (0.92–0.98) — this is expected for contextual embeddings, not a bug in the extraction pipeline ([README.md](/README.md#L162-L165)).

## Where the Contract Ends and the Protocol Begins

The pickle contract fixes *what* is exchanged; it deliberately says nothing about *how* scores are produced. Splits, fold-wise hyperparameter sweeps, validation-based selection, missing-gene imputation rates, and output CSV schemas are properties of the evaluation framework and identical for every pickle — that uniformity is the whole point of the interface ([README.md](/README.md#L146-L154)). To go deeper on either side of the interface: the producer's tokenization details are covered in [Extracting Contextual Gene Embeddings](4-extracting-contextual-gene-embeddings) and [Gene Tokenization and Context Construction](6-gene-tokenization-and-context-construction); the alignment check that guards the producer's inputs is detailed in [Alignment Checks and Data Validation](17-alignment-checks-and-data-validation); and the two consumer families are documented in [Gene-Pair MLP Probes](13-gene-pair-mlp-probes) and [Drug Response DeepSet Regression](14-drug-response-deepset-regression). For how external models slot into the same contract, see [Comparison with scGPT and Geneformer](18-comparison-with-scgpt-and-geneformer).
