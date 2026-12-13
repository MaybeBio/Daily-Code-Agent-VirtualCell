# Changelog

## v0.2.0 - 2026-12-06

Correctness release: fixes from a full review of the package. Results change for the batch
pipeline and for small or uneven queries.

Fixed

- Batch pipeline (`texmap run` / `integrate`) now places and labels query cells with the same
  axis-space kNN engine as the web explorer. It previously used a separate nearest-point rule on
  unrelated coordinates and gave wrong labels (6/17 correct on the demo query, now 17/17).
- Queries are scored on the reference scale. A reference stores its gene means/sds and axis
  ranges in `reference_scaling.json`; a cell now gets the same axes and label whether it is
  projected alone or with other cells. References without the file fall back to the old
  within-query scaling and say so in the result.
- Cells with no marker-gene signal are labelled `unassigned` with confidence 0 instead of a
  confident state; results carry `scaling`, `n_marker_genes` and `warnings`.
- scATAC and bulk RNA are projected onto the reference atlas (they were anchored to query cells
  and inherited their labels). Output column `matched_scRNA_cell` is now `matched_reference_cell`.
- Only the implemented engine (`texmap_axis`) is the default integration method. scVI, scANVI,
  scGPT, Harmony and Seurat are marked as planned; requesting one runs the axis engine and the
  result reports `method_used: texmap_axis`. Unknown methods and query modes are errors.
- `build-reference` reads `.h5ad` labels from `obs`, uses `layers["counts"]` and `obsm["X_umap"]`
  when present, no longer densifies the matrix, and stops when a named label column is missing.
- The config written by `build-reference` no longer points `input.counts` at the embedding
  (`texmap run` crashed on it); `input.counts` is optional and serve-only configs are valid.
- The built-in YAML parser strips inline comments.
- `input.gene_column` reads genes-as-rows tables (it could only raise).
- `analysis.n_neighbors` is the k of the projection (default 8, the value that was hard-coded).
  `analysis.n_pcs` and `analysis.random_state` were never used; they are ignored with a warning.
- The server returns 400 for an unknown method, query mode or clinical predictor, and for an
  upload that is evidently genes-as-rows (send `X-Orientation: genes_as_rows` to accept it).
- CLI: a missing file, bad input or a stage run out of order prints one line and exits 2.
- Pipeline stages honour `input.format`; pathway scores use all genes, not only the HVGs.
- Negative input values are rejected instead of being log-transformed.

Changed

- One version number (`texmap/_version.py`), read by `pyproject.toml`.
- The `analysis` extra lists only what the code uses (pyyaml, anndata); empty extras removed.
- Offline CELLxGENE entries are flagged `example: true, verified: false` and carry no cell counts.
- Documentation no longer describes the co-expression network as GENIE3/SCENIC-style, the
  ChromatinFixation axis as ATAC-refined, or the synthetic demo figures as integration evidence.
- Added `examples/lcmv_atlas`, a real 10,000-cell mouse CD8 T-cell reference.

## v0.1.0 - 2026-06-08

Initial release of TexMap.

- Interactive CD8 T-cell exhaustion atlas explorer.
- Continuous Tex axes for exhaustion, stemness, terminality, cytotoxicity, proliferation, and chromatin fixation.
- Demo atlas generation and projection workflow.
- Regulatory-network, clinical benchmark, multiomic, cross-species, CELLxGENE, TexAPI, and TexAgent modules.
- Documentation, tutorials, quick start guide, and example integration figures.
