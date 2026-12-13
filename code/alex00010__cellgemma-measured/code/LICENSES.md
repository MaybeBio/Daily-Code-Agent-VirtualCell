# What belongs to whom

This repo mixes our own work with other people's. Here is each, separately.

## Ours

The scripts, the findings, the preregistrations and the measurements in this repo are by Alex
([@alex00010](https://github.com/alex00010)), 2026.

- **The scripts and the notebooks**: MIT licence, in [`LICENSE`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/LICENSE).
- **The findings, the preregistrations and the prose** (`findings/`, `preregistrations/`,
  `README.md`, `RESEARCH-LINE.md`, `HISTORY.md`): CC BY 4.0. Use them, citing where they come from.

## Other people's, which this repo does NOT redistribute

You download it with the instructions in the `README.md` of its folder, and the scripts receive it
**as an argument**, with nothing inside it ever executed.

**The exception, stated where you can see it:** `data_viaB/` does hold third-party data, and it is
public domain (NCBI: PubMed, PubChem, GEO), with its provenance table in
[`data_viaB/README.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/data_viaB/README.md). The only piece that was not public domain — the
**Human Protein Atlas** dump, CC BY-SA 3.0 — **was taken out of the repo on 7 Dec** so as not to
mix share-alike with the MIT and CC BY here: it is regenerated with the `curl` and the script in
that folder. Until that day the repo carried it inside and this page said it did not: corrected.

| what | whose | licence |
|---|---|---|
| `google/cellgemma-e4b`, revision `6212145e` (weights and decoders) | Google DeepMind | **Apache 2.0** (`license_link: ai.google.dev/gemma/apache_2`, checked in its own `README.md`). Out of the repo for size, 15 GB, not for licensing |
| The 20-pair gold standard | Chai and Karniadakis, `ZhaojieC/cellgemma-bench` | Apache 2.0 |
| The pathways and their relations | Reactome | CC BY 4.0 |
| The drug metadata (377 SMILES) | Tahoe-100M | CC0 |
| The perturbed-neuron h5ad | scPerturb (Tian et al.) | theirs |
| The ATXN2 and SOD1 assays | PubChem (NCBI) | public domain |
| The expression series | GEO (NCBI) | public domain |
| The CellGemma paper | Wang, Mahmoudieh et al., 2026 | its authors'; cited, not copied |

## What is claimed about the model

The measurements in this repo are **about** `google/cellgemma-e4b`; they are not a Google product
and not endorsed by Google. Several of them contradict what was being said about the model, and one
of those (the "sign bug") was measured and dismissed as an artefact: what each one says is in its
own finding, with the script that reproduces it and the positive control beside it.
