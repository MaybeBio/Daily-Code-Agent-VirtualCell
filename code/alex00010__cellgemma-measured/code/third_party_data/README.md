# Other people's data

Nothing in this folder is ours and **nothing in it is published here**: each subfolder has its own
page with where the files come from, their licence and the command that downloads them. Download
them yourself before running the commands in the root `README.md` that take a path inside here.

**None of it is ever executed.** The files are passed to our scripts as a path argument; no
interpreter is run from inside these folders and nothing in them is imported.

| folder | what goes in it | whose | licence |
|---|---|---|---|
| [`zhaojie-bench/`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/third_party_data/zhaojie-bench/README.md) | the 20-pair literature gold standard | Chai and Karniadakis, `ZhaojieC/cellgemma-bench` | Apache 2.0 |
| [`reactome/`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/third_party_data/reactome/README.md) | human pathways: genes, hierarchy and names | Reactome | CC BY 4.0 |
| [`tahoe/`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/third_party_data/tahoe/README.md) | metadata for 379 drugs, with SMILES | Tahoe-100M | CC0 1.0 |
| [`scperturb_tian/`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/third_party_data/scperturb_tian/README.md) | perturbed neurons and the Norman screen | scPerturb (Peidli et al.) | CC BY 4.0 |
| [`hf-space/`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/third_party_data/hf-space/README.md) | the hosted demo's inference code | Google | Apache 2.0 |

The weights themselves (`google/cellgemma-e4b`) are not here either, for size: the download command
is at the end of `HISTORY.md`.
