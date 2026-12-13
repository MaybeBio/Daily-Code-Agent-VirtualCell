# cellgemma-dtp-benchmark

In silico audit of `google/cellgemma-e4b` for cross-field cancer persister pre-sensitization (A549, 21 compounds, 108 inference runs): OOD generalization limits, SMILES-only name-blinding, and trimetazidine profiling.

- Site: https://mohamedhossammohamed.github.io/cellgemma-dtp-benchmark/
- Author: Mohamed Hossam Zahran, ORCID [0009-0008-2561-8858](https://orcid.org/0009-0008-2561-8858)
- Archive: Zenodo DOI 10.5281/zenodo.25075424 (v1.0.0)
- Code: Apache-2.0 (`LICENSE`). Data, figures, report: CC BY 4.0 (`DATA_LICENSE`).

## Layout
`code/` experiment + analysis scripts, `data/` CSVs and raw JSONL checkpoints, `docs/` GitHub Pages site.

## Rebuild
```
python3 code/polish_artifacts.py   # merges checkpoints, gene audit, figures
python3 code/build_site.py         # regenerates docs/*.html from data/
```
Scope: in silico only; mRNA shifts do not establish protein change or viability effects.
