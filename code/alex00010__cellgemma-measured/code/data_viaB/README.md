# "Route B" data

What was downloaded in December 2026 to cross the gold standard against the literature and against
real expression. Sources and licences:

| file | where it comes from | licence |
|---|---|---|
| `hpa_ranks.json` | Human Protein Atlas, `rna_celline.tsv` | CC BY-SA 3.0. **Not in the repo**: regenerate it (see below) |
| `citations_by_symbol.json`, `esummary_all.json`, `aids.txt` | NCBI (PubMed, PubChem) via E-utilities | public domain |
| `expression_assays.json`, `geo_cytokines_candidates.json` | GEO (NCBI) | public domain |
| `detection_frequency_11runs.json`, `gold_standard_genes.json` | computed here, from our runs and from public-domain data | MIT, like the rest of the repo |
| `crosscheck_viaB.json` | computed here, **but it descends from the HPA ranks** | **CC BY-SA 3.0**, with attribution to the Human Protein Atlas: a work derived from CC BY-SA cannot be relicensed as MIT. Until 7 Dec this table said MIT; corrected |

The assay descriptions in `esummary_all.json` and `expression_assays.json` carry
`[contact removed]` where the deposit held a collaborator's e-mail or phone number: public-domain
records, but not something to republish to measure a model. No script reads those fields.

The HPA is re-downloaded with this, which is what the script actually reads
(`scripts/hpa_ranks.py` opens `hpa/rna_celline.tsv`; until 7 Dec this page named a different HPA
file and the recipe did not run):

    curl -sL -o hpa.zip https://www.proteinatlas.org/download/tsv/rna_celline.tsv.zip
    unzip -o hpa.zip -d hpa/
    .venv/Scripts/python.exe -I scripts/hpa_ranks.py   # writes hpa_ranks.json

And the attribution its licence requires: data from the **Human Protein Atlas**
(<https://www.proteinatlas.org>), CC BY-SA 3.0.
