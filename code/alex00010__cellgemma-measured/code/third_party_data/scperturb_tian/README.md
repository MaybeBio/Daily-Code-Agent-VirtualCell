# scPerturb — perturbed neurons and the Norman screen

From **scPerturb** (Peidli et al.), Zenodo record `13350497`, **CC BY 4.0**.

    curl -sL -o TianKampmann2021_CRISPRi.h5ad \
      https://zenodo.org/api/records/13350497/files/TianKampmann2021_CRISPRi.h5ad/content
    curl -sL -o NormanWeissman2019_filtered.h5ad \
      https://zenodo.org/api/records/13350497/files/NormanWeissman2019_filtered.h5ad/content

| file | what it is used for |
|---|---|
| `TianKampmann2021_CRISPRi.h5ad` | 289 CRISPRi perturbations in iPSC-derived neurons: real neurons to check the brain decoder against (`findings/brain-decoder.md`) |
| `NormanWeissman2019_filtered.h5ad` | the Norman K562 screen, used to rebuild `mean_delta_global` from public data and to build the activation control's vector |

They are large. `scripts/brain_decoder.py --inspect <file>` prints what is inside one without
loading it whole:

    python -I scripts/brain_decoder.py --inspect TianKampmann2021_CRISPRi.h5ad

Read with `anndata`/`h5py` as data. Nothing in them is executed.
