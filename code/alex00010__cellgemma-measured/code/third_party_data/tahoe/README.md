# Tahoe-100M drug metadata

`drug_metadata.parquet` from [`tahoebio/Tahoe-100M`](https://huggingface.co/datasets/tahoebio/Tahoe-100M)
on Hugging Face, **CC0 1.0**, path `metadata/drug_metadata.parquet`, repository revision
`349e2a55f5538a3e73b32a06c6bdd8e9e87011e8`. sha256 (16) `7a04c7a6611e74c9`, 40,475 bytes.

    curl -sL -o drug_metadata.parquet \
      https://huggingface.co/datasets/tahoebio/Tahoe-100M/resolve/main/metadata/drug_metadata.parquet

379 drugs with `pubchem_cid`, `canonical_smiles`, target, mechanism and whether they are approved.
This is **the perturbation set the drug side of the model was trained on**, which is why
`scripts/control_were_in_tahoe.py` needs it: to ask whether a compound was in training.

Read as a file with `pyarrow`. Nothing in it is executed.
