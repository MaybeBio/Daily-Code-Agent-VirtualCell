"""Coverage audit: for every model x analysis family, check that the evaluated result files exist on disk
and count them. Writes results/report/coverage_audit.csv and prints a model x analysis matrix.
    PYTHONPATH=src python scripts/19_audit_matrix.py
"""
import glob

import pandas as pd

R = "results"
M = dict(scGPT="scgpt", Geneformer="geneformer", TranscriptFormer="transcriptformer", UCE="uce")
TAG = dict(scgpt="", geneformer="", transcriptformer="_native", uce="")


def n(pattern):
    return len(glob.glob(pattern))


rows = []
for name, m in M.items():
    ev = f"{R}/eval/tcell_{m}"
    t = TAG[m]
    checks = {
        "Tier 1: headline steering (layers)": n(f"{ev}/L*_token{t}_tier1_selected.parquet") or n(f"{ev}/L*_token_tier1_selected.parquet"),
        "Tier 2: per-feature association vs control (layers)": n(f"{ev}/L*_token{t}_tier2_selected.parquet") + (n(f"{ev}/L*_token_tier2_selected.parquet") if t else 0),
        "Tier 3: SAE clamping (layers)": n(f"{ev}/L*_token{t}_tier3_selected.parquet") + (n(f"{ev}/L*_token_tier3_selected.parquet") if t else 0),
        "Tier 4: projection clamp (layers)": n(f"{ev}/L*_token{t}_tier4_selected.parquet") + (n(f"{ev}/L*_token_tier4_selected.parquet") if t else 0),
        "Native expression readout validated": n(f"{R}/report/*{'uce_decoder' if m == 'uce' else ('tf_readout' if m == 'transcriptformer' else ('geneformer_native' if m == 'geneformer' else 'tcell_scgpt_tier1_by_layer'))}*"),
        "Program-linked features (summary files)": n(f"{R}/report/tcell_{m}*program_features_summary.csv"),
        "SAE architectures (of 5: TopK + BTK, L1, JR, GATED dict runs)": 1 + sum(n(f"{R}/dicts/tcell_{m}_sae{a}") for a in ("BTK", "L1", "JR", "GATED")),
        "CRISPR validation (Schmidt; layers)": n(f"{R}/report/tcell_{m}*_L*_schmidt_perturbseq.csv"),
        "ChIP-seq annotation + steering check": n(f"{R}/chipseq/tcell_{m}") if m != "scgpt" else n(f"{R}/chipseq/steer_vs_measured.csv"),
        "Katko T-cell multiome": n(f"{R}/multiome/tcell_{m}_L*") if m != "scgpt" else n(f"{R}/multiome/L7"),
        "10x PBMC multiome": n(f"{R}/multiome/pbmc10x_tcell_{m}_L*"),
        "Diverse cell types: PBMC interferon (layers)": n(f"{R}/eval/pbmc_{m}/L*_token_tier1_selected.parquet"),
        "Transfer to Szabo 2019 (subsets)": n(f"{R}/eval/tcell_indep_{m}/L*_token_*_tier1_selected.parquet"),
        "Transfer to Soskic 2022 (timepoints)": n(f"{R}/eval/tcell_soskic_{m}/L*_token_*_tier1_selected.parquet"),
        "106-donor replication (layers)": n(f"{R}/eval/soskic5d_{m}/L*_token_tier1_selected.parquet"),
        "106-donor donor-level bootstrap": n(f"{R}/report/soskic5d_{m}_tier*_bootstrap_bydonor.csv"),
        "Atlas-trained dictionaries (scBaseCount; evaluated runs)": n(f"{ev}/L*_token_atlas*_tier1_selected.parquet"),
        "Cell-level dictionaries (layers)": n(f"{ev}/L*_cell_tier1_selected.parquet"),
        "Random-init control (feature tables)": n(f"{R}/dicts/tcell_{m}_rand/L*_token/sae_s0.features.parquet"),
        "Cell-level bootstrap of tier 1": n(f"{R}/report/tcell_{m}_tier1_bootstrap.csv"),
    }
    rows += [dict(model=name, analysis=k, n_files=v, present=bool(v)) for k, v in checks.items()]
d = pd.DataFrame(rows)
d.to_csv(f"{R}/report/coverage_audit.csv", index=False)
pd.set_option("display.width", 220)
order = list(dict.fromkeys(d["analysis"]))
print(d.pivot(index="analysis", columns="model", values="n_files").reindex(order)[list(M)].to_string())
print("\nmissing:", d[~d.present][["model", "analysis"]].values.tolist())
