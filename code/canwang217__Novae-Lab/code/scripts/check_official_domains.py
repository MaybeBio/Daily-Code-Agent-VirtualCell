#!/usr/bin/env python3
"""Check stability of the actual official hierarchical domain-assignment head.

Uses cached encoder outputs. The baseline hierarchy level is selected once on
the full ROI and held fixed thereafter; no encoder inference is repeated.
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def analyze(out: Path, model=None):
    for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
        os.environ.setdefault(key, "2")
    import anndata
    import numpy as np
    import pandas as pd
    import torch
    import novae
    from sklearn.metrics import adjusted_rand_score
    from threadpoolctl import threadpool_limits

    threadpool_limits(limits=2)
    torch.set_num_threads(2)
    config = json.loads((out / "config.json").read_text())
    if model is None:
        model = novae.Novae.from_pretrained(str(ROOT / "data" / "official" / "novae-brain-0"))
    model.eval()
    model.mode.zero_shot = False
    full = anndata.read_h5ad(out / "roi_full_panel_output.h5ad")
    core = full.obs["evaluation_core"].to_numpy()
    leaf_indices = novae.utils.unique_leaves_indices([full])
    fixed_level = int(model.swav_head.find_level(leaf_indices, config["n_domains"]))
    baseline = np.load(out / "reference_models.npz")["novae_full"]

    @torch.no_grad()
    def labels_for(values):
        projections = model.swav_head.projection(torch.tensor(values, dtype=torch.float32))
        leaves = projections.argmax(dim=1).numpy()
        temporary = anndata.AnnData(obs=pd.DataFrame({"novae_leaves": [f"D{i}" for i in leaves]}, index=[str(i) for i in range(len(leaves))]))
        key = model.assign_domains(temporary, level=fixed_level, key_added="fixed_official_domains")
        return temporary.obs[key].astype(str).to_numpy(dtype=str), leaves

    labels0, leaves0 = labels_for(baseline)
    saved_labels = full.obs["official_pretrained_domains"].astype(str).to_numpy(dtype=str)[core]
    if not np.array_equal(labels0, saved_labels):
        raise AssertionError("Cached-output official hierarchy did not reproduce the original full-panel domains.")

    rows = []
    saved = {"baseline_domains": labels0, "baseline_leaves": leaves0, "xy": np.asarray(full.obsm["spatial"])[core]}
    for path in sorted(out.glob("seed_*_retain_*.npz")):
        _, seed, _, retention = path.stem.split("_")
        seed, retention = int(seed), float(retention)
        labels, leaves = labels_for(np.load(path)["novae_latent"])
        row = {"retention": retention, "panel_seed": seed, "fixed_hierarchy_level": fixed_level,
               "n_baseline_domains_core": len(np.unique(labels0)), "n_perturbed_domains_core": len(np.unique(labels)),
               "ari_vs_full_panel": adjusted_rand_score(labels0, labels),
               "label_agreement_vs_full_panel": np.mean(labels == labels0),
               "prototype_agreement_vs_full_panel": np.mean(leaves == leaves0)}
        rows.append(row)
        saved[f"seed{seed}_retain{retention:g}_domains"] = labels
    frame = pd.DataFrame(rows)
    frame.to_csv(out / "official_hierarchy_stability.csv", index=False)
    summary = frame.groupby("retention").agg(ari_mean=("ari_vs_full_panel", "mean"), ari_sd=("ari_vs_full_panel", "std"), agreement_mean=("label_agreement_vs_full_panel", "mean"), agreement_sd=("label_agreement_vs_full_panel", "std"), prototype_agreement_mean=("prototype_agreement_vs_full_panel", "mean"), domains_mean=("n_perturbed_domains_core", "mean")).reset_index()
    summary.to_csv(out / "official_hierarchy_summary.csv", index=False)
    np.savez_compressed(out / "official_hierarchy_labels.npz", **saved)
    (out / "official_hierarchy_protocol.json").write_text(json.dumps({
        "status": "completed", "analysis_type": "Exploratory actual-official-head diagnostic using cached embeddings",
        "fixed_hierarchy_level": fixed_level, "baseline_domains_full_roi": int(full.obs["official_pretrained_domains"].nunique()),
        "baseline_domains_core": len(np.unique(labels0)), "full_panel_output_reproduced_exactly": True,
        "hierarchy_rule": "Official find_level over baseline full-ROI leaves, chosen once for eight observed domains; same hierarchy level for all reduced panels",
        "no_new_encoder_inference": True, "no_retraining_or_prototype_updates": True,
        "important": "Reduced panels may occupy more or fewer domains at the same hierarchy level; we do not refit the resolution to force eight each time",
    }, indent=2))
    figure(out, saved, summary, config)
    print("OFFICIAL HIERARCHY", fixed_level, "core domains", len(np.unique(labels0)), flush=True)
    print(summary.to_string(index=False), flush=True)


def figure(out, saved, summary, config):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
    fig, axes = plt.subplots(1, 4, figsize=(13.5, 3.7), constrained_layout=True)
    seed = config["panel_seeds"][0]
    xy = saved["xy"]
    panels = [saved["baseline_domains"]] + [saved[f"seed{seed}_retain{r:g}_domains"] for r in [.75, .5, .25]]
    vocabulary = sorted(set(np.concatenate(panels)))
    color = {name: i for i, name in enumerate(vocabulary)}
    for ax, labels, ratio in zip(axes, panels, [1, .75, .5, .25]):
        ax.scatter(xy[:, 0], xy[:, 1], c=[color[l] for l in labels], cmap="tab20", vmin=0, vmax=19, s=7, linewidths=0)
        agreement = np.mean(labels == panels[0])
        ax.set_title(f"{ratio:.0%} genes | {len(np.unique(labels))} domains\nagreement {agreement:.1%}", fontsize=10)
        ax.set_aspect("equal"); ax.invert_yaxis(); ax.set_xticks([]); ax.set_yticks([])
    fig.suptitle(f"Actual official prototype hierarchy, same level across panels | example seed {seed}\nColors remain fixed across panels; consistency is not biological accuracy", fontsize=11)
    fig.savefig(out / "official_hierarchy_maps.png", dpi=210)
    fig.savefig(out / "official_hierarchy_maps.pdf")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT / "results" / "official")
    args = parser.parse_args()
    analyze(args.out)
