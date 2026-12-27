"""Marker-panel reannotation audit for GSE137299.

The GEO objects do not include final per-cell author labels.  These labels are
therefore rebuilt from published cochlear marker genes in Kolla et al. (2020).
They are high-confidence pseudo-labels for a secondary stress test, not a
replacement for the human author-labelled WP3 evaluation.
"""

from __future__ import annotations

import json
import pathlib

import numpy as np
import pandas as pd
import scipy.sparse as sp
from sklearn.metrics import roc_auc_score


ROOT = pathlib.Path(__file__).resolve().parents[2]
PREPARED = ROOT / "work" / "gse137299" / "prepared"
OUT = ROOT / "work" / "gse137299" / "reannotation"
OUT.mkdir(parents=True, exist_ok=True)

STAGES = ["E14", "E16", "P1", "P7"]

# Primary panels are drawn from the markers discussed and validated in the
# source paper.  Validation panels are deliberately disjoint from primaries.
COARSE = {
    "Hair_cell": [
        "Myo6", "Myo7a", "Pou4f3", "Lhx3", "Barhl1", "Gfi1", "Pvalb",
        "Cib2", "Atoh1", "Tmc1",
    ],
    "Prosensory_or_support": [
        "Sox2", "Cdkn1b", "Prox1", "Fgfr3", "Jag1", "Hey2", "Hes1",
        "Prss23",
    ],
    "Kolliker_organ": ["Otoa", "Calb1", "Fabp7", "Tbx2"],
    "Cochlear_roof": ["Oc90"],
}

HAIR_SUBTYPE = {
    "IHC": ["Fgf8", "Atp2a3", "Cabp2", "Shtn1", "Kcnj13", "Fam19a3", "Slc17a8", "Otof"],
    "OHC": ["Slc26a5", "Ocm", "Calca", "Serpina1c", "Cacng2", "Strip2", "Msln1", "Veph1"],
}

VALIDATION = {
    "Hair_cell": ["Slc26a5", "Ocm", "Slc17a8", "Otof"],
    "Prosensory_or_support": ["Gjb2", "Gjb6", "Bmp4", "Kcnj10"],
    "Kolliker_organ": ["Gjb6", "Clu", "Muc5b"],
    "Cochlear_roof": ["Otoconin90"],
}


def panel_scores(x: sp.csr_matrix, genes, panel, mean, std):
    index = {gene: i for i, gene in enumerate(genes)}
    columns = np.array([index[gene] for gene in panel if gene in index], dtype=int)
    found = [gene for gene in panel if gene in index]
    if not len(columns):
        return np.zeros(x.shape[0], dtype=np.float32), found
    z = x[:, columns].toarray().astype(np.float32)
    z = (z - mean[columns]) / std[columns]
    return np.mean(z, axis=1).astype(np.float32), found


def main():
    annotation_frames = []
    summaries = []
    marker_audits = []
    for stage in STAGES:
        x = sp.load_npz(PREPARED / f"{stage}_counts.npz").tocsr()
        genes = pd.read_csv(PREPARED / f"{stage}_var.csv")["gene"].astype(str).tolist()
        obs = pd.read_csv(PREPARED / f"{stage}_obs.csv")
        mean = np.asarray(x.mean(axis=0)).ravel().astype(np.float32)
        sqmean = np.asarray(x.multiply(x).mean(axis=0)).ravel().astype(np.float32)
        std = np.sqrt(np.maximum(sqmean - mean**2, 1e-8))
        scores = {}
        detected = {}
        for label, panel in COARSE.items():
            score, found = panel_scores(x, genes, panel, mean, std)
            scores[label] = score
            index = {gene: i for i, gene in enumerate(genes)}
            cols = [index[g] for g in found]
            detected[label] = (
                np.asarray((x[:, cols] > 0).sum(axis=1)).ravel() if cols else np.zeros(x.shape[0])
            )
            marker_audits.append(
                {
                    "stage": stage,
                    "axis": "coarse",
                    "label": label,
                    "requested": len(panel),
                    "found": len(found),
                    "missing": ";".join(g for g in panel if g not in index),
                }
            )
        score_matrix = np.column_stack([scores[label] for label in COARSE])
        order = np.argsort(score_matrix, axis=1)
        best_index = order[:, -1]
        second_index = order[:, -2]
        labels_array = np.array(list(COARSE))
        best = np.take_along_axis(score_matrix, best_index[:, None], axis=1).ravel()
        second = np.take_along_axis(score_matrix, second_index[:, None], axis=1).ravel()
        best_detected = np.array(
            [detected[str(labels_array[i])][row] for row, i in enumerate(best_index)]
        )
        margin = best - second
        # Roof is supported by one highly specific published marker, so it uses
        # an absolute detection rule.  Other labels require both separation and
        # at least two detected primary-panel genes.
        roof_high = scores["Cochlear_roof"] > 0.5
        confident = ((margin >= 0.20) & (best >= 0.20) & (best_detected >= 2)) | roof_high
        assigned = np.where(confident, labels_array[best_index], "Unassigned_low_confidence")
        assigned = np.where(
            roof_high & (scores["Cochlear_roof"] == np.max(score_matrix, axis=1)),
            "Cochlear_roof",
            assigned,
        )

        subtype_scores = {}
        for label, panel in HAIR_SUBTYPE.items():
            subtype_scores[label], found = panel_scores(x, genes, panel, mean, std)
            marker_audits.append(
                {
                    "stage": stage,
                    "axis": "hair_subtype",
                    "label": label,
                    "requested": len(panel),
                    "found": len(found),
                    "missing": ";".join(g for g in panel if g not in genes),
                }
            )
        ihc = subtype_scores["IHC"]
        ohc = subtype_scores["OHC"]
        subtype_margin = ihc - ohc
        hair_subtype = np.full(x.shape[0], "Not_applicable", dtype=object)
        is_hair = assigned == "Hair_cell"
        hair_subtype[is_hair & ((subtype_margin >= 0.20) & (ihc >= 0.15))] = "IHC"
        hair_subtype[is_hair & ((subtype_margin <= -0.20) & (ohc >= 0.15))] = "OHC"
        hair_subtype[is_hair & (hair_subtype == "Not_applicable")] = "Hair_subtype_unresolved"

        frame = pd.DataFrame(
            {
                "cell_id": obs["cell_id"].astype(str),
                "stage": stage,
                "n_detected_genes": obs["n_detected_genes"],
                "normalized_sum": obs["normalized_sum"],
                "reannotation_coarse": assigned,
                "reannotation_hair_subtype": hair_subtype,
                "confidence_margin": margin,
                "best_marker_score": best,
                "n_primary_marker_genes_detected": best_detected,
            }
        )
        for label, values in scores.items():
            frame[f"score__{label}"] = values
        frame["score__IHC"] = ihc
        frame["score__OHC"] = ohc
        annotation_frames.append(frame)
        counts = frame.groupby(["reannotation_coarse", "reannotation_hair_subtype"]).size()
        summaries.extend(
            {
                "stage": stage,
                "n_cells": len(frame),
                "coarse_label": coarse,
                "hair_subtype": subtype,
                "n": int(n),
                "fraction": float(n / len(frame)),
            }
            for (coarse, subtype), n in counts.items()
        )

        # Internal specificity check: withheld markers that were not used to
        # construct a label should be higher in the corresponding pseudo-label.
        for label in ["Hair_cell", "Prosensory_or_support", "Kolliker_organ"]:
            val, found = panel_scores(x, genes, VALIDATION[label], mean, std)
            y = (assigned == label).astype(int)
            auc = np.nan
            if y.sum() > 0 and y.sum() < len(y):
                auc = roc_auc_score(y, val)
            summaries.append(
                {
                    "stage": stage,
                    "n_cells": len(frame),
                    "coarse_label": f"withheld_validation_AUROC__{label}",
                    "hair_subtype": "",
                    "n": int(y.sum()),
                    "fraction": float(auc) if np.isfinite(auc) else np.nan,
                }
            )
            marker_audits.append(
                {
                    "stage": stage,
                    "axis": "withheld_validation",
                    "label": label,
                    "requested": len(VALIDATION[label]),
                    "found": len(found),
                    "missing": ";".join(g for g in VALIDATION[label] if g not in genes),
                }
            )
        print(stage, counts.to_dict(), flush=True)

    annotations = pd.concat(annotation_frames, ignore_index=True)
    annotations.to_csv(OUT / "GSE137299_marker_reannotation_by_cell.csv.gz", index=False)
    pd.DataFrame(summaries).to_csv(OUT / "GSE137299_marker_reannotation_summary.csv", index=False)
    pd.DataFrame(marker_audits).to_csv(OUT / "GSE137299_marker_panel_availability.csv", index=False)
    result = {
        "source_article": "Kolla et al. Nature Communications 2020; PMID:32404924",
        "n_cells": int(len(annotations)),
        "n_assigned": int((annotations["reannotation_coarse"] != "Unassigned_low_confidence").sum()),
        "assigned_fraction": float(
            (annotations["reannotation_coarse"] != "Unassigned_low_confidence").mean()
        ),
        "rule": {
            "primary_margin_min": 0.20,
            "primary_score_min": 0.20,
            "primary_detected_genes_min": 2,
            "roof_score_min": 0.50,
            "hair_subtype_margin_min": 0.20,
        },
        "interpretation": (
            "High-confidence marker pseudo-labels; unassigned cells are retained and not forced. "
            "Withheld-marker AUROCs are internal consistency checks, not accuracy against author labels."
        ),
    }
    (OUT / "GSE137299_marker_reannotation_metadata.json").write_text(
        json.dumps(result, indent=2), encoding="utf-8"
    )
    print(json.dumps(result, indent=2), flush=True)


if __name__ == "__main__":
    main()
