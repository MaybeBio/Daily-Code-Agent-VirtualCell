"""Evaluate every model on identical spatial targets and corrected-expression Moran tests."""
import argparse
import json
import sys
import zlib
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from sklearn.metrics import balanced_accuracy_score, silhouette_score
from sklearn.neighbors import KNeighborsClassifier

BASE = Path("/mnt/data3/STrnaseq/script/SCbatch")
SRC = BASE / "revision2_disentangled" / "src"
OLD = BASE / "revision1_final" / "scripts"
INPUT = BASE / "revision1_final" / "spatial" / "spatial_adata.h5ad"
ROOT = BASE / "revision2_disentangled" / "spatial" / "all_models_transductive"
sys.path.insert(0, str(SRC)); sys.path.insert(0, str(OLD))
from rigorous_common import leiden_labels
from evaluate_spatial import morans_i, spatial_coherence
from prepare_spatial import PROGRAMS
from evaluate_real_hd import class_recall
from run_spatial_all_models import METHODS, MORAN_APPLICABLE, output_dir


def raw_reference():
    path = BASE / "revision2_disentangled" / "spatial" / "leave_one_out" / "hd" / "corrected_morans_i.csv"
    if not path.exists():
        return {}
    frame = pd.read_csv(path)
    return {(r.target, r.program): (float(r.raw_Morans_I), float(r.raw_p))
            for r in frame.itertuples()}


def main():
    p = argparse.ArgumentParser()
    p.add_argument("method", choices=METHODS)
    p.add_argument("--permutations", type=int, default=199)
    args = p.parse_args()
    a = ad.read_h5ad(INPUT)
    coords = np.asarray(a.obsm["spatial_raw"])
    slides = sorted(a.obs["slide"].astype(str).unique())
    labels = a.obs["Marker_Compartment"].astype(str).values
    cancers = a.obs["Cancer_Type"].astype(str)
    out = ROOT / "evaluation" / args.method
    out.mkdir(parents=True, exist_ok=True)
    complete = (out / "metrics.csv").exists() and (out / "class_recall.csv").exists() and \
        (out / "evaluation_metadata.json").exists()
    if args.method in MORAN_APPLICABLE:
        complete = complete and (out / "corrected_morans_i.csv").exists()
    if complete:
        print(f"SKIP EVALUATION {args.method}", flush=True)
        return
    rows, recall_rows, moran_rows = [], [], []
    reference = raw_reference()
    for target in slides:
        target_cancer = cancers[a.obs["slide"].astype(str) == target].iloc[0]
        paired = [s for s in slides if s != target and
                  target_cancer in set(cancers[a.obs["slide"].astype(str) == s])]
        if len(paired) != 1:
            raise ValueError(f"Expected one paired slide for {target}: {paired}")
        source = paired[0]
        test = np.flatnonzero(a.obs["slide"].astype(str).values == target)
        src = np.flatnonzero(a.obs["slide"].astype(str).values == source)
        model_dir = output_dir(args.method, target if args.method == "scANVI" else "")
        z = np.load(model_dir / "biological_embedding.npy")
        if z.shape[0] != a.n_obs or not np.isfinite(z).all():
            raise ValueError(f"Invalid {args.method} embedding for {target}")
        clf = KNeighborsClassifier(n_neighbors=15, weights="distance")
        clf.fit(z[src], labels[src])
        pred = clf.predict(z[test])
        transfer = balanced_accuracy_score(labels[test], pred)
        domains = leiden_labels(z[test], resolution=1.0, k=15)
        coherence = spatial_coherence(domains, a.obs.iloc[test], coords[test], k=6)
        recalls = class_recall(z[test], labels[test], seed=0)
        source_labels = set(labels[src])
        for label, value in recalls.items():
            recall_rows.append({"method": args.method, "target": target,
                                "Reference_CellType": label, "recall": value,
                                "n_cells": int(np.sum(labels[test] == label)),
                                "target_only": label not in source_labels})
        rows.append({"method": args.method, "target": target, "source": source,
                     "protocol": "transductive_expression_all_slides",
                     "target_label_access": "hidden" if args.method == "scANVI" else "not_used_for_integration",
                     "n_test": len(test), "embedding_dim": z.shape[1],
                     "cross_slide_balanced_accuracy": float(transfer),
                     "target_ASW_label": float(silhouette_score(z[test], labels[test])),
                     "spatial_coherence": float(coherence["coherence"].iloc[0]),
                     "macro_class_recall": float(np.mean(list(recalls.values()))),
                     "target_only_recall": float(np.mean([v for k, v in recalls.items()
                                                         if k not in source_labels])) if any(
                       k not in source_labels for k in recalls) else np.nan})
        if args.method in MORAN_APPLICABLE:
            corrected = np.load(model_dir / "corrected_expression.npy", mmap_mode="r")[test]
            tmp = ad.AnnData(np.asarray(corrected, dtype=np.float32), var=a.var.copy())
            sc.pp.normalize_total(tmp, target_sum=1e4)
            sc.pp.log1p(tmp)
            for program, genes in PROGRAMS.items():
                valid = [g for g in genes if g in tmp.var_names]
                if len(valid) < 2:
                    continue
                sc.tl.score_genes(tmp, valid, score_name="corrected", ctrl_size=50, random_state=0)
                seed = zlib.crc32(f"{target}|{program}".encode())
                raw_i, raw_p = reference.get((target, program), (np.nan, np.nan))
                if not np.isfinite(raw_i):
                    raw_i, raw_p = morans_i(a.obs[program].values[test], coords[test],
                                            permutations=args.permutations, seed=seed)
                cor_i, cor_p = morans_i(tmp.obs["corrected"].values, coords[test],
                                        permutations=args.permutations, seed=seed)
                moran_rows.append({"method": args.method, "target": target, "program": program,
                                   "genes_used": len(valid), "raw_Morans_I": raw_i, "raw_p": raw_p,
                                   "corrected_Morans_I": cor_i, "corrected_p": cor_p,
                                   "n_permutations": args.permutations,
                                   "corrected_applicable": True})
        print(f"EVALUATED {args.method} {target}", flush=True)
    pd.DataFrame(rows).to_csv(out / "metrics.csv", index=False)
    pd.DataFrame(recall_rows).to_csv(out / "class_recall.csv", index=False)
    if moran_rows:
        pd.DataFrame(moran_rows).to_csv(out / "corrected_morans_i.csv", index=False)
    metadata = {"method": args.method, "targets": len(rows), "class_recall_rows": len(recall_rows),
                "moran_rows": len(moran_rows), "permutations": args.permutations,
                "status": "pass"}
    (out / "evaluation_metadata.json").write_text(json.dumps(metadata, indent=2))
    print(json.dumps(metadata), flush=True)


if __name__ == "__main__":
    main()
