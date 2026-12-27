"""Scale and stage-generalization audit of mapping resources on GSE137299."""

from __future__ import annotations

import gzip
import json
import pathlib
import pickle
import sys

import numpy as np
import pandas as pd
import scipy.sparse as sp


ROOT = pathlib.Path(__file__).resolve().parents[2]
DATA = ROOT / "work" / "data"
PREPARED = ROOT / "work" / "gse137299" / "prepared"
ANNOT = ROOT / "work" / "gse137299" / "reannotation" / "GSE137299_marker_reannotation_by_cell.csv.gz"
OUT = ROOT / "work" / "gse137299" / "representability"
OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(ROOT / "work" / "scripts"))

from wp1_ncbi_mapping import parse_human_info, parse_mouse_info, parse_orthologs


STAGES = ["E14", "E16", "P1", "P7"]


def load_vocabs():
    gf = pickle.load(open(DATA / "Geneformer_gc104M_token_dictionary.pkl", "rb"))
    sc = json.load(open(ROOT / "work" / "models" / "scGPT_whole_human" / "vocab.json", encoding="utf-8"))
    return {
        "Geneformer_gc104M": {k for k in gf if str(k).startswith("ENSG")},
        "scGPT_whole_human": set(sc),
    }


def load_hcop():
    path = DATA / "HCOP" / "human_mouse_hcop_fifteen_column.txt.gz"
    result = {}
    with gzip.open(path, "rt", errors="replace") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        for line in handle:
            row = dict(zip(header, line.rstrip("\n").split("\t")))
            mouse = row["mouse_symbol"]
            human = row["human_ensembl_gene"]
            if mouse and mouse != "-" and human and human != "-":
                result.setdefault(mouse, set()).add(human)
    return {k: sorted(v) for k, v in result.items()}


def main():
    observed_genes = []
    stage_genes = {}
    for stage in STAGES:
        frame = pd.read_csv(PREPARED / f"{stage}_var.csv")
        genes = frame["gene"].astype(str).tolist()
        stage_genes[stage] = set(genes)
        observed_genes.extend(genes)
    observed_genes = sorted(set(observed_genes))

    mouse_exact, mouse_synonym = parse_mouse_info()
    human_symbol, human_ensembl = parse_human_info()
    symbols_by_ensembl = {}
    for gid, ens in human_ensembl.items():
        if gid in human_symbol and human_symbol[gid]:
            symbols_by_ensembl.setdefault(ens, set()).add(human_symbol[gid])
    pairs, _ = parse_orthologs()
    human_by_mouse = (
        pairs.groupby("mouse_gene_id")["human_gene_id"]
        .agg(lambda x: sorted(set(x)))
        .to_dict()
    )
    hcop = load_hcop()
    vocabs = load_vocabs()

    rows = []
    for symbol in observed_genes:
        if symbol in mouse_exact:
            mouse_gid, resolution = mouse_exact[symbol], "exact_symbol"
        else:
            hits = mouse_synonym.get(symbol.lower(), set())
            mouse_gid = next(iter(hits)) if len(hits) == 1 else ""
            resolution = "unique_synonym" if len(hits) == 1 else (
                "ambiguous_synonym" if len(hits) > 1 else "unresolved"
            )
        human_ids = human_by_mouse.get(mouse_gid, []) if mouse_gid else []
        human_ens = sorted({human_ensembl[x] for x in human_ids if x in human_ensembl})
        human_syms = sorted({human_symbol[x] for x in human_ids if x in human_symbol})
        if not mouse_gid:
            state = "mouse_symbol_unresolved"
        elif not human_ens:
            state = "no_human_ortholog"
        elif len(human_ens) > 1:
            state = "multiple_human_orthologs"
        else:
            state = "single_human_ortholog"
        hcop_sets = hcop.get(symbol, [])
        hcop_state = "no_hcop_human" if not hcop_sets else (
            "single_hcop_human" if len(hcop_sets) == 1 else "multiple_hcop_human"
        )
        row = {
            "mouse_symbol": symbol,
            "mouse_resolution": resolution,
            "mouse_gene_id": mouse_gid,
            "ncbi_state": state,
            "human_ensembles": "|".join(human_ens),
            "human_symbols": "|".join(human_syms),
            "hcop_state": hcop_state,
            "hcop_human_ensembles": "|".join(hcop_sets),
            "stages_detected_as_row": "|".join(s for s in STAGES if symbol in stage_genes[s]),
        }
        for model, vocab in vocabs.items():
            if model.startswith("Geneformer"):
                visible = state == "single_human_ortholog" and bool(human_ens) and human_ens[0] in vocab
                hcop_visible = (
                    hcop_state == "single_hcop_human" and hcop_sets[0] in vocab
                )
            else:
                visible = (
                    state == "single_human_ortholog"
                    and any(symbol in vocab for symbol in human_syms)
                )
                hcop_visible = False
                if hcop_state == "single_hcop_human":
                    hcop_id = hcop_sets[0]
                    hcop_symbols = symbols_by_ensembl.get(hcop_id, set())
                    hcop_visible = any(x in vocab for x in hcop_symbols)
            row[f"visible_ncbi_{model}"] = bool(visible)
            row[f"visible_hcop_{model}"] = bool(hcop_visible)
        rows.append(row)
    mapping = pd.DataFrame(rows)
    mapping.to_csv(OUT / "GSE137299_gene_mapping_audit.csv.gz", index=False)

    gene_summary = []
    cell_frames = []
    annotation = pd.read_csv(ANNOT)
    for stage in STAGES:
        x = sp.load_npz(PREPARED / f"{stage}_counts.npz").tocsr()
        genes = pd.read_csv(PREPARED / f"{stage}_var.csv")["gene"].astype(str)
        aligned = mapping.set_index("mouse_symbol").reindex(genes)
        expression_sum = np.asarray(x.sum(axis=0)).ravel()
        detected_cells = np.asarray((x > 0).sum(axis=0)).ravel()
        stage_ann = annotation[annotation["stage"] == stage].reset_index(drop=True)
        if len(stage_ann) != x.shape[0]:
            raise ValueError(f"{stage}: annotation and matrix cell counts differ")
        for source in ["ncbi", "hcop"]:
            state_column = f"{source}_state"
            for model in vocabs:
                visible = aligned[f"visible_{source}_{model}"].fillna(False).to_numpy(bool)
                total_w = float(expression_sum.sum())
                visible_w = float(expression_sum[visible].sum())
                total_det = float(detected_cells.sum())
                visible_det = float(detected_cells[visible].sum())
                gene_summary.append(
                    {
                        "stage": stage,
                        "source": source,
                        "model": model,
                        "n_gene_rows": len(genes),
                        "n_genes_detected": int((detected_cells > 0).sum()),
                        "visible_genes": int(visible.sum()),
                        "visible_gene_fraction_all_rows": float(visible.mean()),
                        "visible_expression_fraction": visible_w / total_w,
                        "visible_detection_cell_fraction": visible_det / total_det,
                    }
                )
                cell_total = np.asarray(x.sum(axis=1)).ravel()
                cell_visible = np.asarray(x[:, visible].sum(axis=1)).ravel()
                frac = np.divide(
                    cell_visible,
                    cell_total,
                    out=np.full_like(cell_visible, np.nan, dtype=float),
                    where=cell_total > 0,
                )
                cell_frames.append(
                    pd.DataFrame(
                        {
                            "cell_id": stage_ann["cell_id"].astype(str),
                            "stage": stage,
                            "source": source,
                            "model": model,
                            "visible_expression_fraction": frac,
                            "reannotation_coarse": stage_ann["reannotation_coarse"],
                            "reannotation_hair_subtype": stage_ann["reannotation_hair_subtype"],
                        }
                    )
                )
        print(stage, "done", flush=True)

    pd.DataFrame(gene_summary).to_csv(OUT / "GSE137299_stage_visible_expression_summary.csv", index=False)
    cells = pd.concat(cell_frames, ignore_index=True)
    cells.to_csv(OUT / "GSE137299_cell_visible_expression.csv.gz", index=False)
    group = (
        cells.groupby(
            ["stage", "source", "model", "reannotation_coarse"], observed=True
        )["visible_expression_fraction"]
        .agg(["count", "mean", "median", "std"])
        .reset_index()
    )
    group.to_csv(OUT / "GSE137299_visible_expression_by_reannotation.csv", index=False)
    meta = {
        "n_cells": int(sum(len(pd.read_csv(PREPARED / f"{s}_obs.csv")) for s in STAGES)),
        "n_union_gene_rows": len(observed_genes),
        "note": (
            "GSE137299 reproduces the mapping-strategy sensitivity on an independent, "
            "stage-rich mouse cochlea object. It audits robustness and stage coverage; "
            "it does not replace the human author-labelled WP3 validation."
        ),
    }
    (OUT / "GSE137299_representability_metadata.json").write_text(
        json.dumps(meta, indent=2), encoding="utf-8"
    )
    print(json.dumps(meta), flush=True)


if __name__ == "__main__":
    main()
