"""Ask a C2S-Scale model for the cell type of every selected cell.

Answers are appended to the output CSV batch by batch. If the run stops,
start it again with the same arguments and it continues where it left off.
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

import anndata as ad
import pandas as pd

from c2s_biliary import model as c2s_model
from c2s_biliary.prompts import cell_type_prompt
from c2s_biliary.select import select_cells
from c2s_biliary.sentences import cell_sentences

BASE_COLUMNS = ["cell_id", "sample", "cancer_type", "cell_type", "n_genes_used", "answer"]
EXTRA_COLUMNS = ["patient", "tissue", "dataset"]  # written when the data has them


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path("data/gse125449.h5ad"))
    parser.add_argument("--out", type=Path, default=Path("results/predictions.csv"))
    parser.add_argument("--model", default=c2s_model.MODEL_2B)
    parser.add_argument("--quantization", choices=["none", "8bit", "4bit"], default="none")
    parser.add_argument(
        "--cancer-type", default="iCCA", help='a value of obs["cancer_type"], or "all"'
    )
    parser.add_argument("--n-genes", type=int, default=200, help="genes per cell sentence")
    parser.add_argument(
        "--max-cells-per-type",
        type=int,
        default=200,
        help="random cells kept per cell type; 0 keeps every cell",
    )
    parser.add_argument(
        "--per-sample",
        action="store_true",
        help="apply --max-cells-per-type within each sample instead of overall",
    )
    parser.add_argument("--batch-size", type=int, default=8)
    parser.add_argument("--seed", type=int, default=0)
    args = parser.parse_args()

    adata = ad.read_h5ad(args.data)
    obs = select_cells(
        adata.obs, args.cancer_type, args.max_cells_per_type, args.seed, args.per_sample
    )
    if obs.empty:
        raise SystemExit(f"no labelled cells for cancer type {args.cancer_type!r} in {args.data}")
    extras = [column for column in EXTRA_COLUMNS if column in obs.columns]

    done: set[str] = set()
    if args.out.exists():
        done = set(pd.read_csv(args.out)["cell_id"])
    todo = [cell_id for cell_id in obs.index if cell_id not in done]
    print(f"{len(obs)} cells selected, {len(done)} already done, {len(todo)} to run")
    if not todo:
        return

    subset = adata[todo]
    sentences = cell_sentences(subset.X, subset.var["symbol"].tolist(), n_genes=args.n_genes)
    rows = [
        (cell_id, genes) for cell_id, genes in zip(todo, sentences) if genes
    ]  # a cell with no expressed gene cannot be asked about
    prompts = [cell_type_prompt(genes) for _, genes in rows]

    tokenizer, model = c2s_model.load_model(args.model, args.quantization)

    args.out.parent.mkdir(parents=True, exist_ok=True)
    new_file = not args.out.exists()
    with args.out.open("a", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        if new_file:
            writer.writerow(BASE_COLUMNS + extras)
        position = 0
        for answers in c2s_model.generate_answers(
            tokenizer, model, prompts, batch_size=args.batch_size
        ):
            for answer in answers:
                cell_id, genes = rows[position]
                meta = obs.loc[cell_id]
                writer.writerow(
                    [cell_id, meta["sample"], meta["cancer_type"], meta["cell_type"], len(genes), answer]
                    + [meta[column] for column in extras]
                )
                position += 1
            handle.flush()
            print(f"  {position}/{len(rows)}", end="\r")
    print(f"\nWrote {args.out}")


if __name__ == "__main__":
    main()
