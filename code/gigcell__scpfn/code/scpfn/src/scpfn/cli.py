"""Command line: ``scpfn predict | evaluate | train``."""
from __future__ import annotations

import argparse
import sys
from pathlib import Path


def _load_yaml(path):
    import yaml

    with open(path) as handle:
        return yaml.safe_load(handle)


def _predict(args):
    import anndata as ad

    from scpfn.classifier import annotate

    reference, query = ad.read_h5ad(args.reference), ad.read_h5ad(args.query)
    predicted, probabilities = annotate(reference, query, args.label_key, layer=args.layer, model=args.model,
                                        device=args.device)
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    probabilities.columns = [f"p_{c}" for c in probabilities.columns]
    probabilities.insert(0, "prediction", predicted)
    probabilities.to_csv(out)
    print(f"wrote {len(probabilities)} predictions to {out}")


def _evaluate(args):
    from scpfn.evaluate import evaluate, summarize, write_rows

    config = _load_yaml(args.config)
    rows = evaluate(config)
    if config.get("output"):
        write_rows(rows, config["output"])
    for row in summarize(rows):
        print(f"{row['model']:<32} B={row['budget']:<4} draws={row['draws']:<3} "
              f"balanced accuracy {100 * row['mean']:.1f} (sd {100 * row['sd']:.1f})")


def _train(args):
    config = {**_load_yaml(args.config), "config_path": args.config}  # relative paths resolve against the config file
    if config.get("kind") in ("tabicl", "kumo"):
        from scpfn.adapt import train_tabular

        train_tabular(config, resume=args.resume, max_updates=args.max_updates)
    else:
        from scpfn.train import train

        train(config, resume=args.resume, max_updates=args.max_updates)


def main(argv=None):
    parser = argparse.ArgumentParser(prog="scpfn", description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("predict", help="label query cells with CellPFN from a labelled reference (.h5ad)")
    p.add_argument("--model", required=True, help="CellPFN weights (.safetensors or training .pt)")
    p.add_argument("--reference", required=True)
    p.add_argument("--query", required=True)
    p.add_argument("--label-key", required=True)
    p.add_argument("--layer", default=None, help="AnnData layer with the counts (default: X)")
    p.add_argument("--out", default="predictions.csv")
    p.add_argument("--device", default=None)
    p.set_defaults(func=_predict)
    p = sub.add_parser("evaluate", help="evaluate models with the paper's protocol (YAML config)")
    p.add_argument("--config", required=True)
    p.set_defaults(func=_evaluate)
    p = sub.add_parser("train", help="train or continue training (YAML config)")
    p.add_argument("--config", required=True)
    p.add_argument("--resume", default=None, help="training state to resume from")
    p.add_argument("--max-updates", type=int, default=None, help="stop after this many updates (smoke tests)")
    p.set_defaults(func=_train)
    args = parser.parse_args(argv)
    args.func(args)


if __name__ == "__main__":
    sys.exit(main())
