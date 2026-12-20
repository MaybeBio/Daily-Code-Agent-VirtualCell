"""Shortcuts for running the real-data genomic, single-cell, structure, or chloroplast labs."""
import argparse
import json
from pathlib import Path
from bioml.fieldwork import sequence as chloroplast
from bioml.genomics import regulatory_dna
from bioml.singlecell import singlecell
from bioml.structure import structure
from course import ROOT, run

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("field", choices=["sequence", "cells", "structure", "chloroplast"])
    parser.add_argument("--device", choices=["auto", "mps", "cpu"], default="auto")
    parser.add_argument("--seed", type=int, default=17)
    parser.add_argument("--epochs", type=int)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    args.out = args.out or ROOT / "runs" / args.field
    args.lab = args.field
    entry = {
        "sequence": regulatory_dna,
        "cells": singlecell,
        "structure": structure,
        "chloroplast": chloroplast,
    }[args.field]
    print(json.dumps(run(args, (args.field, entry)), indent=2))
