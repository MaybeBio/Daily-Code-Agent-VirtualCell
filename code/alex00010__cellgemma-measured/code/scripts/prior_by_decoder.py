#!/usr/bin/env python
"""Can CellGemma name a gene? Rank of |mean_delta_global| in the 13 sets.

The fixed prior of the dataset predicts membership in the stage 1 list with
AUC 0.969 (measured separately, outside this repo), and the core of genes
named in >=10/11 runs are the first ~176 by |mean_delta_global|. Since the
model brings a `mean_delta_global.json` per set, the rank of a gene in each one says
beforehand whether it would ever name it, WITHOUT running the model.

Usage:
    .venv\\Scripts\\python scripts/prior_by_decoder.py model [GENE GENE ...]

Without genes, it uses the list of 33 neurological disease genes of the report.
"""
import json, os, sys
import numpy as np

NEURO = ["ATXN2", "ATXN1", "ATXN3", "HTT", "SNCA", "APP", "MAPT", "GRN", "TARDBP", "SOD1",
         "C9orf72", "FUS", "PRNP", "SMN2", "APOE", "TREM2", "NPC1", "PMP22", "TTR", "FXN",
         "FMR1", "MECP2", "AQP4", "MBP", "GFAP", "P2RY12", "CSF1R", "STAT1", "CXCL10",
         "PARK7", "PINK1", "LRRK2", "SPP1"]
NUCLEO = 180  # the core measured in tahoe/A549 is 176 genes


def main(md, genes):
    decs = [d for d in sorted(os.listdir(f"{md}/decoders"))
            if os.path.exists(f"{md}/decoders/{d}/mean_delta_global.json")]
    pri = {d: json.load(open(f"{md}/decoders/{d}/mean_delta_global.json", encoding="utf-8")) for d in decs}
    abs_ord = {d: np.sort(np.abs(np.array(list(v.values()))))[::-1] for d, v in pri.items()}
    print(f"Rank of |mean_delta_global| in {len(decs)} sets "
          f"(1 = the one that changes most on average; core named in >=10/11 runs: the first ~176)\n")
    print(f"{'gene':10s} {'best rank':>12s}  {'dataset':12s}  datasets with rank <= {NUCLEO}")
    filas = []
    for g in genes:
        rangos = {}
        for d, v in pri.items():
            if g in v and v[g] != 0:
                rangos[d] = int(np.searchsorted(-abs_ord[d], -abs(v[g]), side="left")) + 1
        if not rangos:
            print(f"{g:10s} {'--':>12s}  not in any set")
            continue
        best = min(rangos, key=rangos.get)
        nuc = sorted(d for d, r in rangos.items() if r <= NUCLEO)
        filas.append((rangos[best], g, best, nuc))
    for r, g, best, nuc in sorted(filas):
        print(f"{g:10s} {r:12d}  {best:12s}  {', '.join(nuc) if nuc else '-- (none)'}")
    con = [f[1] for f in filas if f[3]]
    print(f"\nIn the core of some dataset: {len(con)} of {len(filas)} -> {', '.join(con)}")
    print(f"Outside the core in all {len(decs)} sets: {len(filas)-len(con)}")


if __name__ == "__main__":
    if len(sys.argv) < 2:
        print(__doc__); sys.exit(1)
    main(sys.argv[1], sys.argv[2:] or NEURO)
