#!/usr/bin/env python
"""Attempt to KNOCK DOWN the finding of `findings/decoder-blind-to-the-gene.md` with real runs.

The probe was synthetic: equal lists (n_up = n_dn) and fixed baseline at 1.0. In the real runs
the two lists are not the same size and the baselines go from 0 to several units. So the question is
whether the sign crossing is still there when it is rebuilt EXACTLY like the README of the model:
features = [up, rank_within_its_list, n_up, n_dn] + one-hot, ctrl = baseline[gene].

If in the real runs the fraction of genes with the flipped sign is minimal, the finding
stays a curiosity and has to be downgraded. If it is large, it is a usage warning.

Usage:  python -I scripts/verify_real_sign.py [runs_folder] [decoder]
"""
import json, glob, os, re, sys
import numpy as np
import torch

# with `python -I` the script directory does not enter sys.path, and this imports a neighbor module
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from probe_decoder import ExpressionDecoder, carga, OH, MODELO

TOKEN_RE = re.compile(r"([+-])([A-Za-z0-9][A-Za-z0-9\-\._]{1,20})")


def celula(ds):
    """genes, mean-shift baseline (ctrl + mean_delta, clipped at 0), like the README."""
    ctrls = json.load(open(os.path.join(MODELO, "controls_sample.json"), encoding="utf-8"))[ds]
    md = {k.upper(): float(v) for k, v in
          json.load(open(os.path.join(MODELO, "decoders", ds, "mean_delta_global.json"),
                         encoding="utf-8")).items()}
    genes = [g.upper() for g in ctrls["genes"]]
    ctrl = np.array(ctrls["cells"][0]["expression"], dtype=np.float64)
    base = np.maximum(0.0, ctrl + np.array([md.get(g, 0.0) for g in genes]))
    return genes, base


def una(texto, genes, base, dec):
    """-> (n_genes_used, n_sign_flipped, rank_of_the_first_flipped, lengths)"""
    idx = {g: i for i, g in enumerate(genes)}
    up, dn = [], []
    for s, g in TOKEN_RE.findall(texto or ""):
        g = g.upper()
        if g in idx:
            (up if s == "+" else dn).append(g)
    if not (up or dn):
        return None
    feats, ctrls, signos = [], [], []
    for sube, lista in ((1.0, up), (0.0, dn)):
        for r, g in enumerate(lista):
            feats.append([sube, float(r), float(len(up)), float(len(dn))] + OH)
            ctrls.append(base[idx[g]])
            signos.append(1 if sube else -1)
    with torch.no_grad():
        d = dec(torch.tensor(feats, dtype=torch.float32),
                torch.tensor(ctrls, dtype=torch.float32)).numpy().flatten()
    s = np.array(signos)
    mal = (np.sign(d) != s) & (np.abs(d) > 1e-5)      # the decoder's eps does not count
    primer = int(np.argmax(mal)) if mal.any() else None
    return len(s), int(mal.sum()), primer, (len(up), len(dn))


def main():
    CARPETA = sys.argv[1] if len(sys.argv) > 1 else "results/identity"
    DS = sys.argv[2] if len(sys.argv) > 2 else "tahoe"
    dec = carga(DS)
    genes, base = celula(DS)
    fich = sorted(glob.glob(os.path.join(CARPETA, "r_*.json")))
    if not fich:
        sys.exit(f"no runs in {CARPETA}")
    print(f"{len(fich)} runs of {CARPETA} | decoder {DS} | real baseline of the cell\n")
    print(f"{'run':34s} {'genes':>6s} {'up/dn':>12s} {'inverted':>11s} {'%':>6s}")
    print("-" * 76)
    tot = inv = 0
    frac = []
    for f in fich:
        d = json.load(open(f, encoding="utf-8"))
        r = una(d.get("salida"), genes, base, dec)
        if not r:
            continue
        n, m, _p, (nu, nd) = r
        tot += n; inv += m; frac.append(m / n)
        print(f"{os.path.basename(f):34s} {n:6d} {str(nu)+'/'+str(nd):>12s} {m:11d} {m/n*100:5.1f}%")
    print("-" * 76)
    print(f"{'TOTAL':34s} {tot:6d} {'':>12s} {inv:11d} {inv/tot*100:5.1f}%")
    print(f"\nPer run: median {np.median(frac)*100:.1f} %, minimum {min(frac)*100:.1f} %, "
          f"maximo {max(frac)*100:.1f} %")
    print("\nIf this comes out near 0, the finding of the probe does not carry over to the real runs")
    print("and it has to be downgraded in findings/decoder-blind-to-the-gene.md.")


if __name__ == "__main__":
    main()
