#!/usr/bin/env python
"""Up to what rank in the list can the sign that CellGemma writes be believed?

Step 1 of RESEARCH-LINE.md. From `findings/decoder-blind-to-the-gene.md`: the decoder flips the sign of
stage 1 past a certain point, and in real runs that affects about a third of the genes
emitted (31.9 % in tahoe, 53.7 % in k562; the 29.9 % that the report used to say mixed the two
cells with a single decoder, and this same script corrects it). The practical question is where
to cut.

It is measured with real runs and the real baseline of the cell, rebuilding as the README does:
for each emitted gene its delta is computed and checked for whether it contradicts the sign in the text. Then, by
rank, the cumulative fraction of contradictions.

Criterion written BEFORE seeing it (RESEARCH-LINE.md): give the recommended cut as the last rank at
which the cumulative fraction of flipped genes is still below 5 %.

Since the crossing depends on the length of the list, the cut is given as an absolute rank and also as a
fraction of the list.

Usage:  python -I scripts/reliable_cut.py [runs_folder] [decoder] [model]
"""
import glob, json, os, sys
import numpy as np
import torch

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from probe_decoder import carga
from verify_real_sign import celula, TOKEN_RE

LIMITE = 0.05


def por_puesto(carpeta, ds, dec):
    """-> (list of (rank, n, n_flipped), list lengths, relative fractions)"""
    genes, base = celula(ds)
    idx = {g: i for i, g in enumerate(genes)}
    cuenta, malos = {}, {}
    rel = []
    largos = []
    for f in sorted(glob.glob(os.path.join(carpeta, "r_*.json"))):
        d = json.load(open(f, encoding="utf-8"))
        # each run says which control cell it came from: measuring it with another decoder would mix
        # different vocabularies and baselines (I had it unfiltered and it would have given a false number)
        if d.get("dataset") and d["dataset"] != ds:
            continue
        up, dn = [], []
        for s, g in TOKEN_RE.findall(d.get("salida") or ""):
            g = g.upper()
            if g in idx:
                (up if s == "+" else dn).append(g)
        if not (up or dn):
            continue
        largos.append((len(up), len(dn)))
        feats, ctrls, signos, puestos = [], [], [], []
        for sube, lista in ((1.0, up), (0.0, dn)):
            for r, g in enumerate(lista):
                feats.append([sube, float(r), float(len(up)), float(len(dn))] + [0.0] * 7 + [1.0])
                ctrls.append(base[idx[g]])
                signos.append(1 if sube else -1)
                puestos.append((r, len(lista)))
        with torch.no_grad():
            delta = dec(torch.tensor(feats, dtype=torch.float32),
                        torch.tensor(ctrls, dtype=torch.float32)).numpy().flatten()
        mal = (np.sign(delta) != np.array(signos)) & (np.abs(delta) > 1e-5)
        for (r, L), m in zip(puestos, mal):
            cuenta[r] = cuenta.get(r, 0) + 1
            malos[r] = malos.get(r, 0) + int(m)
            rel.append((r / max(L - 1, 1), int(m)))
    return cuenta, malos, largos, rel


def corte(cuenta, malos, limite=LIMITE):
    """Last rank with a CUMULATIVE fraction of flipped genes below the limit."""
    n = m = 0
    ultimo = None
    for r in sorted(cuenta):
        n += cuenta[r]; m += malos[r]
        if m / n < limite:
            ultimo = r
        else:
            break
    return ultimo, (m / n if n else float("nan"))


def main():
    carpeta = sys.argv[1] if len(sys.argv) > 1 else "results/identity"
    ds = sys.argv[2] if len(sys.argv) > 2 else "tahoe"
    dec = carga(ds)
    cuenta, malos, largos, rel = por_puesto(carpeta, ds, dec)
    if not cuenta:
        sys.exit(f"no usable runs in {carpeta}")
    tot = sum(cuenta.values()); inv = sum(malos.values())
    lu = np.median([a for a, _ in largos]); ld = np.median([b for _, b in largos])
    print(f"decoder {ds} | {len(largos)} runs | {tot} genes emitted | "
          f"{inv} inverted ({inv/tot*100:.1f} %)")
    print(f"median list length: {lu:.0f} up / {ld:.0f} down\n")

    print("fraction of flipped genes per rank band (within its own list)")
    print(f"{'tramo':>14s} {'genes':>7s} {'invertidos':>11s} {'%':>7s}")
    print("-" * 44)
    tramos = [(0, 24), (25, 49), (50, 99), (100, 149), (150, 199), (200, 299), (300, 10000)]
    for a, b in tramos:
        n = sum(cuenta.get(r, 0) for r in range(a, b + 1))
        m = sum(malos.get(r, 0) for r in range(a, b + 1))
        if n:
            etq = f"{a+1}-{b+1}" if b < 10000 else f"{a+1}+"
            print(f"{etq:>14s} {n:7d} {m:11d} {m/n*100:6.1f}%")

    c, frac = corte(cuenta, malos)
    print()
    print(f"RECOMMENDED CUT: the first {c+1 if c is not None else 0} of each list "
          f"(cumulative below {LIMITE*100:.0f} % inverted)")
    if c is not None:
        print(f"  = {(c+1)/lu*100:.0f} % of the up list, with the median length here")
    r = np.array([x for x, _ in rel]); m = np.array([y for _, y in rel])
    print()
    print("by fraction of the list (0 = first, 1 = last):")
    for a, b in ((0, .2), (.2, .4), (.4, .6), (.6, .8), (.8, 1.01)):
        s = (r >= a) & (r < b)
        if s.sum():
            print(f"   {a:.0%}-{b:.0%}  {s.sum():6d} genes  {m[s].mean()*100:5.1f}% inverted")
    json.dump({"decodificador": ds, "corridas": len(largos), "genes": tot, "invertidos": inv,
               "corte": (c + 1) if c is not None else 0, "limite": LIMITE},
              open(f"results/reliable_cut_{ds}.json", "w", encoding="utf-8"), indent=1)
    print(f"\n-> results/reliable_cut_{ds}.json")


if __name__ == "__main__":
    main()
