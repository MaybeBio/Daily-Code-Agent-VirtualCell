"""Analysis of the threshold sweep, with the rank that really rules: the PROMPT one.

WHY A SEPARATE ANALYZER
-----------------------
`threshold_sweep.py --analyze` orders the genes by their MEAN expression rank in the
set of 100 cells. But the prompt the model sees is not built from the mean:
`try_model.construir_prompt` calls `top_genes(ctrl, genes, k=1000)`, that is, **the 1.000
most expressed genes of ONE specific cell**. Two consequences measured on 04/12/2026:

  - A gene below the top-1.000 of that cell is invisible by construction: it is not
    being asked about. In A549 cell 0 has 7.723 genes with value > 0 and only 1.000
    enter the prompt.
  - The rank by mean and the rank in the prompt cell do not coincide: APP 268 -> 148,
    ATXN2 462 -> 507, NPC1 486 -> 219.

So the detection curve has to be drawn against the rank in the prompt. In addition, the
bulk rank (Human Protein Atlas, nTPM) is NOT a valid substitute: it correlates rho=0,31 (p=0,33)
with the Tahoe rank in A549.

Usage:
    .venv\\Scripts\\python scripts/analysis_threshold.py results/<file>_sweep_tahoe.json
    .venv\\Scripts\\python scripts/analysis_threshold.py results/*.json      # several at once
"""
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

import try_model

UMBRALES_CURVA = [50, 100, 150, 200, 250, 300, 400, 500, 650, 800, 1000, 1500, 2500, 5000, 99999]


def rangos_prompt(dataset, celula):
    """Rank of each gene in the cell that was put in the prompt, and in the baseline."""
    controles = try_model.leer_json("controls_sample.json")
    dec, md = try_model.cargar_decoder(dataset)
    genes, ctrl, basal = try_model.celula_control(controles, dataset, celula, md)
    M = np.array([c["expression"] for c in controles[dataset]["cells"]], dtype=np.float32)
    medias = M.mean(axis=0)
    r = {}
    for i, g in enumerate(genes):
        r[g] = {
            "r_prompt": int(np.sum(ctrl > ctrl[i])) + 1 if ctrl[i] > 0 else None,
            "r_basal": int(np.sum(basal > basal[i])) + 1 if basal[i] > 0 else None,
            "r_media": int(np.sum(medias > medias[i])) + 1 if medias[i] > 0 else None,
            "pct_celulas_top300": round(100 * float(np.mean(
                np.array([int(np.sum(M[c] > M[c, i])) + 1 for c in range(M.shape[0])]) <= 300)), 1),
        }
    return r, genes


def una(fichero):
    j = json.load(open(fichero, encoding="utf-8"))
    meta, corridas = j["meta"], j["corridas"]
    ds, cel = meta["dataset"], meta.get("celula", 0)
    R, genes = rangos_prompt(ds, cel)
    panel = meta["panel"]

    det = defaultdict(lambda: defaultdict(int))
    pos = defaultdict(list)       # gene -> positions in the output list
    signo = defaultdict(lambda: defaultdict(int))
    tot = defaultdict(int)
    for c in corridas:
        tot[c["compuesto"]] += 1
        toks = [t for t in c["salida"].split() if len(t) > 1 and t[0] in "+-"]
        orden = {}
        for k, t in enumerate(toks):
            g = t[1:].upper()
            if g not in orden:
                orden[g] = (k + 1, t[0])
        for g in panel:
            if g in orden:
                det[g][c["compuesto"]] += 1
                pos[g].append(orden[g][0])
                signo[g][orden[g][1]] += 1

    comps = sorted(tot)
    n_tot = sum(tot.values())
    print(f"\n{'='*100}\n{Path(fichero).name}")
    print(f"{ds} / {meta['cell_line']}, célula {cel}"
          + (", ETIQUETAS PERMUTADAS" if meta.get("permutado") else "")
          + f" — {n_tot} generaciones: " + ", ".join(f"{c}={tot[c]}" for c in comps))

    print("\nlength of the output list (the main confounder):")
    for c in comps:
        ls = [len([t for t in r["salida"].split() if len(t) > 1 and t[0] in "+-"])
              for r in corridas if r["compuesto"] == c]
        ce = sum(1 for r in corridas if r["compuesto"] == c and r["termino"])
        print(f"  {c:14s} {sorted(ls)}  mean {np.mean(ls):6.0f}  closed on their own {ce}/{len(ls)}")

    print(f"\n{'gen':10s} {'r_prompt':>8s} {'r_media':>8s} {'%cel≤300':>8s} {'origen':>12s} "
          + " ".join(f"{c[:8]:>7s}" for c in comps) + f" {'TOTAL':>9s} {'pos.med':>8s} {'signo':>7s}")
    filas = []
    for g in sorted(panel, key=lambda x: (R[g]["r_prompt"] or 10**6)):
        t = sum(det[g].values())
        rp, rm = R[g]["r_prompt"], R[g]["r_media"]
        en_prompt = rp is not None and rp <= 1000
        sg = ("+" if signo[g]["+"] > signo[g]["-"] else "-") if t else ""
        print(f"{g:10s} {str(rp) if rp else '—':>8s} {str(rm) if rm else '—':>8s} "
              f"{R[g]['pct_celulas_top300']:8.0f} {meta['origen'].get(g,''):>12s} "
              + " ".join(f"{det[g].get(c,0):>3d}/{tot[c]:<3d}" for c in comps)
              + f" {t:>4d}/{n_tot:<4d} {np.mean(pos[g]) if pos[g] else 0:8.0f} "
              f"{sg:>7s}" + ("" if en_prompt else "   (OUTSIDE the prompt)"))
        filas.append((rp if rp else 10**6, en_prompt, t, n_tot, g))

    print("\nDETECTION CURVE against the rank in the prompt "
          "(only genes that ARE in the prompt; the ones outside are not asked about):")
    print(f"{'rank band':>18s} {'genes':>6s} {'detection':>10s}")
    prev = 0
    for u in UMBRALES_CURVA:
        tramo = [f for f in filas if prev < f[0] <= u and f[1]]
        if tramo:
            d = sum(f[2] for f in tramo) / sum(f[3] for f in tramo)
            print(f"{f'{prev+1}–{u}':>18s} {len(tramo):6d} {100*d:9.1f}%"
                  + "  " + "#" * int(round(40 * d)))
        prev = u
    fuera = [f for f in filas if not f[1]]
    if fuera:
        d = sum(f[2] for f in fuera) / max(sum(f[3] for f in fuera), 1)
        print(f"{'outside the prompt':>18s} {len(fuera):6d} {100*d:9.1f}%"
              "   <- control: they cannot be named")

    print("\nDRUG vs VEHICLE (if a gene comes out the same with DMSO, there is no drug signal):")
    if "DMSO" in tot:
        for g in sorted(panel, key=lambda x: (R[x]["r_prompt"] or 10**6)):
            dd = det[g].get("DMSO", 0) / tot["DMSO"]
            otros_n = sum(det[g].get(c, 0) for c in comps if c != "DMSO")
            otros_t = sum(tot[c] for c in comps if c != "DMSO")
            if dd or otros_n:
                print(f"  {g:10s} DMSO {100*dd:5.0f}%   fármacos {100*otros_n/max(otros_t,1):5.0f}%")
    return filas


def curva_completa(fichero):
    """The analysis that really counts: uses the 1.000 genes OF THE PROMPT, not a panel of 38.

    Each generation reports on all the genes at once, so there is no need to choose a panel.
    It measures, besides the curve: how many mentions are of genes that were NOT in the prompt
    (leak control) and the overdispersion of detection per gene (if it is high, the model
    has favorite genes and "does gene X appear?" does not measure biology).
    """
    j = json.load(open(fichero, encoding="utf-8"))
    meta, corridas = j["meta"], j["corridas"]
    ds, cel = meta["dataset"], meta.get("celula", 0)
    controles = try_model.leer_json("controls_sample.json")
    dec, md = try_model.cargar_decoder(ds)
    genes, ctrl, basal = try_model.celula_control(controles, ds, cel, md)
    orden = [i for i in np.argsort(ctrl)[::-1] if ctrl[i] > 0][:1000]
    r_prompt = {genes[i]: k + 1 for k, i in enumerate(orden)}
    setg = set(genes)

    N = len(corridas)
    cnt = defaultdict(int)
    fuera = men = 0
    for c in corridas:
        nom = {t[1:].upper() for t in c["salida"].split() if len(t) > 1 and t[0] in "+-"} & setg
        for g in nom:
            cnt[g] += 1
        men += len(nom)
        fuera += len([g for g in nom if g not in r_prompt])

    print(f"\n{'-'*100}\nCURVE OVER THE 1,000 PROMPT GENES — {Path(fichero).name} "
          f"({ds}/{meta['cell_line']}, {N} generations)")
    tramos = [(1, 50), (51, 100), (101, 150), (151, 200), (201, 250), (251, 300),
              (301, 400), (401, 500), (501, 650), (651, 800), (801, 1000)]
    for a, b in tramos:
        gs = [g for g, r in r_prompt.items() if a <= r <= b]
        d = sum(cnt.get(g, 0) for g in gs) / (len(gs) * N)
        print(f"  {f'{a}-{b}':>10s} n={len(gs):4d}  {100*d:5.1f}% " + "#" * int(round(40 * d)))
    gs = [g for g in genes if g not in r_prompt]
    d = sum(cnt.get(g, 0) for g in gs) / (len(gs) * N)
    print(f"  {'outside':>10s} n={len(gs):4d}  {100*d:5.1f}% " + "#" * int(round(40 * d)))
    print(f"\n  mentions of genes that were NOT in the prompt: {fuera}/{men} "
          f"({100*fuera/max(men,1):.1f}%)")
    p = men / (len(genes) * N)
    var_obs = float(np.var([cnt.get(g, 0) for g in genes]))
    print(f"  base rate p={p:.4f}; overdispersion = {var_obs/(N*p*(1-p)):.2f}x the binomial "
          f"(>2 means the model has favourite genes)")
    nucleo = [g for g, v in cnt.items() if v >= N - 1]
    print(f"  genes named in >= {N-1}/{N} generations: {len(nucleo)}")
    return cnt, r_prompt


if __name__ == "__main__":
    for f in sys.argv[1:]:
        una(f)
        curva_completa(f)
