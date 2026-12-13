"""Does the "the signature identifies the compound" result hold outside the 10-compound batch?

The preregistered identity test (`analysis_identity.py`) ran on 100 runs over 10 compounds, all
of them prompted as `Drug name: PubChem CID <cid>` with PubChem Kekule SMILES. Two limitations
of that result can be attacked with runs that are already stored, no GPU:

  1. **Ten compounds, one batch.** The repository also holds 144 runs over 24 compounds
     (`results/chemistry_nolit`, the sealed replication list) and 72 runs over 12 compounds
     arranged in 6 near-identical structural pairs (`results/chemistry_bf16/chemistry`), which is
     a harder test: two members of a pair differ by one substituent.
  2. **CID as the drug name and Kekule SMILES.** The CPU batches of 4 and 5 December were
     prompted with the **real drug name** and the RDKit canonical (aromatic) SMILES
     (`try_model.smiles_canonico`), which is the form the model card shows. 32 of those runs
     survive the degeneracy filter, over 4 compounds and both decoders.

Same measurement as the preregistration (signature = first 200 signed gene mentions, retrieval
against the other replicates, Success/MRR, label-permutation null), only computed from a
precomputed Jaccard matrix so that 10,000 permutations finish on a CPU.

    python -I scripts/identity_other_batches.py
"""
import glob
import json
import os
import random
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analysis_identity as ai  # noqa: E402  (degenerada, firma, the preregistered constants)

N_PERM = 10000


def jaccard_matrix(firmas):
    genes = sorted({g for f in firmas for g in f})
    idx = {g: i for i, g in enumerate(genes)}
    M = np.zeros((len(firmas), len(genes)), dtype=bool)
    for i, f in enumerate(firmas):
        for g in f:
            M[i, idx[g]] = True
    inter = (M.astype(np.int32) @ M.astype(np.int32).T)
    size = M.sum(1)
    union = size[:, None] + size[None, :] - inter
    with np.errstate(divide='ignore', invalid='ignore'):
        J = np.where(union > 0, inter / np.maximum(union, 1), 0.0)
    np.fill_diagonal(J, 0.0)
    return J


def recuperacion(J, labels):
    """Success and MRR, ties averaged, exactly as in the preregistered script."""
    labels = np.asarray(labels)
    comps = np.unique(labels)
    K = len(comps)
    masks = {c: (labels == c) for c in comps}
    exitos, rrs = [], []
    for i in range(len(labels)):
        sim = np.empty(K)
        for k, c in enumerate(comps):
            m = masks[c].copy()
            m[i] = False
            sim[k] = J[i, m].mean() if m.any() else -1.0
        mio = sim[np.searchsorted(comps, labels[i])]
        mejores = int((sim > mio).sum())
        empates = int((sim == mio).sum()) - 1
        r = mejores + 1 + empates / 2
        exitos.append(1 - (r - 1) / (K - 1))
        rrs.append(1 / r)
    return float(np.mean(exitos)), float(np.mean(rrs))


def con_nulo(labels, firmas, n_perm=N_PERM, semilla=ai.SEMILLA):
    J = jaccard_matrix(firmas)
    s_obs, m_obs = recuperacion(J, labels)
    rnd = random.Random(semilla)
    nulos, peor_s, peor_m = [], 0, 0
    for _ in range(n_perm):
        p = list(labels)
        rnd.shuffle(p)
        s, m = recuperacion(J, p)
        nulos.append(s)
        peor_s += s >= s_obs
        peor_m += m >= m_obs
    nulos.sort()
    return {"success": s_obs, "mrr": m_obs, "n": len(labels), "k": len(set(labels)),
            "p_success": (peor_s + 1) / (n_perm + 1), "p_mrr": (peor_m + 1) / (n_perm + 1),
            "nulo": float(np.mean(nulos)),
            "ic95": (nulos[int(.025 * n_perm)], nulos[int(.975 * n_perm)])}


def primero(J, labels):
    """Top-1: share of runs whose own compound ranks first (ties split credit). Added 9 Dec 2026."""
    labels = np.asarray(labels)
    comps = np.unique(labels)
    out = []
    for i in range(len(labels)):
        otros = np.arange(len(labels)) != i
        sim = np.array([J[i, (labels == c) & otros].mean() for c in comps])
        mio = sim[np.searchsorted(comps, labels[i])]
        out.append(0.0 if (sim > mio).any() else 1 / int((sim == mio).sum()))
    return float(np.mean(out))


def de_carpeta(carpeta):
    etq, fir, desc = ai.cargar(carpeta)
    return etq, fir, desc


def de_nombres_reales():
    """The CPU batches: real drug name + RDKit canonical (aromatic) SMILES, turn wrapper."""
    etq, fir, desc = [], [], {}
    ficheros = sorted(glob.glob('results/2026120*_atxn2_screen.json')) + [
        'results/20261204-232136_sweep_k562.json', 'results/20261204-201221_sweep_k562.json']
    for f in ficheros:
        d = json.load(open(f, encoding='utf-8'))
        for r in (d if isinstance(d, list) else d['corridas']):
            txt = r.get('salida')
            mal = ai.degenerada(txt) if txt else 'vacia'
            if mal:
                desc[mal] = desc.get(mal, 0) + 1
                continue
            f_ = ai.firma(txt)
            if not f_:
                desc['firma_corta'] = desc.get('firma_corta', 0) + 1
                continue
            etq.append(r['compuesto'])
            fir.append(f_)
    return etq, fir, desc


def informe(nombre, etq, fir, desc, nota=''):
    if len(etq) < 4:
        print(f'{nombre}: only {len(etq)} usable runs'); return
    r = con_nulo(etq, fir)
    print(f'{nombre}  ({r["n"]} runs, {r["k"]} compounds, discarded {desc or "none"})')
    print(f'   Success {r["success"]:.3f}  (null {r["nulo"]:.3f}, CI95 {r["ic95"][0]:.3f}-{r["ic95"][1]:.3f})'
          f'  p={r["p_success"]:.4f}   MRR {r["mrr"]:.3f}  p={r["p_mrr"]:.4f}')
    print(f'   top-1 {primero(jaccard_matrix(fir), etq):.3f}  (own compound ranked first; chance {1 / r["k"]:.3f})')
    if nota:
        print(f'   {nota}')
    print()
    return r


if __name__ == '__main__':
    print('IDENTITY OUTSIDE THE PREREGISTERED BATCH (signature = first 200 signed mentions)\n')
    e, f, d = de_carpeta('results/identity')
    informe('B1  10 compounds, CID + Kekule, tahoe+k562 (the preregistered one)', e, f, d)
    e, f, d = de_carpeta('results/chemistry_nolit')
    informe('B4  24 compounds, CID + Kekule, tahoe (sealed replication list)', e, f, d)
    e, f, d = de_carpeta('results/chemistry_bf16/chemistry')
    informe('B5  12 compounds in 6 near-identical pairs, CID + Kekule, tahoe', e, f, d)
    e, f, d = de_nombres_reales()
    informe('CPU 4 compounds, REAL NAME + RDKit canonical (aromatic) SMILES, tahoe+k562', e, f, d,
            nota='chance is 0.5 with 4 labels, and replicates of one compound came out of the '
                 'same generation call: adjacency is not controlled here.')
