"""PREREGISTERED ANALYSIS of the ATXN2 screen. Written on 05/12/2026 at 20:50,
BEFORE any AUC existed: the GPU gate was still running and not a single
c_*.json had been saved. That is the whole point; if it is written afterwards, it is worthless.

WHY THE AUC THAT THE NOTEBOOK PRINTS IS NOT ENOUGH
--------------------------------------------------
1. Our 800 compounds come ONLY from the primary assay (AID 1745845). That assay measures a
   luciferase reporter, and its own counter-assays say that 671 of 2.145 actives also lower a generic
   CMV reporter, besides the two viability assays. That is: part
   of our "actives" are probably cytotoxic or general transcription inhibitors,
   not specific to ATXN2. Without that, a high AUC can mean "the model recognizes toxic
   compounds".
2. The confirmed actives of the original screen are dominated by TWO families (HSP90
   inhibitors and cardiac glycosides), with a huge transcriptional signature. A high AUC could come
   entirely from recognizing those two families. Hence the AUC leaving out one group at a time.
3. A compound can only be scored if the model NAMES ATXN2. Keeping only those is
   selection bias. That is why the abstention is declared and an analysis that includes it is run.
4. With correlated positives (same chemistry family), a confidence interval that treats
   each compound as independent comes out too narrow. Hence the bootstrap by scaffold.

Usage: python scripts/analysis_atxn2_screen.py [FOLDER_WITH_c_*.json]
CPU only.
"""
import glob, json, os, re, sys
import numpy as np

CARPETA = sys.argv[1] if len(sys.argv) > 1 else 'results/atxn2_screen_gate'
DIANA = 'ATXN2'
N_BOOT = 3000
SEMILLA = 20261205
TOKEN_RE = re.compile(r"([+-])([A-Za-z0-9._:-]+)")

# ---------- run filters (preregistered) ----------
def alternancia(t):
    s = [a for a, _ in TOKEN_RE.findall(t or '')]
    return 0.0 if len(s) <= 10 else sum(1 for a, b in zip(s, s[1:]) if a != b) / (len(s) - 1)

def monotona_sin_fin(t, tope_tokens, topado):
    """The second failure mode, found on 05/12: a very long list, all of the same sign,
    that never stops. Alternation does NOT catch it (comes out ~0), so it has to be filtered separately."""
    s = [a for a, _ in TOKEN_RE.findall(t or '')]
    return bool(topado) and len(s) > 400 and (s.count('+') / len(s) > 0.98 or s.count('-') / len(s) > 0.98)

def repetidos(t):
    """Fraction of DISTINCT genes. CORRECTED on 06/12 at 06:05: the criterion that was here
    (alternation >= 0,95 = 'alternating loop') is FALSE for this screen. `atxn2_screen.py` sends
    the prompt WITH the turn wrapper, and with the wrapper the model's normal output is a
    list ordered by magnitude with the two signs interleaved: alternation 1,000 is the WELL-formed
    run. Measured on the 19 pilot runs: the old filter dropped 8 (42 %), the right one
    none. The degenerate loop REPEATS genes."""
    g = [x.upper() for _s, x in TOKEN_RE.findall(t or '')]
    return len(set(g)) / len(g) if g else 0.0

def usable(r):
    t = r.get('salida', '')
    topado = r.get('stop_reason') == 'no_stop_token'
    if repetidos(t) < 0.5: return False, 'repeats genes'
    if monotona_sin_fin(t, r.get('max_new_tokens'), topado): return False, 'endless monotone'
    if not t.strip(): return False, 'vacia'
    return True, None

def rango_de(t, gen):
    """Rank of `gen` in its list, 1 = the first. First valid occurrence, like the demo."""
    vistos, arriba, abajo = set(), 0, 0
    for sg, g in TOKEN_RE.findall(t or ''):
        g = g.upper()
        if g in vistos: continue
        vistos.add(g)
        if sg == '+': arriba += 1
        else: abajo += 1
        if g == gen.upper():
            return sg, (abajo if sg == '-' else arriba)
    return None, None

# ---------- AUC y su incertidumbre ----------
def auc(pos, neg):
    if not pos or not neg: return None
    p, n = np.asarray(pos), np.asarray(neg)
    return float(((p[:, None] > n).sum() + 0.5 * (p[:, None] == n).sum()) / (len(p) * len(n)))

def boot_agrupado(filas, grupos, rng, n=N_BOOT):
    """Resamples whole GROUPS (scaffolds), not single compounds: if one chemistry family
    contributes many positives, its weight must vary as a block or the interval comes out falsely
    narrow."""
    by = {}
    for (s, a), g in zip(filas, grupos): by.setdefault(g, []).append((s, a))
    claves = list(by)
    out = []
    for _ in range(n):
        m = [x for k in rng.choice(claves, len(claves), replace=True) for x in by[k]]
        v = auc([s for s, a in m if a], [s for s, a in m if not a])
        if v is not None: out.append(v)
    return (float(np.percentile(out, 2.5)), float(np.percentile(out, 97.5))) if out else (None, None)

def esqueleto(smiles):
    try:
        from rdkit import Chem, RDLogger
        from rdkit.Chem.Scaffolds import MurckoScaffold
        RDLogger.DisableLog('rdApp.*')
        m = Chem.MolFromSmiles(smiles)
        return Chem.MolToSmiles(MurckoScaffold.GetScaffoldForMol(m)) if m else smiles
    except Exception:
        return smiles

# ---------- datos ----------
def main():
    muestra = json.load(open('results/atxn2_sample.json', encoding='utf-8'))
    meta = {c['cid']: c for c in muestra['compuestos']}
    fich = glob.glob(os.path.join(CARPETA, 'c_*.json'))
    if not fich:
        print(f"there are no results yet in {CARPETA}: the analysis is ready for when there are.")
        return
    regs = [json.load(open(f, encoding='utf-8')) for f in fich]
    print(f"runs: {len(regs)} of {len(meta)} compounds\n")

    desc = {}
    usables = []
    for r in regs:
        ok, por = usable(r)
        if ok: usables.append(r)
        else: desc[por] = desc.get(por, 0) + 1
    print("=== 1. FILTROS ===")
    for k, v in sorted(desc.items(), key=lambda x: -x[1]):
        print(f"  discarded for {k}: {v}")
    print(f"  usable: {len(usables)}")

    # --- abstention: does it name ATXN2 going down? ---
    fil, grup, puntuados, abst = [], [], [], {'does not name it': 0, 'names it going up': 0}
    for r in usables:
        sg, rk = rango_de(r.get('salida', ''), DIANA)
        if sg is None: abst['does not name it'] += 1; continue
        if sg == '+': abst['names it going up'] += 1; continue
        c = meta.get(r['cid'], {})
        fil.append((1.0 / rk, bool(r.get('activo', c.get('activo')))))
        grup.append(esqueleto(c.get('smiles', str(r['cid']))))
        puntuados.append({'cid': r['cid'], 'activo': bool(r.get('activo', c.get('activo')))})
    print("\n=== 2. ABSTENTION (selection bias, must be declared) ===")
    for k, v in abst.items(): print(f"  {k}: {v}")
    print(f"  puntuables: {len(fil)} de {len(usables)} ({100*len(fil)/max(len(usables),1):.1f} %)")
    if len(fil) < 20:
        print("\n  fewer than 20 scorable: the AUC is not interpretable. The ABSTENTION is the result.")
        return

    rng = np.random.default_rng(SEMILLA)
    pos = [s for s, a in fil if a]; neg = [s for s, a in fil if not a]
    v = auc(pos, neg)
    lo, hi = boot_agrupado(fil, grup, rng)
    print("\n=== 3. MAIN AUC (scorable only; bootstrap by Murcko scaffold) ===")
    print(f"  AUC = {v:.3f}   CI95 {lo:.3f} to {hi:.3f}   ({len(pos)} actives vs {len(neg)} inactives)")
    print(f"  distinct scaffolds: {len(set(grup))}")
    print(f"  {'BEATS the prespecified 0.55' if lo and lo > .55 else 'does NOT beat the prespecified 0.55'}")

    # --- 4. including the abstentions as the worst possible rank ---
    todos = list(fil) + [(0.0, bool(meta.get(r['cid'], {}).get('activo')))
                         for r in usables if rango_de(r.get('salida',''), DIANA)[0] != '-']
    v2 = auc([s for s, a in todos if a], [s for s, a in todos if not a])
    print("\n=== 4. SENSITIVITY: abstentions count as the worst rank ===")
    print(f"  AUC = {v2:.3f}  (if it drops a lot against the main one, the main AUC lives off the bias)")

    # --- 5. leaving out one scaffold at a time ---
    print("\n=== 5. LEAVING OUT ONE CHEMICAL FAMILY AT A TIME ===")
    grandes = sorted({g: grup.count(g) for g in set(grup)}.items(), key=lambda x: -x[1])[:5]
    for g, n in grandes:
        sub = [f for f, gg in zip(fil, grup) if gg != g]
        vv = auc([s for s, a in sub if a], [s for s, a in sub if not a])
        print(f"  without the scaffold of {n:3} compounds: AUC {vv:.3f}" if vv else f"  without {g[:30]}: no data")

    # --- 6. control gene panel: does ATXN2 stand out over an arbitrary gene? ---
    print("\n=== 6. CONTROL GENE PANEL (the acid test) ===")
    univ = {}
    for r in usables:
        for _s, g in TOKEN_RE.findall(r.get('salida', '')): univ[g.upper()] = univ.get(g.upper(), 0) + 1
    cands = [g for g, c in univ.items() if c >= max(10, len(usables) // 4) and g != DIANA]
    nulos = []
    for g in rng.choice(cands, min(60, len(cands)), replace=False) if cands else []:
        f2 = []
        for r in usables:
            sg, rk = rango_de(r.get('salida', ''), g)
            if sg == '-':
                f2.append((1.0 / rk, bool(meta.get(r['cid'], {}).get('activo'))))
        if len(f2) >= 20:
            vv = auc([s for s, a in f2 if a], [s for s, a in f2 if not a])
            if vv is not None: nulos.append(vv)
    if len(nulos) >= 10:
        nulos = np.array(nulos)
        pct = float((nulos >= v).mean())
        print(f"  {len(nulos)} genes control: AUC mediano {np.median(nulos):.3f}, "
              f"range {nulos.min():.3f}-{nulos.max():.3f}")
        print(f"  ATXN2 ({v:.3f}) is above {100*(1-pct):.0f} % of them  ->  empirical p = {pct:.3f}")
        print(f"  {'ATXN2 STANDS OUT over an arbitrary gene' if pct < .05 else 'ATXN2 does NOT stand out: the AUC is not specific to ATXN2'}")
    else:
        print("  not enough scorable control genes yet")

    # --- 7. counter-assays: is the AUC about ATXN2 or about cytotoxicity? ---
    # Added on 05/12/2026 at 21:00, also BEFORE any result existed.
    # Reason (cross_counterassays.py): of our 400 actives, 122 are CYTOTOXIC and 57 lower
    # a generic reporter; of the 400 inactives, ZERO are cytotoxic. A model that only
    # detected "this compound kills the cell" would get a high AUC without knowing anything about ATXN2.
    import os as _os
    ruta = 'results/counterassay_labels.json'
    if not _os.path.exists(ruta):
        print("\n=== 7. COUNTER-ASSAYS: counterassay_labels.json missing (run cross_counterassays.py) ===")
        return
    et = json.load(open(ruta, encoding='utf-8'))
    esp, tox = set(et['especificos']), set(et['citotoxicos_activos'])
    print("\n=== 7. COUNTER-ASSAYS: separating ATXN2 from cytotoxicity ===")
    def auc_sub(quedarse):
        f2 = [(s, a) for (s, a), r in zip(fil, puntuados) if quedarse(r)]
        return auc([s for s, a in f2 if a], [s for s, a in f2 if not a]), len(f2)
    v_esp, n_esp = auc_sub(lambda c: (not c['activo']) or c['cid'] in esp)
    v_sin, n_sin = auc_sub(lambda c: (not c['activo']) or c['cid'] not in tox)
    v_tox, n_tox = auc_sub(lambda c: (not c['activo']) or c['cid'] in tox)
    print(f"  only SPECIFIC actives vs inactives:   AUC {v_esp:.3f} (n={n_esp})" if v_esp else "  specific: too few data")
    print(f"  dropping the cytotoxics:               AUC {v_sin:.3f} (n={n_sin})" if v_sin else "")
    print(f"  ONLY the cytotoxics vs inactives:      AUC {v_tox:.3f} (n={n_tox})" if v_tox else "")
    if v_esp and v_tox:
        print(f"\n  reading: if the cytotoxic one ({v_tox:.3f}) is much larger than the specific one"
              f" ({v_esp:.3f}),\n  the model is detecting toxicity, not ATXN2. The number worth"
              " publishing is the one for the SPECIFIC ones.")

if __name__ == '__main__':
    main()
