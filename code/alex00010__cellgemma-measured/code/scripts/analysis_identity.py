"""Preregistered analysis of `preregistrations/compound-identity.md`.

Question: does the signature that CellGemma predicts identify the compound that caused it?
Retrieval framework of Chem2Gen-Bench (arXiv 2606.21109): normalized Success + MRR,
with a null by LABEL PERMUTATION keeping the similarities fixed.

  python scripts/analysis_identity.py                 # analyzes results/identity/
  python scripts/analysis_identity.py --smoke        # validates itself, on synthetic data

Written BEFORE generating any run. Do not touch the thresholds after seeing real data.
"""
import json, glob, re, random, statistics, sys, os

SEMILLA    = 20261205
N_PERM     = 10000
TOP_K           = 200       # signature = the first 200 genes with their sign
DISTINTOS_MIN   = 0.5       # fewer than half distinct genes = it really repeats
MINIMO_TOKENS   = 40
UMBRAL_UTIL     = 0.65      # declarado en el preregistro
TOKEN_RE = re.compile(r"([+-])([A-Za-z0-9][A-Za-z0-9\-\._]{1,20})")


def degenerada(txt, termino=None):
    """REAL degenerate loop = the model repeats genes, not that it alternates signs.

    Amendment of 05/12 22:45: the alternation criterion was WRONG. In the tahoe protocol the
    model interleaves up and down by rank, so alternation = 1,00 is NORMAL
    (1.778 distinct genes out of 2.048 in the first bf16 run). With the old criterion the 80 runs
    of the study would have been thrown out, and on the old data it dropped 10 that were good,
    all of panobinostat among them.
    """
    par = TOKEN_RE.findall(txt or "")
    if len(par) < MINIMO_TOKENS:
        return "vacia"
    genes = [g for _s, g in par]
    if len(set(genes)) / len(genes) < DISTINTOS_MIN:
        return "repite_genes"
    return None


def firma(txt, topk=TOP_K):
    """The first `topk` genes emitted, WITH their sign and without repeating a gene.

    With sign and by rank, not the whole set: on the old data it separates 17x (0,212 inside
    versus 0,013 outside) against 3,5x for the complete set, and also it does not depend on the token
    cap, because generation goes left to right and the first 200 genes are the
    same whether it is cut at 1.024 or 4.096.
    """
    vistos, out = set(), []
    for s, g in TOKEN_RE.findall(txt or ""):
        g = g.upper()
        if g in vistos:
            continue
        vistos.add(g); out.append(s + g)
        if len(out) >= topk:
            break
    return set(out) if len(out) >= topk * 0.5 else set()


def jaccard(a, b):
    return len(a & b) / len(a | b) if (a | b) else 0.0


def recuperacion(etiquetas, firmas):
    """For each run: ranks the compounds by mean similarity with the OTHER replicates
    of each one (never with itself) and returns (Success, MRR) with ties averaged."""
    comps = sorted(set(etiquetas))
    K = len(comps)
    exitos, rrs = [], []
    for i in range(len(firmas)):
        sim = {}
        for c in comps:
            otras = [j for j in range(len(firmas)) if etiquetas[j] == c and j != i]
            sim[c] = statistics.mean(jaccard(firmas[i], firmas[j]) for j in otras) if otras else -1.0
        mio = sim[etiquetas[i]]
        mejores = sum(1 for c in comps if sim[c] > mio)
        empates = sum(1 for c in comps if sim[c] == mio) - 1
        r = mejores + 1 + empates / 2          # rank with ties averaged
        exitos.append(1 - (r - 1) / (K - 1))
        rrs.append(1 / r)
    return statistics.mean(exitos), statistics.mean(rrs)


def con_nulo(etiquetas, firmas, n_perm=N_PERM, semilla=SEMILLA):
    rnd = random.Random(semilla)
    s_obs, m_obs = recuperacion(etiquetas, firmas)
    peor_s = peor_m = 0
    nulos_s = []
    for _ in range(n_perm):
        p = etiquetas[:]; rnd.shuffle(p)
        s, m = recuperacion(p, firmas)
        nulos_s.append(s)
        peor_s += (s >= s_obs); peor_m += (m >= m_obs)
    nulos_s.sort()
    return {"success": s_obs, "mrr": m_obs,
            "p_success": (peor_s + 1) / (n_perm + 1), "p_mrr": (peor_m + 1) / (n_perm + 1),
            "nulo_success": statistics.mean(nulos_s),
            "nulo_ic95": (nulos_s[int(.025 * n_perm)], nulos_s[int(.975 * n_perm)])}


def veredicto(r):
    if r["p_success"] >= 0.05:
        return "does NOT use the drug: it writes its prior (a clean negative result)"
    if r["success"] < UMBRAL_UTIL:
        return f"real but small chemistry signal (Success {r['success']:.3f} < {UMBRAL_UTIL}): no use for screening"
    return "usable chemistry signal: it makes sense to rethink a screen with replicates"


def cargar(carpeta, tope=None):
    """cap: if given, discards every run with a different max_new_tokens (see amendment 10 of the
    preregistration: the cap got mixed once and would have contaminated the degenerate filter).
    By default it takes the majority cap of the folder and warns if they are not all equal."""
    ficheros = sorted(glob.glob(os.path.join(carpeta, "r_*.json")))
    if tope is None and ficheros:
        topes = {}
        for f in ficheros:
            try:
                k = json.load(open(f, encoding="utf-8")).get("max_new_tokens")
            except Exception:
                k = None
            topes[k] = topes.get(k, 0) + 1
        tope = max(topes, key=lambda k: topes[k])
        if len(topes) > 1:
            print(f"WARNING: there are {len(topes)} distinct caps in the folder {topes}; "
                  f"keeping {tope} and dropping the rest.")
    etq, fir, descartes = [], [], {}
    for f in ficheros:
        d = json.load(open(f, encoding="utf-8"))
        if tope is not None and d.get("max_new_tokens") != tope:
            descartes["otro_tope"] = descartes.get("otro_tope", 0) + 1
            continue
        mal = degenerada(d.get("salida"), d.get("termino"))
        if mal:
            descartes[mal] = descartes.get(mal, 0) + 1
            continue
        etq.append(d["compuesto"]); fir.append(firma(d["salida"]))
    return etq, fir, descartes


def prueba():
    """Validation on synthetic data: it has to sing signal when there is one and stay silent when there is not."""
    rnd = random.Random(1)
    universo = [f"G{i}" for i in range(4000)]
    for nombre, compartido in (("NO signal", 0), ("senal debil", 12), ("senal fuerte", 90)):
        etq, fir = [], []
        for c in range(10):
            nucleo = set(rnd.sample(universo, compartido)) if compartido else set()
            for _ in range(6):
                etq.append(f"c{c}")
                fir.append(nucleo | set(rnd.sample(universo, 200 - compartido)))
        r = con_nulo(etq, fir, n_perm=500, semilla=7)
        print(f"  {nombre:14s} Success {r['success']:.3f} (null {r['nulo_success']:.3f}) "
              f"p={r['p_success']:.4f}  MRR {r['mrr']:.3f}  -> {veredicto(r)}")
    print("\n  Expected: no signal ~0,5 and high p; weak significant but below 0,65;")
    print("  strong above 0,65. If it does not come out like that, the analysis is wrong, not the data.")


if __name__ == "__main__":
    if "--smoke" in sys.argv:
        print("VALIDACION EN SINTETICO\n"); prueba(); sys.exit()
    carpeta = "results/identity"
    etq, fir, desc = cargar(carpeta)
    if not etq:
        sys.exit(f"no runs in {carpeta}")
    from collections import Counter
    print(f"{len(etq)} usable runs · discarded: {desc or 'none'}")
    print("by compound:", dict(Counter(etq)))
    r = con_nulo(etq, fir)
    print(f"\nSuccess {r['success']:.3f}  (null {r['nulo_success']:.3f}, "
          f"IC95 {r['nulo_ic95'][0]:.3f}-{r['nulo_ic95'][1]:.3f})  p={r['p_success']:.4f}")
    print(f"MRR     {r['mrr']:.3f}   p={r['p_mrr']:.4f}")
    print(f"\nVEREDICTO: {veredicto(r)}")


# =============================================================================================
# Amendment of 05/12 22:35 (section 7 of the preregistration): reading of phase B without a ceiling.
# =============================================================================================
def caida_por_celula(regs, n_boot=10000, semilla=SEMILLA):
    """drop = (S_same - S_swapped) / (S_same - S_others), compound as the unit.

    0 = swapping the baseline cell does not alter the signature (the model clings to the drug text).
    1 = swapping the cell is as big as swapping the compound.
    """
    import itertools
    por = {}
    for r in regs:
        if degenerada(r.get("salida"), r.get("termino")):
            continue
        f = firma(r["salida"])
        if f:
            por.setdefault((r["compuesto"], r["condicion"]), []).append(f)
    comps = sorted({c for c, _ in por})
    filas = []
    for c in comps:
        normal = por.get((c, "normal"), [])
        cambi  = por.get((c, "cell_swapped"), [])
        otros  = [f for (c2, cd), fs in por.items() if c2 != c and cd == "normal" for f in fs]
        if len(normal) < 2 or not cambi or not otros:
            continue
        s_mis = statistics.median(jaccard(a, b) for a, b in itertools.combinations(normal, 2))
        s_cam = statistics.median(jaccard(a, b) for a in normal for b in cambi)
        s_otr = statistics.median(jaccard(a, b) for a in normal for b in otros)
        if s_mis - s_otr <= 0:
            continue                      # no margin: that compound is not informative
        filas.append({"compuesto": c, "s_misma": s_mis, "s_cambiada": s_cam, "s_otros": s_otr,
                      "caida": (s_mis - s_cam) / (s_mis - s_otr)})
    if not filas:
        return None
    rnd = random.Random(semilla)
    punto = statistics.mean(f["caida"] for f in filas)
    boot = sorted(statistics.mean(rnd.choice(filas)["caida"] for _ in filas) for _ in range(n_boot))
    return {"caida": punto, "ic95": (boot[int(.025 * n_boot)], boot[int(.975 * n_boot)]),
            "n_compuestos": len(filas), "filas": filas}


def lectura_caida(r):
    c = r["caida"]
    if c < 0.2:  return "the baseline cell barely intervenes: the drug text rules"
    if c > 0.6:  return "the cell weighs as much as the drug"
    return "both count"
