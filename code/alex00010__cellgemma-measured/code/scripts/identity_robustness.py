"""Trying to knock down the most positive result of the repo: the identity of the compound.

WHAT IS STRESSED
----------------
`analysis_identity.py` gives Success 0.903 (p=1e-04) over 100 runs: the signature that CellGemma
writes identifies the compound it was given. It is the number most favorable to the model that
we have, and the third rule of the repo says to try to knock it down before reporting it. This makes the
five attacks that occur to someone who does not want to believe it:

  1. LENGTH. The failure that already appeared in the chemistry (`findings/chemistry-for-real.md`): the
     size of the signature correlated with the Jaccard (rho=+0.53) and ate the contrast. Here
     the signature is the first 200 genes, so in principle it does not vary; it is checked instead of
     assumed, and the correlation between size and similarity is measured with the replicates themselves.
  2. A COMPOUND THAT CARRIES THE LOAD. Success per compound and, above all, leaving one out:
     if it falls when the best is removed, it is not a property of the model.
  3. THE CUT OF 200. If 200 were a lucky number, the result would be the cut's.
  4. THE SIGN. The signature carries +/-. Without sign it is measured whether what identifies the compound is WHICH
     genes it names or WHERE it moves them TOWARD.
  5. MIXING CONDITIONS. The 100 runs are 60 with the tahoe cell and 40 with the swapped one.
     Each condition is given separately, because an aggregate number can hide the two.

CONTROLS
--------
- Negative, in each measure: the null by label permutation of the preregistration.
- Positive that covers THE AXIS OF THE STATISTIC (fourth rule of RESEARCH-LINE.md): the synthetic of
  `analysis_identity.prueba()`, where Success rises with the shared signal that is injected. Without
  it, a high Success is not distinguished from a statistic that always comes out high.
- Of correctness: the precomputed similarity matrix has to return EXACTLY the Success
  and the MRR of `analysis_identity.recuperacion`, which recomputes the Jaccards each time. If they do not
  match, what is wrong is this script.

Usage:  .venv/Scripts/python.exe -I scripts/identity_robustness.py
"""
import json, glob, os, random, re, statistics, sys
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # -I removes the script dir
import analysis_identity as ai

try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

CARPETA = 'results/identity'
SEMILLA = ai.SEMILLA


# ---------- recovery with the precomputed matrix (same rule, 100x faster) ----------
def matriz(firmas):
    n = len(firmas)
    M = [[0.0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            v = ai.jaccard(firmas[i], firmas[j])
            M[i][j] = M[j][i] = v
    return M


def recupera_M(etiquetas, M):
    comps = sorted(set(etiquetas))
    K = len(comps)
    if K < 2:
        return float('nan'), float('nan')
    porc = {c: [j for j, e in enumerate(etiquetas) if e == c] for c in comps}
    exitos, rrs = [], []
    for i in range(len(etiquetas)):
        sim = {}
        for c in comps:
            otras = [j for j in porc[c] if j != i]
            sim[c] = (sum(M[i][j] for j in otras) / len(otras)) if otras else -1.0
        mio = sim[etiquetas[i]]
        mejores = sum(1 for c in comps if sim[c] > mio)
        empates = sum(1 for c in comps if sim[c] == mio) - 1
        r = mejores + 1 + empates / 2
        exitos.append(1 - (r - 1) / (K - 1))
        rrs.append(1 / r)
    return statistics.mean(exitos), statistics.mean(rrs)


def con_nulo_M(etiquetas, M, n_perm=2000, semilla=SEMILLA):
    rnd = random.Random(semilla)
    s, m = recupera_M(etiquetas, M)
    peor = 0
    nul = []
    for _ in range(n_perm):
        p = etiquetas[:]; rnd.shuffle(p)
        sp, _mp = recupera_M(p, M)
        nul.append(sp); peor += (sp >= s)
    nul.sort()
    return {"success": s, "mrr": m, "p": (peor + 1) / (n_perm + 1),
            "nulo": statistics.mean(nul),
            "ic": (nul[int(.025 * n_perm)], nul[int(.975 * n_perm)])}


def spearman(x, y):
    def rangos(v):
        o = sorted(range(len(v)), key=lambda i: v[i])
        r = [0.0] * len(v); i = 0
        while i < len(o):
            j = i
            while j + 1 < len(o) and v[o[j + 1]] == v[o[i]]:
                j += 1
            med = (i + j + 2) / 2
            for k in range(i, j + 1):
                r[o[k]] = med
            i = j + 1
        return r
    a, b = rangos(x), rangos(y)
    n = len(a)
    ma, mb = sum(a) / n, sum(b) / n
    num = sum((a[i] - ma) * (b[i] - mb) for i in range(n))
    den = (sum((v - ma) ** 2 for v in a) * sum((v - mb) ** 2 for v in b)) ** .5
    return num / den if den else 0.0


# ---------- load, also keeping the condition and the size ----------
def cargar_todo(carpeta):
    out = []
    for f in sorted(glob.glob(os.path.join(carpeta, "r_*.json"))):
        d = json.load(open(f, encoding="utf-8"))
        if ai.degenerada(d.get("salida"), d.get("termino")):
            continue
        out.append({"comp": d["compuesto"], "cond": d.get("condicion", "?"),
                    "txt": d["salida"], "tok": d.get("tokens", 0)})
    return out


R = cargar_todo(CARPETA)
etq = [r["comp"] for r in R]
fir = [ai.firma(r["txt"]) for r in R]
print(f"{len(R)} usable runs · by condition {dict(Counter(r['cond'] for r in R))} · "
      f"{len(set(etq))} compounds")

# --- correctness control: the matrix has to give the same as the original script ---
M = matriz(fir)
s1, m1 = ai.recuperacion(etq, fir)
s2, m2 = recupera_M(etq, M)
print(f"\nCONTROL de correccion: original Success {s1:.6f} MRR {m1:.6f} · "
      f"matrix {s2:.6f} {m2:.6f} -> {'SAME' if abs(s1-s2) < 1e-12 and abs(m1-m2) < 1e-12 else 'DIFFERENT, bad script'}")

# --- positive control: the statistic has to MOVE with the injected signal ---
print("\nPositive CONTROL (synthetic: Success has to rise with the shared signal):")
rnd = random.Random(1)
universo = [f"G{i}" for i in range(4000)]
for nombre, compartido in (("no signal", 0), ("debil", 12), ("fuerte", 90)):
    e2, f2 = [], []
    for c in range(10):
        nucleo = set(rnd.sample(universo, compartido)) if compartido else set()
        for _ in range(6):
            e2.append(f"c{c}"); f2.append(nucleo | set(rnd.sample(universo, 200 - compartido)))
    r2 = con_nulo_M(e2, matriz(f2), n_perm=300, semilla=7)
    print(f"   {nombre:10s} Success {r2['success']:.3f} (null {r2['nulo']:.3f}) p={r2['p']:.4f}")

print("\n" + "=" * 92)
print("ATTACK 1 · LENGTH: if the signature size varied, it could be what identifies")
print("=" * 92)
tam = [len(f) for f in fir]
print(f"signature size: min {min(tam)} | median {statistics.median(tam):.0f} | max {max(tam)} | "
      f"exactamente 200: {sum(1 for t in tam if t == 200)} de {len(tam)}")
propio = []
for i in range(len(R)):
    otras = [j for j in range(len(R)) if etq[j] == etq[i] and j != i]
    propio.append(sum(M[i][j] for j in otras) / len(otras))
print(f"rho(signature size, similarity to its own replicates) = {spearman(tam, propio):+.3f}")
print(f"rho(tokens generated, similarity to its own replicates) = {spearman([r['tok'] for r in R], propio):+.3f}")
completas = [i for i in range(len(R)) if tam[i] == 200]
if 0 < len(completas) < len(R):
    sub = [[M[i][j] for j in completas] for i in completas]
    rc = con_nulo_M([etq[i] for i in completas], sub, n_perm=2000)
    print(f"only the {len(completas)} with a complete signature: Success {rc['success']:.3f} "
          f"(null {rc['nulo']:.3f}) p={rc['p']:.4f}")
else:
    print("all the signatures have the same size: length cannot identify anything here")

print("\n" + "=" * 92)
print("ATTACK 2 - A COMPOUND THAT CARRIES THE LOAD")
print("=" * 92)
porc = {}
for i, e in enumerate(etq):
    porc.setdefault(e, []).append(i)
comps = sorted(porc)
print("%-12s %5s %8s   %s" % ("compuesto", "n", "Success", "its mean Jaccard inside/outside"))
ex_i, _ = None, None
exito_por_corrida = {}
for c in comps:
    idx = porc[c]
    ex = []
    for i in idx:
        sim = {}
        for c2 in comps:
            otras = [j for j in porc[c2] if j != i]
            sim[c2] = sum(M[i][j] for j in otras) / len(otras) if otras else -1.0
        mio = sim[c]
        mej = sum(1 for k in comps if sim[k] > mio)
        emp = sum(1 for k in comps if sim[k] == mio) - 1
        r = mej + 1 + emp / 2
        ex.append(1 - (r - 1) / (len(comps) - 1))
    exito_por_corrida[c] = statistics.mean(ex)
    dentro = statistics.mean(M[i][j] for i in idx for j in idx if i != j)
    fuera = statistics.mean(M[i][j] for i in idx for j in range(len(R)) if etq[j] != c)
    print("%-12s %5d %8.3f   %.4f / %.4f" % (c, len(idx), exito_por_corrida[c], dentro, fuera))

print("\nleaving one out (Success of the remaining 9):")
peor = (1e9, None)
for c in comps:
    keep = [i for i in range(len(R)) if etq[i] != c]
    sub = [[M[i][j] for j in keep] for i in keep]
    s, _m = recupera_M([etq[i] for i in keep], sub)
    print(f"   without {c:<12} Success {s:.3f}")
    if s < peor[0]:
        peor = (s, c)
print(f"   -> the worst case is removing {peor[1]}: {peor[0]:.3f}")

print("\n" + "=" * 92)
print("ATTACK 3 · THE 200-GENE CUT")
print("=" * 92)
for k in (50, 100, 200, 400, 800):
    fk = [ai.firma(r["txt"], topk=k) for r in R]
    ok = [i for i in range(len(R)) if fk[i]]
    if len(ok) < 20:
        print(f"   top {k:4d}: only {len(ok)} runs get there, not measured"); continue
    Mk = matriz([fk[i] for i in ok])
    rk = con_nulo_M([etq[i] for i in ok], Mk, n_perm=2000)
    print(f"   top {k:4d} ({len(ok):3d} runs): Success {rk['success']:.3f} "
          f"(null {rk['nulo']:.3f}) p={rk['p']:.4f}  MRR {rk['mrr']:.3f}")

print("\n" + "=" * 92)
print("ATTACK 4 - THE SIGN: does it identify WHICH genes it names or WHERE it moves them TOWARD?")
print("=" * 92)
sin_signo = [set(g[1:] for g in f) for f in fir]
rs = con_nulo_M(etq, matriz(sin_signo), n_perm=2000)
print(f"   signature WITHOUT sign (only which genes): Success {rs['success']:.3f} "
      f"(null {rs['nulo']:.3f}) p={rs['p']:.4f}")
print(f"   signature WITH sign (the preregistered one): Success {s2:.3f}")

print("\n" + "=" * 92)
print("ATTACK 5 - MIXING CONDITIONS: the aggregate can hide two different things")
print("=" * 92)
for cond in sorted(set(r["cond"] for r in R)):
    idx = [i for i in range(len(R)) if R[i]["cond"] == cond]
    if len(idx) < 20:
        print(f"   {cond}: only {len(idx)} runs"); continue
    sub = [[M[i][j] for j in idx] for i in idx]
    rc = con_nulo_M([etq[i] for i in idx], sub, n_perm=2000)
    print(f"   {cond:<18} n={len(idx):3d}  Success {rc['success']:.3f} "
          f"(null {rc['nulo']:.3f}) p={rc['p']:.4f}")
print(f"   {'the 100 together':<18} n={len(R):3d}  Success {s2:.3f}")
