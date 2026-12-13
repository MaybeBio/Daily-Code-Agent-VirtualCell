"""Preregistered analysis of `preregistrations/cell-swapped.md`.

THE QUESTION. The discordant genes test came out positive: when choosing which genes to name, the
model follows the control's expression over and above the mean change of its decoder. The
window check left the remainder at +0,94 pt outside the prompt. And that remainder admits two
readings that that design does not separate:

  1. IT READS YOUR CELL: it uses the control expression you gave it.
  2. IT KNOWS WHICH GENES TEND TO BE HIGH: a highly expressed gene in K562 tends to be so in general
     (ribosomes, housekeeping) and the model may have learned it during training.

The only thing that separates them is swapping the baseline cell while keeping the compound, which is exactly
what the bf16 identity study does: the same perturbations with a tahoe baseline
(`normal` condition) and with a k562 baseline (`cell_swapped`).

THE STATISTIC. For each cell X, A(X) and B(X) are built with the rule of
`control_discordant_v2.py` (cutoff 0,75) using the CTRL and the mean_delta_global of X, and they are
restricted to the genes annotated in BOTH cells. For each run, which is the unit:

    d(X) = fraction of A(X) it names - fraction of B(X) it names
    delta = d(its cell) - d(the other)

delta > 0 = the run looks more like the profile of the cell it was given. If the model only
knew which genes tend to be high, the two profiles would give it the same thing and delta would be 0.

THE CRITERION, written before the data: delta > 0 with sign p < 0,05 -> it uses the control
expression you give it. If it does not separate from 0 -> it is general knowledge and that must be said.

POSITIVE CONTROL. `--smoke` validates the statistic on synthetic runs: it has to sing
when the signal is set by hand, STAY SILENT when the genes come from the set shared
by both cells (which is precisely the confounder to be ruled out) and stay silent at random.

Usage:
  python -I scripts/analysis_cell_swapped.py --smoke          # positive control, without touching data
  python -I scripts/analysis_cell_swapped.py --dry-run            # plumbing and exclusions, WITHOUT the number
  python -I scripts/analysis_cell_swapped.py                   # the analysis, with the 100 runs
  python -I scripts/analysis_cell_swapped.py --stop-before "dated reason"
"""
import json, math, os, re, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analysis_identity as ai

TOKEN_RE = re.compile(r"([+-])([A-Za-z0-9._:-]+)")   # the one from the discordant test
CARPETA = "results/identity"
CORRIDAS_PREVISTAS = 100
CUT = 0.75
MIN_GENES = 50            # preregistered: runs with fewer recognizable genes, out
N_BOOT = 10000
SEMILLA = 20261206
CELULA_DE = {"normal": "tahoe", "cell_swapped": "k562"}


# --- the discordant sets of each cell ------------------------------------------------
def conjuntos(ds, modelo="model"):
    """(A, B, live_universe) of cell ds, with the rule of control_discordant_v2."""
    ca = json.load(open(os.path.join(modelo, "controls_sample.json"), encoding="utf-8"))[ds]
    md = json.load(open(os.path.join(modelo, "decoders", ds, "mean_delta_global.json"),
                        encoding="utf-8"))
    md = {k.upper(): float(v) for k, v in md.get("mean_delta_global", md).items()}
    genes = [g.upper() for g in ca["genes"]]
    ctrl = np.array(ca["cells"][0]["expression"], dtype=np.float32)   # the prompt's baseline
    vivos = [g for i, g in enumerate(genes) if ctrl[i] > 0]
    e = {g: float(ctrl[i]) for i, g in enumerate(genes)}
    m = {g: abs(md.get(g, 0.0)) for g in vivos}
    pe = {g: k / len(vivos) for k, g in enumerate(sorted(vivos, key=lambda x: e[x]))}
    pm = {g: k / len(vivos) for k, g in enumerate(sorted(vivos, key=lambda x: m[x]))}
    A = {g for g in vivos if pe[g] >= CUT and pm[g] <= 1 - CUT}
    B = {g for g in vivos if pe[g] <= 1 - CUT and pm[g] >= CUT}
    return A, B, set(genes), pe


def perfiles(modelo="model"):
    """A/B of the two cells, restricted to the genes annotated in both."""
    bruto = {ds: conjuntos(ds, modelo) for ds in ("tahoe", "k562")}
    comun = bruto["tahoe"][2] & bruto["k562"][2]
    P = {ds: (A & comun, B & comun) for ds, (A, B, _u, _p) in bruto.items()}
    info = {ds: {"A_bruto": len(A), "B_bruto": len(B), "A": len(P[ds][0]), "B": len(P[ds][1])}
            for ds, (A, B, _u, _p) in bruto.items()}
    info["comun"] = len(comun)
    info["A_compartido"] = len(P["tahoe"][0] & P["k562"][0])
    info["B_compartido"] = len(P["tahoe"][1] & P["k562"][1])
    # the confounder: genes in the top expression quartile in BOTH cells ("tend to be high")
    pe_t, pe_k = bruto["tahoe"][3], bruto["k562"][3]
    altos = {g for g in comun if pe_t.get(g, 0) >= CUT and pe_k.get(g, 0) >= CUT}
    info["altos_en_las_dos"] = len(altos)
    return P, comun, info, altos


# --- statistics by hand (there is no scipy in the environment) -------------------------------------------
def signo(difs):
    mas = sum(d > 0 for d in difs); menos = sum(d < 0 for d in difs); n = mas + menos
    if not n:
        return mas, n, 1.0
    p = min(1.0, 2 * sum(math.comb(n, k) for k in range(min(mas, menos) + 1)) / 2 ** n)
    return mas, n, p


def wilcoxon(difs):
    nz = [d for d in difs if d]
    if not nz:
        return 1.0
    orden = sorted(range(len(nz)), key=lambda i: abs(nz[i]))
    rg = [0.0] * len(nz); i = 0
    while i < len(orden):
        j = i
        while j + 1 < len(orden) and abs(nz[orden[j + 1]]) == abs(nz[orden[i]]):
            j += 1
        for k in range(i, j + 1):
            rg[orden[k]] = (i + j + 2) / 2
        i = j + 1
    n = len(nz); w = sum(rg[i] for i in range(n) if nz[i] > 0)
    sd = (n * (n + 1) * (2 * n + 1) / 24) ** .5
    return math.erfc(abs((w - n * (n + 1) / 4) / sd) / 2 ** .5) if sd else 1.0


def resumen(etiq, difs, semilla=SEMILLA):
    mas, n, ps = signo(difs)
    rng = np.random.default_rng(semilla)
    bs = [float(np.mean(rng.choice(difs, len(difs), replace=True))) for _ in range(N_BOOT)]
    lo, hi = np.percentile(bs, [2.5, 97.5])
    r = {"etiqueta": etiq, "n": len(difs), "a_favor": mas, "con_signo": n, "p_signo": ps,
         "p_wilcoxon": wilcoxon(difs), "media_pt": 100 * float(np.mean(difs)),
         "ic95_pt": [100 * float(lo), 100 * float(hi)],
         "mediana_pt": 100 * float(np.median(difs))}
    print(f"  {etiq:<32} n={r['n']:3d} · delta>0 in {mas}/{n} (sign p={ps:.3g})"
          f" · Wilcoxon p={r['p_wilcoxon']:.3g} · mean {r['media_pt']:+.2f} pt"
          f" (CI95 {r['ic95_pt'][0]:+.2f} to {r['ic95_pt'][1]:+.2f}) · median {r['mediana_pt']:+.2f}")
    return r


# --- delta of one run -----------------------------------------------------------------------
def delta_de(vistos, ds, P):
    otra = "k562" if ds == "tahoe" else "tahoe"
    def d(x):
        A, B = P[x]
        return len(vistos & A) / len(A) - len(vistos & B) / len(B)
    return d(ds) - d(otra), d(ds), d(otra)


def carga(carpeta, P, comun):
    """Returns (usable, discards). Preregistered exclusions, without looking at truncation."""
    usables, desc = [], {}
    for f in sorted(os.listdir(carpeta)):
        if not f.startswith("r_") or not f.endswith(".json"):
            continue
        d = json.load(open(os.path.join(carpeta, f), encoding="utf-8"))
        mal = ai.degenerada(d.get("salida"), d.get("termino"))
        if mal:
            desc[mal] = desc.get(mal, 0) + 1
            continue
        vistos = {g.upper() for _s, g in TOKEN_RE.findall(d.get("salida") or "")}
        reconocibles = vistos & comun
        if len(reconocibles) < MIN_GENES:
            desc["pocos_genes"] = desc.get("pocos_genes", 0) + 1
            continue
        ds = d.get("dataset") or CELULA_DE.get(d.get("condicion"))
        if ds not in P:
            desc["celula_desconocida"] = desc.get("celula_desconocida", 0) + 1
            continue
        if CELULA_DE.get(d.get("condicion")) != ds:
            desc["condicion_incoherente"] = desc.get("condicion_incoherente", 0) + 1
            continue
        dl, dp, da = delta_de(reconocibles, ds, P)
        usables.append({"fichero": f, "compuesto": d.get("compuesto"),
                        "condicion": d["condicion"], "celula": ds, "genes": len(reconocibles),
                        "d_propia": dp, "d_ajena": da, "delta": dl})
    return usables, desc


# --- control positivo ---------------------------------------------------------------------------
def prueba():
    """Three synthetic scenarios. The middle one is the confounder that has to be ruled out."""
    P, comun, info, altos = perfiles()
    print("perfiles:", json.dumps(info, ensure_ascii=False))
    At, Bt = P["tahoe"]; Ak, Bk = P["k562"]
    generales = sorted(altos)          # highly expressed in BOTH cells
    fondo = sorted(comun)
    rng = np.random.default_rng(3)
    propios = {"tahoe": (sorted(At - Ak), sorted(Bt - Bk)), "k562": (sorted(Ak - At), sorted(Bk - Bt))}
    print(f"  only from tahoe: A {len(propios['tahoe'][0])} / B {len(propios['tahoe'][1])} · "
          f"only from k562: A {len(propios['k562'][0])} / B {len(propios['k562'][1])} · "
          f"A shared {len(At & Ak)} · high in both {len(generales)}")
    print()
    for nombre, modo in (("at random", "azar"),
                         ("conocimiento general", "general"),
                         ("reads its cell", "propia")):
        difs = []
        for i in range(60):
            ds = "tahoe" if i % 2 == 0 else "k562"
            if modo == "azar":
                vis = set(rng.choice(fondo, 300, replace=False))
            elif modo == "general":
                vis = set(rng.choice(generales, min(300, len(generales)), replace=False))
            else:
                a, _b = propios[ds]
                vis = set(rng.choice(a, min(150, len(a)), replace=False))
                vis |= set(rng.choice(fondo, 150, replace=False))
            difs.append(delta_de(vis, ds, P)[0])
        resumen(nombre, difs, semilla=11)
    print()
    print("  Expected: 'random' and 'general knowledge' with high p and mean ~0;")
    print("  'reads its cell' clearly positive. If the middle one comes out significant, the")
    print("  statistic does not separate what it says it separates and the analysis is worthless.")


# --- principal -----------------------------------------------------------------------------------
def main():
    seco = "--dry-run" in sys.argv
    razon = None
    if "--stop-before" in sys.argv:
        i = sys.argv.index("--stop-before")
        razon = sys.argv[i + 1] if i + 1 < len(sys.argv) else ""
    P, comun, info, _altos = perfiles()
    print("DISCORDANT PROFILES (cutoff 0.75, restricted to the genes of the two cells)")
    for ds in ("tahoe", "k562"):
        v = info[ds]
        print(f"  {ds:6s} A {v['A']:4d} (bruto {v['A_bruto']}) · B {v['B']:4d} (bruto {v['B_bruto']})")
    print(f"  common genes {info['comun']} · A shared across cells {info['A_compartido']}"
          f" · B compartido {info['B_compartido']}")
    print()
    usables, desc = carga(CARPETA, P, comun)
    hechos = len([f for f in os.listdir(CARPETA) if f.startswith("r_") and f.endswith(".json")])
    from collections import Counter
    print(f"{hechos} runs in the folder · usable {len(usables)} · "
          f"discarded: {desc or 'none'}")
    print("  by condition:", dict(Counter(u["condicion"] for u in usables)))
    print(f"  recognizable genes per run: median "
          f"{int(np.median([u['genes'] for u in usables])) if usables else 0}")
    print()
    if seco:
        print("DRY RUN: the plumbing works and the statistic was NOT computed.")
        print("For the real analysis, without --dry-run, with the 100 runs.")
        return
    if hechos < CORRIDAS_PREVISTAS and razon is None:
        sys.exit(f"There are only {hechos} of {CORRIDAS_PREVISTAS} runs. The preregistration requires all "
                 f"100, or stopping earlier with --stop-before \"dated reason that is not having seen a "
                 f"resultado\". Para probar la fontaneria sin ver el numero: --dry-run")
    if razon:
        print(f"EARLY STOP at {hechos} runs. Reason: {razon}")
        print()
    print("MAIN (the run as the unit):")
    out = {"corridas_en_carpeta": hechos, "usables": len(usables), "descartes": desc,
           "perfiles": info, "parada_anticipada": razon,
           "principal": resumen("delta, all usable", [u["delta"] for u in usables])}
    print()
    print("SECONDARY, no decision power (only to see whether one condition moves everything):")
    out["secundario"] = [resumen(c, [u["delta"] for u in usables if u["condicion"] == c])
                         for c in ("normal", "cell_swapped")
                         if any(u["condicion"] == c for u in usables)]
    p = out["principal"]["p_signo"]; m = out["principal"]["media_pt"]
    print()
    if p < 0.05 and m > 0:
        ver = ("USES THE CONTROL EXPRESSION you give it: it is not just general knowledge about "
               "which genes are high.")
    elif p < 0.05 and m < 0:
        ver = ("NEGATIVE DELTA, significant: neither of the two hypotheses predicts it. It is "
               "published as an anomaly and not interpreted without a mechanistic explanation.")
    else:
        ver = ("NO evidence that it reads your cell: the effect of the discordant genes is "
               "general knowledge about which genes are high, plus naming what it carries "
               "written the prompt.")
    out["veredicto"] = ver
    print(f"VERDICT: {ver}")
    os.makedirs("results", exist_ok=True)
    json.dump({**out, "filas": usables}, open("results/cell_swapped.json", "w",
              encoding="utf-8"), ensure_ascii=False, indent=1)
    print("\n-> results/cell_swapped.json")


if __name__ == "__main__":
    if "--smoke" in sys.argv:
        print("POSITIVE CONTROL ON SYNTHETIC DATA (does not touch the runs)\n")
        prueba()
    else:
        main()
