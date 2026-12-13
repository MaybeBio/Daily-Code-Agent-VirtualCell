#!/usr/bin/env python
"""How much of the final number is YOUR cell and how much is the rank in the list?

Step 2 of RESEARCH-LINE.md. What we know from before: stage 2 does not see the gene (12 inputs, 2,699
parameters) and the only thing that enters from your experiment is `control_expression`, a single number per
gene. From `findings/decoder-blind-to-the-gene.md`: the effect of the baseline is SUBLINEAR (multiplying the baseline
by 5.6 does not multiply the response by 5.6, but by 0.12). Here the number is put: of the
variation of the final delta between the genes of a run, what fraction is set by the baseline and what
fraction by the rank.

HOW. Within a run, the task and the two list lengths are constant, so the
delta of a gene is a function of two things: its position R = (up/down, rank) and its baseline B.
The Hoeffding split (two-factor ANOVA) is done over the COMPLETE grid R x B, with the
two marginals INDEPENDENT: the positions that the run really emitted, and a sample of
the real baselines of those same genes.

  V_total = V_rank + V_baseline + V_interaction       (exact identity on a complete grid)

Crossing the two marginals instead of using the observed pairs is on purpose: in the run, the
rank and the baseline go together (the model names first what is most expressed), and with the
observed pairs it would not be possible to separate what each one does. The grid asks another question, the one that matters:
if that gene had had another baseline, how much would the number change.

CRITERION written before seeing it (RESEARCH-LINE.md, step 2): *the two percentages add up with a residual
< 10 %*. The residual is exactly the interaction. If it comes out large, the split cannot be
told as two percentages and that has to be said.

POSITIVE CONTROL (rule 2 of the line): the same estimator over two response functions of
known response -- a pure additive one (interaction 0) and a pure product (almost all interaction). If it does not
recover them, the number below is no good.

Usage:  python -I scripts/variance_split.py [runs_folder] [model]
"""
import glob, json, os, sys
import numpy as np
import torch

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from probe_decoder import carga, OH
from verify_real_sign import celula, TOKEN_RE

N_BASALES = 256          # muestra de la marginal de basales; la rejilla es posiciones x esto
SEMILLA = 20261206
LIMITE_RESIDUO = 0.10    # the criterion of step 2


def hoeffding(D):
    """Exact variance split of a complete grid D[position, baseline].

    With uniform weights on the two independent marginals, the two-factor ANOVA
    decomposition is orthogonal and the identity V = V_r + V_b + V_int holds with no numerical residual.
    """
    m = D.mean()
    fila = D.mean(axis=1) - m          # efecto de la posicion
    col = D.mean(axis=0) - m           # baseline effect
    v_tot = float(((D - m) ** 2).mean())
    v_r = float((fila ** 2).mean())
    v_b = float((col ** 2).mean())
    return v_tot, v_r, v_b, v_tot - v_r - v_b


def rejilla(dec, posiciones, basales, lote=200000):
    """D[i, j] = delta that the decoder gives to position i with baseline j."""
    P = np.asarray(posiciones, dtype=np.float32)      # (n_p, 12)
    B = np.asarray(basales, dtype=np.float32)         # (n_b,)
    n_p, n_b = len(P), len(B)
    F = np.repeat(P, n_b, axis=0)
    C = np.tile(B, n_p)
    out = np.empty(n_p * n_b, dtype=np.float64)
    with torch.no_grad():
        for a in range(0, len(out), lote):
            b = min(a + lote, len(out))
            out[a:b] = dec(torch.from_numpy(F[a:b]), torch.from_numpy(C[a:b])).numpy().flatten()
    return out.reshape(n_p, n_b)


def corridas(carpeta, ds, genes, base, rnd):
    """-> per run: (positions of the up genes, of the down genes, baselines of those genes)."""
    idx = {g: i for i, g in enumerate(genes)}
    salida = []
    for f in sorted(glob.glob(os.path.join(carpeta, "r_*.json"))):
        d = json.load(open(f, encoding="utf-8"))
        if d.get("dataset") and d["dataset"] != ds:     # same trap as in reliable_cut.py
            continue
        up, dn = [], []
        for s, g in TOKEN_RE.findall(d.get("salida") or ""):
            g = g.upper()
            if g in idx:
                (up if s == "+" else dn).append(g)
        if len(up) + len(dn) < 20:
            continue
        nu, nd = float(len(up)), float(len(dn))
        p_up = [[1.0, float(r), nu, nd] + OH for r in range(len(up))]
        p_dn = [[0.0, float(r), nu, nd] + OH for r in range(len(dn))]
        bas = np.array([base[idx[g]] for g in up + dn], dtype=np.float64)
        salida.append((p_up, p_dn, bas))
    return salida


def mide(dec, cs, n_basales=N_BASALES, semilla=SEMILLA, marginal=None):
    """Mean split per run, in three cuts: everything, only up genes, only down genes.

    `marginal`: if given, THAT sample of baselines is used instead of the baselines of the genes that the
    run named. It serves as a control: to see whether the baseline counts for little because the decoder does not use it
    or because the genes that the model names all have similar baselines.
    """
    rnd = np.random.default_rng(semilla)
    acum = {k: [] for k in ("todo", "subidos", "bajados")}
    escala, recorridos = [], []
    for p_up, p_dn, bas in cs:
        fuente = bas if marginal is None else marginal
        b = fuente if len(fuente) <= n_basales else rnd.choice(fuente, n_basales, replace=False)
        for etiq, pos in (("todo", p_up + p_dn), ("subidos", p_up), ("bajados", p_dn)):
            if len(pos) < 2:
                continue
            D = rejilla(dec, pos, b)
            v, vr, vb, vi = hoeffding(D)
            if v <= 0:
                continue
            acum[etiq].append((vr / v, vb / v, vi / v))
            if etiq == "todo":
                escala.append(np.median(np.abs(D)))
                # range of each marginal effect, in delta units: how much it moves the number
                # going from the first rank to the last, and how much going from baseline p10 to p90
                fr = D.mean(axis=1)
                fc = D.mean(axis=0)
                recorridos.append((float(fr.max() - fr.min()),
                                   float(np.percentile(fc, 90) - np.percentile(fc, 10)),
                                   float(np.percentile(b, 10)), float(np.percentile(b, 90))))
    return ({k: np.array(v) for k, v in acum.items() if len(v)},
            float(np.median(escala)) if escala else float("nan"),
            np.array(recorridos) if recorridos else np.zeros((0, 4)))


def control_positivo():
    """The estimator on response functions of known response."""
    rnd = np.random.default_rng(1)
    r = rnd.normal(size=300)
    b = rnd.normal(size=200)
    casos = {
        "aditiva pura  3r + b": (3 * r[:, None] + b[None, :], "interaction 0; rank 9/10, baseline 1/10"),
        "producto puro  r*b":   (r[:, None] * b[None, :],      "rank ~0, baseline ~0, interaction ~1"),
        "rank only":        (np.repeat(r[:, None], 200, 1), "rank 1, baseline 0, interaction 0"),
        "baseline only":        (np.repeat(b[None, :], 300, 0), "rank 0, baseline 1, interaction 0"),
    }
    print("POSITIVE CONTROL of the estimator (response functions of known response)")
    print(f"{'caso':24s} {'rango':>7s} {'basal':>7s} {'inter.':>7s}   esperado")
    print("-" * 78)
    for nombre, (D, esp) in casos.items():
        v, vr, vb, vi = hoeffding(D)
        print(f"{nombre:24s} {vr/v:6.1%} {vb/v:6.1%} {vi/v:6.1%}   {esp}")
    print()


def control_tareas(dec, cs, ds, n_basales=N_BASALES, semilla=SEMILLA):
    """And in the other 7 tasks of the one-hot? (the one above is the README one).

    Second control of rule 3: if in some task the baseline weighed a lot, the headline would
    have to be "in the README task", not "in the decoder".

    TRAP, and that is why the `what it does` column is there: there are tasks where the baseline explains 100 % of the
    variance, and it is NOT that they read your cell, it is that they are SATURATED at the floor. The output of the
    decoder cannot go below -ctrl (the gene cannot be expressed negative), so when the
    MLP spits out a very negative number the delta is exactly -baseline: the prediction is always
    "this gene is switched off" and the baseline enters by arithmetic, not by information. It is detected with
    delta/baseline = -1 constant. Other tasks give absurd constants (delta ~ 68 with baseline 0).
    """
    rnd = np.random.default_rng(semilla)
    p_up, p_dn, bas = cs[0]
    b = bas if len(bas) <= n_basales else rnd.choice(bas, n_basales, replace=False)
    print(f"CONTROL, the 8 one-hot tasks ({ds}, first run, {len(p_up)+len(p_dn)} "
          f"posiciones):")
    print(f"  {'tarea':>6s} {'rango':>8s} {'basal':>8s} {'inter.':>8s} {'sd':>8s}  what it does")
    filas = []
    sonda = np.array([0.05, 0.2, 0.5, 1.0, 2.0, 4.0], dtype=np.float32)
    for t in range(8):
        oh = [0.0] * 8
        oh[t] = 1.0
        pos = [f[:4] + oh for f in p_up + p_dn]
        v, vr, vb, vi = hoeffding(rejilla(dec, pos, b))
        # what that head does: delta/baseline = -1 constant => saturated at the floor
        d = rejilla(dec, [pos[0]], sonda)[0]
        rel = d / sonda
        if np.allclose(rel, -1.0, atol=0.02):
            que = "SATURATED at the floor (delta = -baseline: 'the gene is switched off')"
        elif np.max(np.abs(d)) > 10:
            que = f"constante absurda (delta ~ {d[0]:.0f})"
        else:
            que = "respuesta normal"
        marca = "  <- the README one" if t == 7 else ""
        # the standard deviation of the grid: without it the percentages mislead, because they split
        # a variance that in some heads is practically zero
        print(f"  {t:6d} {vr/v:7.1%} {vb/v:7.1%} {vi/v:7.1%} {v**0.5:8.3f}  {que}{marca}")
        filas.append({"tarea": t, "rango_pct": vr / v * 100, "basal_pct": vb / v * 100,
                      "interaccion_pct": vi / v * 100, "sd_rejilla": v ** 0.5, "que_hace": que})
    print()
    return filas


def main():
    carpeta = sys.argv[1] if len(sys.argv) > 1 else "results/identity"
    control_positivo()
    todo = {}
    for ds in ("tahoe", "k562"):
        dec = carga(ds)
        genes, base = celula(ds)
        cs = corridas(carpeta, ds, genes, base, None)
        if not cs:
            print(f"{ds}: no usable runs in {carpeta}\n")
            continue
        rep, esc, rec = mide(dec, cs)
        print(f"decoder {ds} | {len(cs)} runs | grid of positions x "
              f"{N_BASALES} baselines per run")
        print(f"scale: median |delta| over the grid = {esc:.4f}")
        if len(rec):
            print(f"range of the rank effect (first->last): {np.median(rec[:,0]):.4f} | "
                  f"of the baseline (p10->p90, {np.median(rec[:,2]):.2f}->{np.median(rec[:,3]):.2f}): "
                  f"{np.median(rec[:,1]):.4f}")
        print(f"{'cut':10s} {'runs':>9s} {'rank':>14s} {'baseline':>14s} {'interaction':>14s}")
        print("-" * 66)
        fila = {}
        for etiq in ("todo", "subidos", "bajados"):
            if etiq not in rep:
                continue
            a = rep[etiq]
            med = a.mean(axis=0) * 100
            sd = a.std(axis=0) * 100
            print(f"{etiq:10s} {len(a):9d} "
                  f"{med[0]:8.1f}±{sd[0]:4.1f} {med[1]:8.1f}±{sd[1]:4.1f} "
                  f"{med[2]:8.1f}±{sd[2]:4.1f}")
            fila[etiq] = {"corridas": len(a), "rango_pct": med[0], "basal_pct": med[1],
                          "interaccion_pct": med[2], "sd": sd.tolist()}
        res = fila.get("todo", {}).get("interaccion_pct", float("nan")) / 100
        print()
        print(f"CRITERION (residual = interaction < {LIMITE_RESIDUO:.0%}): "
              f"{'MET' if abs(res) < LIMITE_RESIDUO else 'NOT MET'} "
              f"({res:.1%} at the 'todo' cut)")
        print()
        todo[ds] = {"corridas": len(cs), "escala_delta": esc, "cortes": fila,
                    "recorrido_puesto": float(np.median(rec[:, 0])) if len(rec) else None,
                    "recorrido_basal_p10_p90": float(np.median(rec[:, 1])) if len(rec) else None}

        # CONTROL (rule 3): what if the baseline counts for little only because the genes that the model names
        # all have similar baselines? It is repeated with the marginal of the WHOLE cell.
        ancha = base[base > 0]
        rep2, esc2, rec2 = mide(dec, cs, marginal=ancha)
        a2 = rep2["todo"].mean(axis=0) * 100
        print(f"CONTROL, same measure with the baselines of the WHOLE cell "
              f"({len(ancha)} genes, p10-p90 {np.percentile(ancha,10):.2f}-"
              f"{np.percentile(ancha,90):.2f}):")
        print(f"  rank {a2[0]:.1f} %  baseline {a2[1]:.1f} %  interaction {a2[2]:.1f} %  "
              f"(with the named genes it was baseline {fila['todo']['basal_pct']:.1f} %)")
        print()
        todo[ds]["control_marginal_ancha"] = {"basal_pct": a2[1], "rango_pct": a2[0],
                                              "interaccion_pct": a2[2], "n_genes": int(len(ancha))}
        todo[ds]["control_tareas"] = control_tareas(dec, cs, ds)
    os.makedirs("results", exist_ok=True)
    json.dump({"n_basales": N_BASALES, "semilla": SEMILLA, "limite_residuo": LIMITE_RESIDUO,
               "decodificadores": todo},
              open("results/variance_split.json", "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)
    print("-> results/variance_split.json")


if __name__ == "__main__":
    main()
