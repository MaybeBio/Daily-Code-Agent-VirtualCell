#!/usr/bin/env python
"""Does our pipeline reproduce a `mean_delta_global` of the model? (Norman 2019)

Analysis PREREGISTERED in `preregistrations/validate-pipeline-norman.md` (06/12/2026, 04:10),
written with the file downloading and before opening it. It is run only once.

One of the 13 decoders of the model is called `norman`, and the dataset of Norman & Weissman
2019 is published in scPerturb (CC BY 4.0). So the vector is rebuilt WITH OUR OWN
CODE over THE SAME DATA and compared with theirs. If they look alike, the comparison in the
report `are-the-decoders-alike.md` holds; if not, its main sentence has to be
withdrawn.

CRITERION (from the preregistration): Spearman >= +0.50 with `norman` AND being the highest of the 13 ->
the pipeline reproduces theirs. 0.20-0.50 or not being the highest -> only in part. < 0.20 -> it is not
theirs.

Usage:  python -I scripts/validate_pipeline_norman.py [h5ad_path] [--inspect] [--control=LABEL]
"""
import glob, json, os, sys
import numpy as np
import h5py

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import brain_decoder as dc
import brain_deflation as df

RUTA = next((a for a in sys.argv[1:] if not a.startswith("--")),
            "third_party_data/scperturb_tian/NormanWeissman2019_filtered.h5ad")


def main():
    if "--inspect" in sys.argv:
        return dc.inspeccionar(RUTA)
    ctrl = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--control=")), None)

    grupos, genes, M, n, _ = dc.medias_por_grupo(RUTA, "perturbation", True)
    if ctrl is None:
        ctrl = dc.etiqueta_control(grupos)
    print(f"{len(grupos)} grupos · {len(genes)} genes · {int(n.sum())} celulas")
    print(f"CONTROL tomado: '{ctrl}' ({int(n[int(np.where(grupos==ctrl)[0][0])])} celulas)")
    ic = int(np.where(grupos == ctrl)[0][0])
    dobles = sum(1 for g in grupos if "_" in g or "+" in g)
    print(f"perturbations that look double (they carry '_' or '+'): {dobles}")

    with h5py.File(RUTA, "r") as f:
        ncells = np.asarray(f["var"]["ncells"][:], dtype=np.float64) \
            if "ncells" in f["var"] else None
    ncel = int(n.sum())
    D = np.delete(M - M[ic], ic, axis=0)
    vecA = D.mean(axis=0)
    ok = (ncells > 0.001 * ncel) if ncells is not None else np.ones(len(genes), bool)
    nuestro = {g: float(v) for g, v, o in zip(genes, vecA, ok) if o and v == v}
    print(f"our vector: {len(nuestro)} genes | median |delta| "
          f"{np.median(np.abs(list(nuestro.values()))):.2e} · "
          f"sd {np.std(list(nuestro.values())):.2e}")

    json.dump(nuestro, open("results/mean_delta_global_norman_ours.json", "w",
                            encoding="utf-8"), ensure_ascii=False)
    print("saved -> results/mean_delta_global_norman_ours.json")

    # positive control of the vector itself: two halves of the perturbations
    rng = np.random.default_rng(0)
    idx = rng.permutation(D.shape[0]); h = len(idx) // 2
    A = D[idx[:h]].mean(axis=0)[ok]; B = D[idx[h:]].mean(axis=0)[ok]
    print(f"positive control (two halves of the {D.shape[0]} perturbations): "
          f"Spearman {df.spearman(A, B):+.3f}")

    otros = {}
    for p in sorted(glob.glob("model/decoders/*/mean_delta_global.json")):
        otros[os.path.basename(os.path.dirname(p))] = \
            {k.upper(): float(v) for k, v in json.load(open(p, encoding="utf-8")).items()}
    cer = "results/mean_delta_global_brain.json"
    if os.path.exists(cer):
        otros["CEREBRO*"] = {k.upper(): float(v) for k, v in json.load(open(cer, encoding="utf-8")).items()}

    print("\nSPEARMAN of OUR Norman vector against each one:")
    filas = []
    for nom, v in otros.items():
        g = sorted(set(nuestro) & set(v))
        if len(g) < 500:
            continue
        r = df.spearman(np.array([nuestro[k] for k in g]), np.array([v[k] for k in g]))
        filas.append((r, nom, len(g)))
    filas.sort(reverse=True)
    for r, nom, ng in filas:
        marca = "   <<< theirs from the same dataset" if nom == "norman" else ""
        print(f"   {nom:12s} {r:+.3f}   ({ng} genes){marca}")

    rn = next((r for r, nom, _ in filas if nom == "norman"), float("nan"))
    mejor = filas[0][1]
    print()
    if rn >= 0.50 and mejor == "norman":
        v = "THE PIPELINE REPRODUCES THEIRS"
    elif rn >= 0.20:
        v = f"ONLY IN PART (r={rn:+.3f}, the highest is '{mejor}')"
    else:
        v = f"IT IS NOT THEIRS (r={rn:+.3f}): the sentence must be removed from the report"
    print(f"VERDICT BY THE PREREGISTERED CRITERION: {v}")

    json.dump({"ruta": os.path.basename(RUTA), "control": ctrl, "genes": len(nuestro),
               "mitades": df.spearman(A, B),
               "spearman": {nom: r for r, nom, _ in filas}, "veredicto": v},
              open("results/validate_pipeline_norman.json", "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)
    print("\n-> results/validate_pipeline_norman.json")


if __name__ == "__main__":
    main()
