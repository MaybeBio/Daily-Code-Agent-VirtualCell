"""Score externally-extracted attention (STATE, UCE) on the canonical benchmark.

STATE and UCE run in their own environments/pipelines, so they dump raw ATT/CNT over the benchmark's
(TF x target) grid; this scores them with the SAME null and estimator as every other model, so the
numbers drop straight into the canonical table. Single-sourcing the scoring is the whole point —
the models differ, the ruler must not.
"""
import os, sys, json, argparse
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from unified_grn import SEED  # noqa: E402
from score_2d import score, build_sets, layer_excess  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prep", required=True)
    ap.add_argument("--att", nargs="+", required=True, help="label=path.npz ...")
    ap.add_argument("--out", default="external_2d.json")
    args = ap.parse_args()

    d = np.load(args.prep, allow_pickle=True)
    pool = [str(x) for x in d["pool"]]; tfs = [str(x) for x in d["tfs"]]
    tf2t = {tfs.index(k): v for k, v in json.loads(str(d["tf2t"])).items() if k in tfs}
    COEX, ABUND = d["coex"], d["abund"]
    T, P = len(tfs), len(pool)
    rng = np.random.default_rng(SEED)
    out = {}
    for spec in args.att:
        label, path = spec.split("=", 1)
        z = np.load(path)
        ATT, CNT, ncell = z["att"], z["cnt"], int(z["n_cells"])
        NL = ATT.shape[0]
        va = CNT >= 3
        cnt = np.maximum(CNT, 1.0)
        s1 = build_sets(COEX, va, tf2t, T, P, None)
        s2 = build_sets(COEX, va, tf2t, T, P, ABUND)
        per1 = [score(ATT[i] / cnt, s1, rng) for i in range(NL)]
        per2 = [score(ATT[i] / cnt, s2, rng) for i in range(NL)]
        e1, e2 = layer_excess(per1), layer_excess(per2)
        out[label] = {"attention": {"1d": e1, "2d": e2, "n_cells": ncell,
                                    "per_layer_2d": [dict(auroc=p["auroc"], z=p["z"]) for p in per2]}}
        print(f"\n=== {label} ({ncell} cells, {NL} layers, {len(s2)} TFs matched) ===", flush=True)
        print(f"  attention 2-D EXCESS {e2['excess']:+.4f}  (best {e2['best']:.4f} L{e2['best_layer']} "
              f"z={e2['z_at_best']:+.2f} vs E[best of {e2['n_layers']}]={e2['null_max_expected']:.4f}; "
              f"{e2['layers_z_gt2']}/{e2['n_layers']} layers z>2, mean {e2['mean_all']:.4f})", flush=True)
        print(f"  [1-D excess {e1['excess']:+.4f}]", flush=True)
        zs = " ".join("%+.1f" % p["z"] for p in per2)
        print(f"  per-layer z: {zs}", flush=True)
    json.dump(out, open(args.out, "w"), indent=1)
    print(f"\nwrote {args.out}", flush=True)


if __name__ == "__main__":
    main()
