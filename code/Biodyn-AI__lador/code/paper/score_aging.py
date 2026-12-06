"""Score a bilinear-FFN matrix on the aging / 212-paired-TF ruler, raw and 2-D matched.

Reuses the project's own matcher (unified_grn.matched_pairs) and validity mask, so the numbers are
produced by the same code path as the registered results. Validation gate: ours314M must reproduce
its registered 0.6606 raw / 0.6508 matched.
"""
import os, sys, json, argparse
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
# evaluation library from this repository (code/eval); override with LADOR_EVAL
RS = os.environ.get("LADOR_EVAL", os.path.join(HERE, "..", "code", "eval"))
sys.path.insert(0, RS)
from unified_grn import matched_pairs, SEED          # noqa: E402
from score_2d import auroc, build_sets, layer_excess  # noqa: E402

# folder with the prepared aging inputs and score matrices; override with LADOR_RUNS
BASE = os.environ.get("LADOR_RUNS", os.path.join(HERE, "..", "runs", "grn_benchmark"))


def raw_sets(valid, tf2t_by_row, T, P):
    """Positives vs ALL valid negatives for that TF. No matching: this is the literature's AUROC."""
    out = []
    for r in range(T):
        cols = set(tf2t_by_row.get(r, []))
        pos = np.array([j for j in cols if valid[r, j]])
        neg = np.array([j for j in range(P) if j not in cols and valid[r, j]])
        if len(pos) < 3 or len(neg) < 3:
            continue
        out.append((r, pos, neg))
    return out


def score_sets(S, sets):
    per = [auroc(S[r, pp], S[r, nn]) for r, pp, nn in sets]
    return float(np.mean(per)), len(per)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mat", required=True)
    ap.add_argument("--key", default="ffn")
    ap.add_argument("--label", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--layer", type=int, default=-1)
    args = ap.parse_args()

    d = np.load(f"{BASE}/tissues/aging_prep.npz", allow_pickle=True)
    pool = [str(x) for x in d["pool"]]; tfs = [str(x) for x in d["tfs"]]
    COEX = d["coex"]; ABUND = d["abund"].astype(float)
    tf2t = json.loads(str(d["tf2t"]))
    valid = np.load(f"{BASE}/tissues/aging_valid.npz")["valid"]
    T, P = len(tfs), len(pool)
    tf2t_by_row = {i: tf2t[s] for i, s in enumerate(tfs) if s in tf2t}

    Rsets = raw_sets(valid, tf2t_by_row, T, P)
    Msets = build_sets(COEX, valid, tf2t_by_row, T, P, ABUND)
    print(f"[sets] raw {len(Rsets)} TFs | 2-D matched {len(Msets)} TFs | "
          f"{sum(len(p) for _, p, _ in Msets)} matched pairs", flush=True)

    # gates: each confounder against its own matched negatives; both must return ~0.50
    for gname, G in (("coexpression", COEX), ("abundance", np.tile(ABUND, (T, 1)))):
        a, _ = score_sets(G, Msets)
        print(f"[gate] {gname:14s} {a:.4f}", flush=True)

    A = np.load(args.mat)[args.key]
    if A.ndim == 2:
        A = A[None]
    layers = [args.layer] if args.layer >= 0 else list(range(A.shape[0]))
    rec = {"label": args.label, "n_tf_raw": len(Rsets), "n_tf_matched": len(Msets), "layers": {}}
    for Li in layers:
        r_auroc, _ = score_sets(A[Li], Rsets)
        m_auroc, _ = score_sets(A[Li], Msets)
        rec["layers"][str(Li)] = {"raw": r_auroc, "matched2d": m_auroc}
        print(f"  L{Li:2d}  raw {r_auroc:.4f}   2-D matched {m_auroc:.4f}", flush=True)
    best = max(rec["layers"], key=lambda k: rec["layers"][k]["matched2d"])
    rec["best_layer"] = int(best)
    rec["best_raw"] = rec["layers"][best]["raw"]
    rec["best_matched2d"] = rec["layers"][best]["matched2d"]
    bestraw = max(rec["layers"], key=lambda k: rec["layers"][k]["raw"])
    rec["best_raw_layer"] = int(bestraw)
    rec["best_raw_at_own_best"] = rec["layers"][bestraw]["raw"]
    print(f"\n[{args.label}] best matched layer L{best}: "
          f"raw {rec['best_raw']:.4f}  matched {rec['best_matched2d']:.4f}", flush=True)
    print(f"[{args.label}] best raw layer L{bestraw}: {rec['best_raw_at_own_best']:.4f}", flush=True)
    json.dump(rec, open(args.out, "w"), indent=1)


if __name__ == "__main__":
    main()
