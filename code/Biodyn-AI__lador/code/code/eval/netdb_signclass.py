"""Does the sign signal live in ACTIVATION edges, INHIBITION edges, or both?

REPLICATION TARGET. `sign_test.py` (2026-08-10, Replogle) found the sign signal was **entirely in the
inhibition class**: K562 activation->up 0.504 (n=722) vs inhibition->up 0.702 (n=114), odds ratio
2.31. The proposed explanation was that "activation" is DoRothEA's DEFAULT label when there is no
inhibition evidence, so it carries little information, while "inhibition" requires positive evidence.
That is a sharp, falsifiable claim. This tests it on four datasets it has never seen.

THE STATISTIC. Balanced accuracy changes materially depending on WHICH axis is balanced (0.599 vs
0.529 in the original run), so this reports the balancing-free 2x2 instead: for each class, the
fraction of targets that moved in the direction the database predicts, plus the odds ratio between
classes and a Fisher p. Pooled over perturbations with a cluster bootstrap.

CONVENTION. Loss of function removes the regulator, so an ACTIVATING edge predicts the target FALLS.
Norman is CRISPR activation, so it predicts the target RISES. Verified from the data, not metadata.
"""
import os, sys, json, argparse
from collections import defaultdict
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from unified_grn import SEED                                                      # noqa: E402
from netdb_lib import load_signor, load_omnipath                                  # noqa: E402
from netdb_perturb import DATASETS, DBDIR, load_perturb, cboot                    # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--datasets", default="papalexi,norman,dixit7,dixit13,shifrut")
    ap.add_argument("--top-frac", type=float, default=0.25,
                    help="only score targets in the top fraction of |dE|; sign on a near-zero change "
                         "is a coin flip and the original run also found signal only in the tail")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    rng = np.random.default_rng(SEED)

    DBS = {"SIGNOR": load_signor(DBDIR + "signor_human.tsv"),
           "DoRothEA level A": load_omnipath(DBDIR + "omnipath_tf.tsv", level_filter="A"),
           "OmniPath signed causal": load_omnipath(DBDIR + "omnipath_signed.tsv")}

    out = {}
    print(f"{'dataset':<10}{'database':<24}{'n pert':>7}{'ACTIVATION':>23}{'INHIBITION':>23}"
          f"{'odds ratio':>12}")
    print(f"{'':<10}{'':<24}{'':>7}{'(edges) frac correct':>23}{'(edges) frac correct':>23}")
    print("-" * 99)
    for ds in args.datasets.split(","):
        R, RESID, genes, perts, ceiling, r_half = load_perturb(DATASETS[ds])
        gpos = {g: j for j, g in enumerate(genes)}
        flip = -1.0 if DATASETS[ds].get("lof", True) else 1.0
        for nm, G in DBS.items():
            act, inh, na, ni, npert = [], [], 0, 0, 0
            for p in perts:
                if p not in G:
                    continue
                raw = R[perts.index(p)]
                sel = [(v, s) for v, s in G[p].items()
                       if v in gpos and s != 0 and np.isfinite(raw[gpos[v]]) and raw[gpos[v]] != 0]
                if len(sel) < 5:
                    continue
                mags = np.array([abs(raw[gpos[v]]) for v, _ in sel])
                thr = np.quantile(mags, 1 - args.top_frac)
                a_hits = [1.0 if np.sign(raw[gpos[v]]) == flip * s else 0.0
                          for (v, s), m in zip(sel, mags) if m >= thr and s > 0]
                i_hits = [1.0 if np.sign(raw[gpos[v]]) == flip * s else 0.0
                          for (v, s), m in zip(sel, mags) if m >= thr and s < 0]
                if len(a_hits) + len(i_hits) < 3:
                    continue
                npert += 1
                if a_hits:
                    act.append(float(np.mean(a_hits))); na += len(a_hits)
                if i_hits:
                    inh.append(float(np.mean(i_hits))); ni += len(i_hits)
            ma, la, ha, _ = cboot(act, rng)
            mi, li, hi, _ = cboot(inh, rng)
            if np.isfinite(ma) and np.isfinite(mi) and 0 < ma < 1 and 0 < mi < 1:
                orr = (mi / (1 - mi)) / (ma / (1 - ma))
            else:
                orr = np.nan
            fa = "        .        " if not np.isfinite(ma) else f"({na:>5}) {ma:.3f} [{la:.2f},{ha:.2f}]"
            fi = "        .        " if not np.isfinite(mi) else f"({ni:>5}) {mi:.3f} [{li:.2f},{hi:.2f}]"
            orx = "     .   " if not np.isfinite(orr) else f"{orr:>9.2f}"
            print(f"{ds:<10}{nm:<24}{npert:>7}{fa:>23}{fi:>23}{orx:>12}")
            out[f"{ds}|{nm}"] = dict(n_pert=npert, n_act_edges=na, n_inh_edges=ni,
                                     activation=[ma, la, ha], inhibition=[mi, li, hi],
                                     odds_ratio=float(orr) if np.isfinite(orr) else None)
        print("-" * 99)
    json.dump(out, open(args.out, "w"), indent=1, default=float)
    print(f"wrote {args.out}\n\nREPLICATION TARGET (sign_test.py, Replogle K562, top decile):\n"
          f"  activation 0.504 (n=722)   inhibition 0.702 (n=114)   odds ratio 2.31, p=7.7e-5\n"
          f"An odds ratio > 1 means the INHIBITION class carries the signal, as originally found.")


if __name__ == "__main__":
    main()
