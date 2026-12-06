"""Centred multi-screen ensemble pool, the donor the H1 bench selects.

Scored against the VCC 2025 H1 screen -- Arc's platform, which no donor shares
-- an equal-weight gene-wise mean of six screens, each centred on its own mean
effect, beats the K562 lookup on pds by +0.059 [+0.026, +0.091] (272 targets),
and by +0.053 on K562's own gene set, so the gain is not only gene coverage
(src/stage57_h1_bench). The Replogle-lineage Jurkat harness had said the
opposite for a two-screen consensus (Audit 7), and it is the harness on which
K562 plays at home.

    python -m src.stage58_ensemble_pool OUT SPEC [--match-norm REF]

SPEC is a stage57 combo, e.g. gwps:c+hct116:c+hek293t:c+hepg2:c+rpe1:c.
Genes no donor measures are 0 (no change from control). With --match-norm the
ensemble is rescaled, one global factor, so its median per-target norm equals
REF's over the targets both carry -- averaging shrinks the norm, and the
emission and the DE members read the amplitude.
"""
import sys
import numpy as np
from pathlib import Path
from src.stage57_h1_bench import combo

PROC = Path("data/proc")
out, spec = sys.argv[1], sys.argv[2]
P, G, L = combo(spec)
L = np.nan_to_num(L)
note = ""
if "--match-norm" in sys.argv:
    ref = sys.argv[sys.argv.index("--match-norm") + 1]
    r = np.load(PROC / f"bulk_profiles_{ref}.npz", allow_pickle=True)
    rp = {p: i for i, p in enumerate(r["perts"].astype(str))}
    both = [i for i, p in enumerate(P) if p in rp]
    n_ens = np.median(np.linalg.norm(L[both], axis=1))
    n_ref = np.median(np.linalg.norm(np.nan_to_num(r["logfc"][[rp[P[i]] for i in both]]), axis=1))
    L *= n_ref / n_ens
    note = f", rescaled x{n_ref / n_ens:.3f} to {ref}'s median norm"
np.savez(PROC / f"bulk_profiles_{out}.npz", perts=P, genes=G, logfc=L.astype(np.float32))
t = set(np.loadtxt("data/raw/pert_counts.csv", dtype=str, delimiter=",", skiprows=1, usecols=0))
print(f"{out}: {len(P)} perturbations x {len(G)} genes{note}; "
      f"covers {len(t & set(P))}/300 challenge targets")
