"""
Stage 16 -- the line-specific arrest direction, and whether the contexts need it.

0b.4 measured that a third of RPE1's response norm is cells leaving the cycle,
and that K562 (p53-null) has almost none of it. Every profile we transfer comes
from K562, so for a checkpoint-competent target line that third is simply
missing. H2 then found the largest improvable component of the cross-line
difference is a PER-GENE OFFSET added to every perturbation of the target line
(R2 0.038 -> 0.190) -- which is what a generic arrest programme looks like.

Two questions, both answerable without any perturbation data from the target:

  1. Is the offset modulated by essentiality? DepMap mean effect correlates
     with the composition shift at Spearman -0.52 in RPE1, so a strong
     knockdown should get more of it.
  2. Do the challenge contexts need it? p53 pathway activity is readable from
     control cells alone.

The direction is fitted on one half of RPE1's perturbations and tested on the
other, so it is honest about generalising across perturbations. It is NOT
honest about generalising across lines -- there is no third line to check that
with, and the result is labelled accordingly.

Run: python -m src.stage16_arrest
"""
import json
from pathlib import Path

import numpy as np

from src.features.essentiality import gene_features

PROC = Path("data/proc")
REPORTS = Path("reports")


def main():
    g = np.load(PROC / "bulk_profiles_gwps.npz", allow_pickle=True)
    r = np.load(PROC / "bulk_profiles_rpe1.npz", allow_pickle=True)
    gp, rp = g["perts"].astype(str), r["perts"].astype(str)
    gg, rg = g["genes"].astype(str), r["genes"].astype(str)
    sp_ = np.array(sorted(set(gp) & set(rp)))
    sg = np.array(sorted(set(gg) & set(rg)))
    gi = {x: i for i, x in enumerate(gp)}; ri = {x: i for i, x in enumerate(rp)}
    gj = {x: i for i, x in enumerate(gg)}; rj = {x: i for i, x in enumerate(rg)}
    A = g["logfc"][[gi[p] for p in sp_]][:, [gj[x] for x in sg]].astype(np.float64)
    B = r["logfc"][[ri[p] for p in sp_]][:, [rj[x] for x in sg]].astype(np.float64)
    dm, _, found = gene_features(sp_)
    ess = -dm[:, 0]                                  # larger = more essential
    ess = (ess - np.median(ess)) / (ess.std() + 1e-9)

    rng = np.random.default_rng(0)
    half = rng.permutation(len(sp_))
    tr, te = half[:len(half) // 2], half[len(half) // 2:]
    s = float((A[tr] * B[tr]).sum() / (A[tr] * A[tr]).sum())

    def r2(pred, truth):
        return float(1 - ((truth - pred) ** 2).sum() / (truth ** 2).sum())

    res = {"global_scale_fitted_on_train": round(s, 4)}
    base = s * A[te]
    res["scaled_lookup"] = round(r2(base, B[te]), 4)
    # a constant per-gene offset, fitted on the training perturbations only
    off = (B[tr] - s * A[tr]).mean(0)
    res["plus_constant_offset"] = round(r2(base + off[None, :], B[te]), 4)
    # the same offset modulated per perturbation by essentiality
    R = B[tr] - s * A[tr]
    num = (R * ess[tr, None]).sum(0)
    den = float((ess[tr] ** 2).sum())
    v = num / max(den, 1e-9)
    res["plus_essentiality_modulated"] = round(
        r2(base + off[None, :] + np.outer(ess[te], v), B[te]), 4)
    res["offset_norm"] = round(float(np.linalg.norm(off)), 4)
    res["modulation_norm"] = round(float(np.linalg.norm(v)), 4)
    res["corr_offset_modulation"] = round(float(np.corrcoef(off, v)[0, 1]), 4)
    print(json.dumps(res, indent=1))

    np.savez(PROC / "arrest_direction.npz", genes=sg, offset=off, modulation=v,
             scale=s, ess_ref=ess, perts=sp_)
    with open(REPORTS / "stage16_arrest.json", "w") as fh:
        json.dump(res, fh, indent=1)
    print("wrote data/proc/arrest_direction.npz, reports/stage16_arrest.json")


if __name__ == "__main__":
    main()
