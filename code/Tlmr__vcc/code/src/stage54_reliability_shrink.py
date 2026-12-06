"""Per-gene shrinkage from cross-line conservation (Audit 9.3, item 3).

The lookup transfers a K562 response to a line that was never screened. Some
genes carry across cell lines and some do not, and today every gene is
transferred at full amplitude. The members with the largest gap to the top ten
-- `mse` (-0.295) and `pds` (-0.218) -- are both read off the residual between
the transferred profile and the truth, so the quantity to shrink is per gene,
not the global scale that 9.1.3 closed.

For gene g the MSE-optimal scalar on a predictor x against a truth y is the
regression slope cov(x, y) / var(x), not the correlation. We cannot see y for
the challenge's lines, so we estimate the slope on the lines we HAVE screened
and average it:

    w_g = mean over donor lines of  cov(L_K562[:, g], L_line[:, g]) / var(L_K562[:, g])

computed over the targets the two screens share. A gene whose K562 response
says nothing about another line's gets w near 0 and stops contributing error;
a gene that carries gets w near 1 and is left alone.

**The donors are HCT116, HEK293T and RPE1 only.** Jurkat and HepG2 are the two
scoring harnesses, so fitting the weights on them would leak the answer into
both measurements; excluding them also matches the challenge, whose lines are
none of the five.

Writes bulk_profiles_<src>_rel.npz, a drop-in pool for --profiles.
"""
import sys
import numpy as np
from pathlib import Path

PROC = Path("data/proc")
SRC = sys.argv[1] if len(sys.argv) > 1 else "gwps_plus2"
DONORS = sys.argv[2].split(",") if len(sys.argv) > 2 else ["hct116", "hek293t", "rpe1"]
CLIP = float(sys.argv[3]) if len(sys.argv) > 3 else 1.0
OUT = PROC / f"bulk_profiles_{SRC}_rel.npz"

k = np.load(PROC / "bulk_profiles_gwps.npz", allow_pickle=True)
kp = {p: i for i, p in enumerate(k["perts"].astype(str))}
kg = k["genes"].astype(str)
kgi = {g: i for i, g in enumerate(kg)}
KL = k["logfc"].astype(np.float64)

num = np.zeros(len(kg))          # sum of slopes
den = np.zeros(len(kg))          # how many donors measured the gene
for line in DONORS:
    f = np.load(PROC / f"bulk_profiles_{line}.npz", allow_pickle=True)
    fp = {p: i for i, p in enumerate(f["perts"].astype(str))}
    fg = f["genes"].astype(str)
    fgi = {g: i for i, g in enumerate(fg)}
    shared_p = sorted(set(kp) & set(fp))
    shared_g = [g for g in kg if g in fgi]
    gi_k = np.array([kgi[g] for g in shared_g])
    gi_f = np.array([fgi[g] for g in shared_g])
    X = KL[[kp[p] for p in shared_p]][:, gi_k]
    Y = f["logfc"][[fp[p] for p in shared_p]][:, gi_f].astype(np.float64)
    Xc = X - X.mean(0)
    Yc = Y - Y.mean(0)
    vx = (Xc * Xc).sum(0)
    slope = np.where(vx > 1e-12, (Xc * Yc).sum(0) / np.maximum(vx, 1e-12), 0.0)
    r = np.where(vx > 1e-12,
                 (Xc * Yc).sum(0) / np.sqrt(np.maximum(vx * (Yc * Yc).sum(0), 1e-24)), 0.0)
    num[gi_k] += slope
    den[gi_k] += 1
    print(f"{line:8s} {len(shared_p):5d} shared targets, {len(shared_g):5d} shared genes, "
          f"median slope {np.median(slope):.3f}, median r {np.median(r):.3f}, "
          f"share of genes with r<0.05: {np.mean(np.abs(r) < 0.05):.3f}")

w_kg = np.where(den > 0, num / np.maximum(den, 1), np.nan)
seen = np.isfinite(w_kg)
w_kg = np.clip(w_kg, 0.0, CLIP)
fill = float(np.nanmedian(np.where(seen, w_kg, np.nan)))
w_kg[~seen] = fill
print(f"\nweights over {int(seen.sum())}/{len(kg)} K562 genes measured by a donor "
      f"(unmeasured filled with the median {fill:.3f})")
for q in (0.05, 0.25, 0.5, 0.75, 0.95):
    print(f"  q{int(q*100):02d} {np.quantile(w_kg, q):.3f}")
print(f"  share below 0.1: {np.mean(w_kg < 0.1):.3f}   mean {w_kg.mean():.3f}")

# apply to the pool that actually ships, which has a wider gene space
z = np.load(PROC / f"bulk_profiles_{SRC}.npz", allow_pickle=True)
zg = z["genes"].astype(str)
kw = {g: w_kg[i] for i, g in enumerate(kg)}
w = np.array([kw.get(g, fill) for g in zg], dtype=np.float32)
print(f"applied to {SRC}: {len(zg)} genes, {int(np.sum([g in kw for g in zg]))} carry their own "
      f"weight, the rest take the median")
L = z["logfc"].astype(np.float32)
out = (L * w[None, :]).astype(np.float32)
np.savez(OUT, perts=z["perts"], genes=z["genes"], logfc=out, weights=w)
print("wrote", OUT, f"(mean weight {w.mean():.3f} -- this pool is also {1/max(w.mean(),1e-9):.1f}x "
      "smaller overall, so it confounds the per-gene reallocation with a global scale change)")

# The amplitude-preserving variant. 9.1.3 already traced the global scale and
# found its optimum costs more on `nmae` than it buys on `mse`; the new
# information here is the SPREAD of the weights, not their mean. Rescaling to
# hold the profile's Frobenius norm makes the change a pure reallocation
# between genes, orthogonal to the scale knob.
scale = float(np.linalg.norm(L) / max(np.linalg.norm(out), 1e-9))
wn = (w * scale).astype(np.float32)
outn = (L * wn[None, :]).astype(np.float32)
OUTN = PROC / f"bulk_profiles_{SRC}_relN.npz"
np.savez(OUTN, perts=z["perts"], genes=z["genes"], logfc=outn, weights=wn)
print("wrote", OUTN, f"(weights x{scale:.2f} so ||L|| is unchanged; mean weight {wn.mean():.3f}, "
      f"q05 {np.quantile(wn,0.05):.2f} q50 {np.quantile(wn,0.5):.2f} q95 {np.quantile(wn,0.95):.2f})")
