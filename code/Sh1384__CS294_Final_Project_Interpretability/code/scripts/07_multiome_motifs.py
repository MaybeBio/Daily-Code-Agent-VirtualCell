"""Multiome aim, stage B(4) (GPU, optional): chromVAR-style TF-motif accessibility deviations for the extracted
Katko nuclei, implemented from scratch (no motif tool is installed):

  1. peak sequences from UCSC hg38.2bit (own minimal 2bit reader)
  2. JASPAR 2024 CORE vertebrates non-redundant PFMs -> log2-odds PWMs (pseudocount 0.8, background = base
     composition of the peak set, strand-symmetrised)
  3. motif match per peak: both strands, score threshold = exact p < 5e-5 under the 0-order background
     (dynamic programming over the discretised score distribution; motifmatchr's default cutoff; motifs too
     short to reach it require a perfect consensus match), scanned on GPU; motifs in > 50% of peaks are dropped
  4. deviations as in chromVAR (Schep et al. 2017): raw deviation = (observed - expected) / expected fragments in
     motif-containing peaks; background = --n_bg peak sets matched on GC content and mean accessibility
     (simplification: peaks are permuted within a 25 x 25 quantile grid of accessibility x GC instead of chromVAR's
     density-weighted sampling); z = (dev - mean(bg dev)) / sd(bg dev); bias-corrected deviation = dev - mean(bg dev)

Writes results/multiome/chromatin/motif_{z,dev}.npy [nuclei, motifs], motif_meta.csv, motif_obs_names.json.
"""
import argparse
import json
import os
import struct
import time

import numpy as np
import pandas as pd


# ------------------------------------------------------------------ 2bit
class TwoBit:
    LUT = np.array([3, 1, 0, 2], np.uint8)  # 2bit T,C,A,G -> A=0,C=1,G=2,T=3

    def __init__(self, path):
        self.f = open(path, "rb")
        sig, ver, n, _ = struct.unpack("<IIII", self.f.read(16))
        assert sig == 0x1A412743 and ver == 0, (hex(sig), ver)
        self.idx = {}
        for _ in range(n):
            ln = self.f.read(1)[0]
            name = self.f.read(ln).decode()
            self.idx[name] = struct.unpack("<I", self.f.read(4))[0]

    def chrom(self, name) -> np.ndarray:
        """uint8 codes A=0 C=1 G=2 T=3 N=4 for the whole chromosome."""
        f = self.f
        f.seek(self.idx[name])
        size, nb = struct.unpack("<II", f.read(8))
        ns = np.frombuffer(f.read(4 * nb), "<u4")
        nl = np.frombuffer(f.read(4 * nb), "<u4")
        mb = struct.unpack("<I", f.read(4))[0]
        f.seek(8 * mb + 4, 1)
        raw = np.frombuffer(f.read((size + 3) // 4), np.uint8)
        codes = ((raw[:, None] >> np.array([6, 4, 2, 0], np.uint8)) & 3).reshape(-1)[:size]
        seq = self.LUT[codes]
        for s, l in zip(ns, nl):
            seq[s:s + l] = 4
        return seq


# ------------------------------------------------------------------ JASPAR
def read_jaspar(path):
    motifs, cur = [], None
    for line in open(path):
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            mid, name = (line[1:].split(None, 1) + [""])[:2]
            cur = dict(id=mid, name=name.strip(), rows={})
            motifs.append(cur)
        else:
            b = line[0]
            cur["rows"][b] = np.array(line[1:].replace("[", " ").replace("]", " ").split(), float)
    for m in motifs:
        m["counts"] = np.stack([m["rows"][b] for b in "ACGT"], 1)  # [w, 4]
    return motifs


def pwm_logodds(counts, bg, pseudo=0.8):
    ppm = (counts + pseudo * bg) / (counts.sum(1, keepdims=True) + pseudo)
    return np.log2(ppm / bg)


def score_threshold(pwm, bg, p=5e-5, res=0.01):
    """Smallest score t with P(score >= t) <= p under i.i.d. background (exact up to discretisation)."""
    ip = np.round(pwm / res).astype(int)
    lo = ip.min(1)
    off = ip - lo[:, None]
    dist = np.ones(1)
    for i in range(len(ip)):
        new = np.zeros(len(dist) + off[i].max())
        for b in range(4):
            new[off[i, b]: off[i, b] + len(dist)] += dist * bg[b]
        dist = new
    tail = np.cumsum(dist[::-1])[::-1]  # P(score >= k)
    okk = np.where(tail <= p * (1 + 1e-9))[0]
    # short / low-information motifs cannot reach p even with a perfect match: require the perfect match
    k = okk[0] if len(okk) else np.nonzero(dist)[0][-1]
    return (k + lo.sum()) * res


if __name__ == "__main__":
    import torch

    from scsteer import data as D

    ap = argparse.ArgumentParser()
    ap.add_argument("--obs", default="results/multiome/L7/obs.parquet")
    ap.add_argument("--twobit", default="results/multiome/ref/hg38/hg38.2bit")
    ap.add_argument("--jaspar", default="results/multiome/ref/jaspar/jaspar2024_core_vert_nr.txt")
    ap.add_argument("--p", type=float, default=5e-5)
    ap.add_argument("--n_bg", type=int, default=50)
    ap.add_argument("--min_peaks", type=int, default=100)
    ap.add_argument("--max_frac_peaks", type=float, default=0.5)
    ap.add_argument("--root", default="results")
    a = ap.parse_args()
    out = f"{a.root}/multiome/chromatin"
    os.makedirs(out, exist_ok=True)
    dev = "cuda"
    t0 = time.time()

    import h5py
    from anndata.io import read_elem

    f = h5py.File(D.PROCESSED / "multiome_tcell_atac.h5ad", "r")
    var = read_elem(f["var"])
    obs_names = np.asarray(read_elem(f["obs"]).index)
    X = read_elem(f["X"]).tocsr()
    f.close()
    sel = pd.read_parquet(a.obs)
    assert (obs_names[sel["adata_idx"].values] == sel["obs_name"].values).all()
    X = X[sel["adata_idx"].values].astype(np.float32).tocsr()
    N, P = X.shape
    print("ATAC", X.shape, "nnz", X.nnz, f"{time.time() - t0:.0f}s", flush=True)

    # ---- peak sequences -> one concatenated code vector with N separators
    tb = TwoBit(a.twobit)
    SEP = 64
    chunks, peak_of = [], []
    gc = np.zeros(P)
    chrom = var["chrom"].astype(str).values
    st, en = var["start"].values.astype(int), var["end"].values.astype(int)
    for c in pd.unique(chrom):
        seq = tb.chrom(c)
        for i in np.where(chrom == c)[0]:
            s = seq[st[i]:en[i]]
            acgt = (s < 4).sum()
            gc[i] = ((s == 1) | (s == 2)).sum() / max(acgt, 1)
            chunks.append(s)
            chunks.append(np.full(SEP, 4, np.uint8))
            peak_of.append(np.full(len(s) + SEP, i, np.int32))
        del seq
    S = np.concatenate(chunks)
    peak_of = np.concatenate(peak_of)
    del chunks
    cnt = np.bincount(S, minlength=5)[:4].astype(float)
    bg = cnt / cnt.sum()
    bg = np.array([(bg[0] + bg[3]) / 2, (bg[1] + bg[2]) / 2, (bg[1] + bg[2]) / 2, (bg[0] + bg[3]) / 2])
    print("sequence", len(S), "bg", bg.round(3), "mean GC", gc.mean().round(3), f"{time.time() - t0:.0f}s", flush=True)

    # ---- PWMs, thresholds, filters (both strands)
    motifs = read_jaspar(a.jaspar)
    M = len(motifs)
    W = max(len(m["counts"]) for m in motifs)
    assert SEP >= W
    filt = np.zeros((2 * M, 5, W), np.float32)
    thr = np.zeros(2 * M, np.float32)
    for j, m in enumerate(motifs):
        pw = pwm_logodds(m["counts"], bg)
        w = len(pw)
        t = score_threshold(pw, bg, a.p)
        filt[j, :4, :w] = pw.T
        filt[M + j, :4, :w] = pw[::-1, ::-1].T  # reverse complement
        filt[j, 4, :w] = filt[M + j, 4, :w] = -1e4  # any N inside the motif span kills the match
        thr[j] = thr[M + j] = t
        m["threshold"], m["max_score"], m["width"] = float(t), float(pw.max(1).sum()), w
    filt_t = torch.from_numpy(filt).to(dev)
    thr_t = torch.from_numpy(thr).to(dev)[:, None]
    hit = torch.zeros((P, M), dtype=torch.bool, device=dev)
    S_t = torch.from_numpy(S).to(dev)
    po_t = torch.from_numpy(peak_of).to(dev).long()
    CH = 200_000
    n_hits = 0
    with torch.no_grad():
        for s in range(0, len(S), CH):
            seg = S_t[s:s + CH + W - 1].long()
            oh = torch.nn.functional.one_hot(seg, 5).T.float()[None]  # [1, 5, L]
            if oh.shape[2] < W:
                break
            o = torch.nn.functional.conv1d(oh, filt_t)[0]  # [2M, L-W+1]
            fi, pi = (o >= thr_t).nonzero(as_tuple=True)
            hit[po_t[s + pi], fi % M] = True
            n_hits += len(fi)
    print("scan done, hits", n_hits, f"{time.time() - t0:.0f}s", flush=True)
    del S_t, po_t, filt_t

    # ---- deviations
    peak_sum = np.asarray(X.sum(0)).ravel()
    keep = peak_sum > 0
    npk = hit[torch.from_numpy(keep).to(dev)].sum(0).cpu().numpy()
    mk = (npk >= a.min_peaks) & (npk <= a.max_frac_peaks * keep.sum())
    print(f"motifs kept {mk.sum()}/{M} ({a.min_peaks} <= peaks <= {a.max_frac_peaks:.0%} of peaks); median peaks/motif {np.median(npk[mk]):.0f}", flush=True)
    Mh = hit[:, torch.from_numpy(mk).to(dev)].float()  # [P, m]
    Mh[torch.from_numpy(~keep).to(dev)] = 0
    tot_cell = torch.from_numpy(np.asarray(X.sum(1)).ravel()).to(dev)
    ps = torch.from_numpy(peak_sum.astype(np.float32)).to(dev)
    row_chunks = []
    for s in range(0, N, 4000):
        xs = X[s:s + 4000].tocoo()
        row_chunks.append(torch.sparse_coo_tensor(np.vstack([xs.row, xs.col]), xs.data, xs.shape).coalesce().to(dev))


    def deviations(Mm):
        e = (ps @ Mm) / ps.sum()  # expected fraction of fragments in each motif's peaks
        obs_ = torch.cat([torch.sparse.mm(xc, Mm) for xc in row_chunks])
        exp_ = tot_cell[:, None] * e[None]
        return (obs_ - exp_) / exp_


    # background bins: accessibility quantile (25) x GC quantile within (25)
    rng = np.random.default_rng(0)
    acc = np.log10(peak_sum + 1)
    kidx = np.where(keep)[0]
    qa = pd.qcut(pd.Series(acc[kidx]).rank(method="first"), 25, labels=False).values
    bins = np.zeros(len(kidx), int)
    for b in range(25):
        mm = qa == b
        bins[mm] = b * 25 + pd.qcut(pd.Series(gc[kidx][mm]).rank(method="first"), 25, labels=False).values
    order = np.argsort(bins, kind="stable")
    bounds = np.r_[0, np.cumsum(np.bincount(bins))]
    with torch.no_grad():
        d0 = deviations(Mh)
        s1 = torch.zeros_like(d0)
        s2 = torch.zeros_like(d0)
        for b in range(a.n_bg):
            perm = np.arange(P)
            for k in range(len(bounds) - 1):
                g = kidx[order[bounds[k]:bounds[k + 1]]]
                perm[g] = rng.permutation(g)
            db = deviations(Mh[torch.from_numpy(perm).to(dev)])
            s1 += db
            s2 += db * db
        mu = s1 / a.n_bg
        sd = (s2 / a.n_bg - mu * mu).clamp(min=1e-12).sqrt() * np.sqrt(a.n_bg / (a.n_bg - 1))
        z = ((d0 - mu) / sd).cpu().numpy().astype(np.float32)
        dc = (d0 - mu).cpu().numpy().astype(np.float32)
    kept = [m for m, k in zip(motifs, mk) if k]
    meta = pd.DataFrame(dict(motif_id=[m["id"] for m in kept], tf=[m["name"] for m in kept],
                             width=[m["width"] for m in kept], threshold=[m["threshold"] for m in kept],
                             n_peaks=npk[mk], frac_peaks=npk[mk] / keep.sum(),
                             z_sd_across_cells=z.std(0), z_mean=z.mean(0)))
    meta.to_csv(f"{out}/motif_meta.csv", index=False)
    np.save(f"{out}/motif_z.npy", z)
    np.save(f"{out}/motif_dev.npy", dc)
    json.dump(list(sel["obs_name"].values), open(f"{out}/motif_obs_names.json", "w"))
    # sanity: motif z by timepoint
    tpv = sel["timepoint"].astype(str).values
    tab = pd.DataFrame({t: z[tpv == t].mean(0) for t in ["0h", "2.5h", "5h", "15h"]}, index=meta.tf)
    tab["d15"] = tab["15h"] - tab["0h"]
    print(tab.sort_values("d15").to_string(max_rows=60), flush=True)
    print("DONE", f"{time.time() - t0:.0f}s", flush=True)
