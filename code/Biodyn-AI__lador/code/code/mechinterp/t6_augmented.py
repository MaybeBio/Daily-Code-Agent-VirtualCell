"""
T6 REDONE IN AUGMENTED COORDINATES -- the sign that squared attention throws away.

THE QUESTION. Attention here is a = s^2 / sum s^2. A large NEGATIVE score gives a large attention
weight, so the forward pass never sees sign(s). The sign is still in the weights. Does it predict
the DIRECTION -- up or down -- of a gene's measured response to a CRISPRi knockdown?

WHY IT IS BEING RUN AGAIN. The first run (t6_sign.py) computed the score from M_qk = Wq^T Wk and
IGNORED the query and key biases. The model's real score is

    s_ij = (Wq x_i + bq) . (Wk x_j + bk) / sqrt(dh)

which is NOT x_i^T M_qk x_j. In augmented coordinates x~ = [x; 1], W~q = [Wq | bq],
W~k = [Wk | bk], the real score is x~_i^T M~ x~_j / sqrt(dh) with M~ = W~q^T W~k. Measured earlier,
1-14% of ||M~||^2 lives in the bias rows and columns, so the old run scored an object the model
does not use. Both versions are computed here so the size of the change is visible.

WHAT ELSE THE FIRST RUN GOT WRONG, and is fixed here:
  - ORIENTATION. Knocking down gene g changes the readout at gene h through a_{h,g}: gene h is the
    QUERY and gene g is the KEY. The first run used g as the query, i.e. the transpose. M~ is only
    about 55% symmetric, so this matters. Both orientations are computed.
  - CENTERING. Each head was z-scored before summing, which subtracts the mean and therefore FLIPS
    the sign of every entry between 0 and the mean. Scale-only (divide by RMS, no centering) keeps
    the true sign. Both are computed.
  - THE CEILING SET. The ceiling was measured on all perturbations, the accuracy on the small subset
    whose perturbed gene is in the model vocabulary. Here both use the same perturbations.
  - DEPTH. Log fold changes are computed after per-cell CP10K + log1p, so a difference in sequencing
    depth between perturbed and control cells cannot push every gene the same way.
  - THE PERTURBED GENE no longer has to be inside the scored gene panel. Its score row is built
    straight from its vocabulary id, which recovers perturbations the first run dropped.

PRE-REGISTERED PRIMARY ARM: augmented M~, source gene as the KEY, per-head z-score. That is the old
arm with the bias fixed and the orientation corrected. Everything else is secondary and is printed
only so the size of each choice is visible. Several arms are tested, so a single lucky pass in a
secondary arm is not a result.

CONTROLS, all required:
  1. sign-shuffle null -- randomise the predicted signs. This is the plan's null. It sits at 0.5 by
     construction, so on its own it cannot catch a predictor that just guesses "up" every time.
  2. within-row permutation null -- shuffle the predicted signs across target genes. This keeps the
     predictor's own up/down balance and destroys only the gene-to-gene pairing.
  3. wrong-gene null -- score a perturbation with a DIFFERENT perturbed gene's row.
  4. untrained twin -- the same architecture with random weights.
  5. cluster bootstrap over PERTURBED GENES, never over gene pairs.
  6. every accuracy quoted as a fraction of the measured SPLIT-HALF CEILING of that dataset.

KILL RULE. The plan's rule: publish only if the primary arm beats the sign-shuffle interval on BOTH
datasets, otherwise report a negative. The stricter rule used for the headline here: it must also
beat the within-row and wrong-gene nulls on both. Both verdicts are printed and stored.

WHAT THIS SCRIPT DOES NOT DO. The main read is a weights-only read: the layer-0 embedding of a gene
stands in for that gene's hidden state at every layer. Deeper layers are therefore approximated. A
second, optional pass measures the real in-context scores inside real cells and scores those too,
but only if enough gene pairs actually co-occur in the same cells.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse, json, math, re, sys, time, traceback
import numpy as np
import scipy.sparse as sp
import torch

sys.path.insert(0, "/workspace")
torch.set_grad_enabled(False)                      # rule 1: no gradients anywhere in this script
DEV = "cuda" if torch.cuda.is_available() else "cpu"

CTRL_WORDS = {"ctrl", "control", "ntc", "nt", "non-targeting", "nontargeting", "non_targeting",
              "unperturbed", "none", "dmso", "wt"}


def log(*a):
    print(*a, flush=True)


# ---------------------------------------------------------------- the two score matrices

def head_slice(at, hh):
    return slice(hh * at.dh, (hh + 1) * at.dh)


def M_plain(at, hh):
    """Wq^T Wk / sqrt(dh) for one head -- the object the first run used. Biases dropped."""
    sl = head_slice(at, hh)
    return (at.Wq.weight[sl, :].double().T @ at.Wk.weight[sl, :].double()) / math.sqrt(at.dh)


def M_aug(at, hh):
    """[Wq|bq]^T [Wk|bk] / sqrt(dh) for one head -- the object the model actually uses."""
    sl = head_slice(at, hh)
    Q = torch.cat([at.Wq.weight[sl, :].double(), at.Wq.bias[sl].double()[:, None]], 1)
    K = torch.cat([at.Wk.weight[sl, :].double(), at.Wk.bias[sl].double()[:, None]], 1)
    return (Q.T @ K) / math.sqrt(at.dh)


def identity_check(net, n=64, seed=0):
    """Does x~^T M~ y~ really equal (Wq x + bq).(Wk y + bk)/sqrt(dh)? Everything below is void
    unless the augmented error is ~1e-12. The plain error is reported too: that is the size of the
    mistake the first run made."""
    d = net.gene_emb.embedding_dim
    g = torch.Generator(device=DEV).manual_seed(seed)
    x = torch.randn(n, d, generator=g, device=DEV, dtype=torch.float64)
    y = torch.randn(n, d, generator=g, device=DEV, dtype=torch.float64)
    one = torch.ones(n, 1, device=DEV, dtype=torch.float64)
    xa, ya = torch.cat([x, one], 1), torch.cat([y, one], 1)
    e_aug, e_pln = [], []
    for blk in net.blocks:
        at = blk.attn
        for hh in range(at.h):
            sl = head_slice(at, hh)
            q = x @ at.Wq.weight[sl, :].double().T + at.Wq.bias[sl].double()
            k = y @ at.Wk.weight[sl, :].double().T + at.Wk.bias[sl].double()
            s_true = (q @ k.T) / math.sqrt(at.dh)
            den = float(s_true.norm()) + 1e-30
            e_aug.append(float((xa @ M_aug(at, hh) @ ya.T - s_true).norm()) / den)
            e_pln.append(float((x @ M_plain(at, hh) @ y.T - s_true).norm()) / den)
    return {"aug_max_rel_err": float(np.max(e_aug)),
            "aug_median_rel_err": float(np.median(e_aug)),
            "plain_median_rel_err": float(np.median(e_pln)),
            "plain_max_rel_err": float(np.max(e_pln)),
            "n_heads_checked": len(e_aug)}


def bias_share(net):
    """Share of ||M~||^2 that sits in the bias row and column -- what the first run threw away."""
    out = {}
    for li, blk in enumerate(net.blocks, start=1):
        at = blk.attn
        vals = []
        for hh in range(at.h):
            Ma = M_aug(at, hh)
            tot = float((Ma ** 2).sum())
            core = float((Ma[:-1, :-1] ** 2).sum())
            vals.append((tot - core) / max(tot, 1e-30))
        out[li] = {"median": float(np.median(vals)), "max": float(np.max(vals))}
    return out


@torch.no_grad()
def signed_scores(net, src_ids, tgt_ids, mean_bin, augmented, orient, center):
    """s between every perturbed gene and every scored gene, summed over all layers and heads.

    orient="key"   : the perturbed gene is the KEY and the scored gene is the QUERY. This is the
                     direction the forward pass uses when the scored gene reads from the
                     perturbed gene.
    orient="query" : the transpose. This is what the first run did.
    center=True    : per-head z-score (subtract the mean, divide by the sd) -- the first run's
                     normalisation. Note that subtracting the mean changes signs.
    center=False   : divide by the per-head RMS only, so the true sign of s is kept.
    """
    ns, nt = len(src_ids), len(tgt_ids)
    vb = torch.full((1,), int(mean_bin), device=DEV, dtype=torch.long)
    xs = (net.gene_emb(torch.tensor(src_ids, device=DEV)) + net.val_emb(vb)).double()
    xt = (net.gene_emb(torch.tensor(tgt_ids, device=DEV)) + net.val_emb(vb)).double()
    if augmented:
        xs = torch.cat([xs, torch.ones(ns, 1, device=DEV, dtype=torch.float64)], 1)
        xt = torch.cat([xt, torch.ones(nt, 1, device=DEV, dtype=torch.float64)], 1)
    tot = torch.zeros(ns, nt, device=DEV, dtype=torch.float64)
    for blk in net.blocks:
        at = blk.attn
        for hh in range(at.h):
            Mh = M_aug(at, hh) if augmented else M_plain(at, hh)
            if orient == "key":
                Mh = Mh.T
            s = xs @ Mh @ xt.T
            if center:
                s = (s - s.mean()) / (s.std() + 1e-12)
            else:
                s = s / (s.pow(2).mean().sqrt() + 1e-12)
            tot += s
    return tot.cpu().numpy()


# ---------------------------------------------------------------- data handling

def parse_label(lab, vocab_upper):
    """Turn a perturbation label into ("control"|"single"|"multi"|"unmapped", gene or None).

    Adamson labels look like "63(mod)_pBA580" or "Gal4-4(mod)": the plasmid suffix after "_" is
    dropped and "(mod)" / "gal4" mark a control. Norman labels look like "AHR+ctrl" or "AHR+KLF1".
    A label carrying a control marker is still treated as a perturbation if what is left really is
    a gene the model knows, so a real gene named inside a "(mod)" label is not silently pooled into
    the control group.
    """
    core = str(lab).split("_")[0]
    low = core.lower()
    stripped = re.sub(r"\(.*?\)", "", core).strip()
    toks = [t.strip() for t in re.split(r"[+,;/|]", stripped) if t.strip()]
    toks = [t for t in toks if t.lower() not in CTRL_WORDS]
    genes = [t.upper() for t in toks if t.upper() in vocab_upper]
    marker = ("(mod)" in low) or ("gal4" in low) or (str(lab).lower() in CTRL_WORDS)
    if len(genes) == 1:
        return "single", genes[0]
    if len(genes) > 1:
        return "multi", None
    if marker or len(toks) == 0:
        return "control", None
    return "unmapped", None


def pick_symbols(A, vocab):
    """Choose the gene-name field that matches the model vocabulary best, and say the hit rate."""
    cands = [("var index", np.array([str(v) for v in A.var.index]))]
    for c in ("gene_name", "gene_symbols", "gene_symbol", "symbol", "feature_name", "gene_names"):
        if c in A.var.columns:
            cands.append(("var." + c, np.array([str(v) for v in A.var[c].values])))
    best, rep = None, []
    for nm, arr in cands:
        for how, a2 in (("as is", arr), ("uppercased", np.array([s.upper() for s in arr]))):
            hit = float(np.mean([s in vocab for s in a2]))
            rep.append((nm + " " + how, hit))
            if best is None or hit > best[0]:
                best = (hit, a2, nm + " " + how)
    return best[1], best[0], best[2], rep


def normalise(X):
    """Per-cell CP10K then log1p, but only if the matrix holds raw integer counts."""
    X = X.tocsr() if sp.issparse(X) else sp.csr_matrix(np.asarray(X))
    X = X.astype(np.float32)
    d = X.data
    smp = d[:200000]
    raw = bool(smp.size) and bool(np.allclose(smp, np.round(smp)))
    if raw:
        tot = np.asarray(X.sum(1)).ravel()
        tot[tot == 0] = 1.0
        X = sp.diags((1e4 / tot).astype(np.float32)) @ X
        X = X.tocsr()
        X.data = np.log1p(X.data)
    return X, raw


def pseudobulk(Xn, rows):
    return np.asarray(Xn[rows].mean(0)).ravel()


def split_half_ceiling(Xn, rows_by_label, ctrl_rows, panel_cols, self_col_of_label,
                       rng, eps=1e-9, min_targets=50, n_boot=2000):
    """How well does the measured sign agree with ITSELF on disjoint halves of the same cells?

    Both the perturbed cells AND the control cells are split, so the two halves share no cell at
    all. Sharing the control pseudobulk between halves would correlate their noise and inflate this
    number. This is a half-sized measurement, so it slightly understates the reproducibility of the
    full-data sign it is used as a ceiling for.
    """
    accs, keys = [], []
    c = np.array(ctrl_rows)
    rng.shuffle(c)
    c1, c2 = c[:len(c) // 2], c[len(c) // 2:]
    if len(c1) < 5 or len(c2) < 5:
        return {"ceiling": float("nan"), "n": 0}
    pb_c1, pb_c2 = pseudobulk(Xn, c1), pseudobulk(Xn, c2)
    for lab, rows in rows_by_label.items():
        r = np.array(rows)
        rng.shuffle(r)
        h1, h2 = r[:len(r) // 2], r[len(r) // 2:]
        if len(h1) < 5 or len(h2) < 5:
            continue
        a = (pseudobulk(Xn, h1) - pb_c1)[panel_cols]
        b = (pseudobulk(Xn, h2) - pb_c2)[panel_cols]
        ok = (np.abs(a) > eps) & (np.abs(b) > eps)
        sc = self_col_of_label.get(lab)
        if sc is not None:
            ok[sc] = False
        if ok.sum() < min_targets:
            continue
        accs.append(float((np.sign(a[ok]) == np.sign(b[ok])).mean()))
        keys.append(lab)
    if not accs:
        return {"ceiling": float("nan"), "n": 0}
    accs = np.array(accs)
    bs = [accs[rng.integers(0, len(accs), len(accs))].mean() for _ in range(min(n_boot, 2000))]
    return {"ceiling": float(accs.mean()),
            "ci": [float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))],
            "n": int(len(accs))}


# ---------------------------------------------------------------- scoring and controls

def row_scores(pred, meas, ok, rng, n_rep):
    """Accuracy of the predicted sign, plus two nulls that keep something the shuffle destroys."""
    m = np.sign(meas[ok])
    p = np.sign(pred[ok])
    acc = float((p == m).mean())
    n = len(p)
    sh, pm = [], []
    for _ in range(n_rep):
        flip = np.where(rng.random(n) < 0.5, -1.0, 1.0)
        sh.append(float(((p * flip) == m).mean()))
        pm.append(float((p[rng.permutation(n)] == m).mean()))
    return acc, float(np.mean(sh)), float(np.mean(pm))


def wrong_gene_scores(S, src_idx_of_row, meas, valid, rng, n_rep, src_cover=None, min_targets=1):
    """Score each perturbation with a DIFFERENT perturbed gene's row. Keeps the predictor's own
    up/down balance and its correlation structure, destroys only which gene it belongs to.

    src_cover: for a score matrix that is not dense -- the in-context arm, where a pair only has a
    score if the two genes actually co-occurred in enough cells -- this is the (n_src, n_tgt) mask
    of which entries exist. It is REQUIRED there. Row r's valid mask says which targets row r has
    data for, but the substituted source gene j has data for a different set. Scoring j on r's
    positions reads uncovered entries, which are exactly 0, and np.sign(0) matches neither +1 nor
    -1, so every uncovered position counts as a miss. That drove this null to 0.14 -- impossible
    for a sign-matching accuracy -- and would have let a dead arm "beat the wrong-gene control".
    Only positions BOTH genes have data for are compared.

    Rows that are not scored anywhere else are skipped rather than averaged over an empty slice.
    """
    out = np.full(meas.shape[0], np.nan)
    uq = np.unique(src_idx_of_row)
    if len(uq) < 2:
        return out
    for r in range(meas.shape[0]):
        ok0 = valid[r]
        if ok0.sum() < min_targets:
            continue
        alt = uq[uq != src_idx_of_row[r]]
        if alt.size == 0:
            continue
        vals = []
        for _ in range(n_rep):
            j = int(rng.choice(alt))
            ok = (ok0 & src_cover[j]) if src_cover is not None else ok0
            if ok.sum() < min_targets:
                continue
            vals.append(float((np.sign(S[j][ok]) == np.sign(meas[r][ok])).mean()))
        if vals:
            out[r] = float(np.mean(vals))
    return out


def boot_draws(arrs, clusters, n_boot, rng):
    """Cluster bootstrap over PERTURBED GENES. Rows of the same gene move together."""
    uq = np.unique(clusters)
    idx_by = {k: np.where(clusters == k)[0] for k in uq}
    keys = list(arrs)
    draws = {k: np.empty(n_boot) for k in keys}
    for b in range(n_boot):
        pick = rng.choice(uq, len(uq), replace=True)
        idx = np.concatenate([idx_by[k] for k in pick])
        for k in keys:
            draws[k][b] = np.nanmean(arrs[k][idx])
    return draws


def ci(v):
    return [float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))]


def frac_of_ceiling(acc, ceil):
    """Accuracy as a share of what the measurement reproduces about itself. If the ceiling is at
    chance the dataset cannot test anything, so this returns nothing rather than a huge number."""
    if not np.isfinite(ceil) or ceil <= 0.52:
        return float("nan")
    return 100.0 * (acc - 0.5) / (ceil - 0.5)


def evaluate(S, src_idx_of_row, meas, valid, clusters, seed, n_boot, n_rep, min_targets,
             src_cover=None):
    """One arm: accuracy, three nulls, cluster-bootstrapped paired differences."""
    rng = np.random.default_rng(seed)
    rows, acc, sh, pm = [], [], [], []
    for r in range(meas.shape[0]):
        if valid[r].sum() < min_targets:
            continue
        a, s_, p_ = row_scores(S[src_idx_of_row[r]], meas[r], valid[r], rng, n_rep)
        rows.append(r); acc.append(a); sh.append(s_); pm.append(p_)
    if len(rows) < 5:
        return None
    rows = np.array(rows)
    wg = wrong_gene_scores(S, src_idx_of_row, meas, valid, np.random.default_rng(seed + 1), n_rep,
                           src_cover, min_targets)[rows]
    arrs = {"acc": np.array(acc), "shuffle": np.array(sh), "perm": np.array(pm), "wrong": wg}
    arrs["d_shuffle"] = arrs["acc"] - arrs["shuffle"]
    arrs["d_perm"] = arrs["acc"] - arrs["perm"]
    arrs["d_wrong"] = arrs["acc"] - arrs["wrong"]
    dr = boot_draws(arrs, clusters[rows], n_boot, np.random.default_rng(seed + 2))
    out = {k: float(np.nanmean(arrs[k])) for k in arrs}
    out.update({k + "_ci": ci(dr[k]) for k in arrs})
    out["n_rows"] = int(len(rows))
    out["n_genes"] = int(len(np.unique(clusters[rows])))
    out["mean_targets_per_row"] = float(valid[rows].sum(1).mean())
    out["frac_pred_up"] = float(np.mean([(np.sign(S[src_idx_of_row[r]][valid[r]]) > 0).mean()
                                         for r in rows]))
    out["frac_meas_up"] = float(np.mean([(np.sign(meas[r][valid[r]]) > 0).mean() for r in rows]))
    out["beats_shuffle"] = bool(out["d_shuffle_ci"][0] > 0)
    out["beats_perm"] = bool(out["d_perm_ci"][0] > 0)
    out["beats_wrong"] = bool(np.isfinite(out["d_wrong"]) and out["d_wrong_ci"][0] > 0)
    # kept so a second arm scored on the same rows can be compared to this one, paired per
    # perturbation, instead of only sitting next to it in the printed table
    out["rows"] = [int(x) for x in rows]
    out["acc_per_row"] = [float(x) for x in arrs["acc"]]
    return out


def paired_arm_delta(a, b, clusters, n_boot, seed):
    """Accuracy of arm a minus arm b, paired per perturbation, bootstrapped over PERTURBED GENES.

    Both arms must have been scored on the same rows; the caller checks that.
    """
    da = np.asarray(a, dtype=np.float64) - np.asarray(b, dtype=np.float64)
    dr = boot_draws({"d": da}, clusters, n_boot, np.random.default_rng(seed))
    c = ci(dr["d"])
    return {"delta": float(np.nanmean(da)), "ci": c, "beats": bool(np.isfinite(c[0]) and c[0] > 0)}


# ---------------------------------------------------------------- the in-context pass

@torch.no_grad()
def context_pass(M, counts_raw, cols, ids, src_ids, tgt_ids, cell_rows, bs=4, max_cells=300):
    """Run real cells through the model and read the REAL scores, biases and all.

    Returns (a) how often s is negative and how much attention mass negative scores carry, and
    (b) the mean in-context score for every perturbed-gene / scored-gene pair that actually
    co-occurs in a cell, with the number of cells behind each pair.
    """
    net = M.net
    V = net.gene_emb.num_embeddings
    src_of = torch.full((V,), -1, dtype=torch.long, device=DEV)
    tgt_of = torch.full((V,), -1, dtype=torch.long, device=DEV)
    src_of[torch.tensor(src_ids, device=DEV)] = torch.arange(len(src_ids), device=DEV)
    tgt_of[torch.tensor(tgt_ids, device=DEV)] = torch.arange(len(tgt_ids), device=DEV)
    ns, nt = len(src_ids), len(tgt_ids)
    nH = sum(b.attn.h for b in net.blocks)
    sums = torch.zeros(nH, ns * nt, device=DEV, dtype=torch.float32)
    cnts = torch.zeros(ns * nt, device=DEV, dtype=torch.float32)
    neg_frac, neg_mass = [], []

    # A perturbed gene is often lowly expressed, so it may not survive the top-512 truncation.
    # Tokenise a larger pool of control cells and keep the ones that actually contain one.
    pool = np.array(cell_rows)[:max_cells * 3]
    rng = np.random.default_rng(0)
    G, Vv, NN = M.tokenize(counts_raw[pool], cols, ids, rng)
    g, v, pad = M._pack(G, Vv, NN)
    have = ((src_of[g] >= 0) & (~pad)).sum(1).cpu().numpy()
    order = np.argsort(-have, kind="stable")[:max_cells]
    keepc = order[have[order] > 0]
    if len(keepc) < 16:
        keepc = order                                  # too few: sign statistics are still valid
    rows = pool[keepc]
    kt = torch.as_tensor(np.ascontiguousarray(keepc), dtype=torch.long, device=g.device)
    g, v, pad = g[kt], v[kt], pad[kt]
    for i0 in range(0, g.shape[0], bs):
        gb, vb, pb = g[i0:i0 + bs], v[i0:i0 + bs], pad[i0:i0 + bs]
        si = torch.where(pb, torch.full_like(gb, -1), src_of[gb])
        ti = torch.where(pb, torch.full_like(gb, -1), tgt_of[gb])
        x = net.gene_emb(gb) + net.val_emb(vb)
        off = 0
        for blk in net.blocks:
            at = blk.attn
            B, L, _ = x.shape
            q = at.Wq(x).view(B, L, at.h, at.dh).transpose(1, 2)
            k = at.Wk(x).view(B, L, at.h, at.dh).transpose(1, 2)
            s = (q @ k.transpose(-2, -1)) / math.sqrt(at.dh)
            s = s.masked_fill(pb[:, None, None, :], 0.0)
            a = s * s
            a = a / (a.sum(-1, keepdim=True) + 1e-6)
            keep = (~pb)[:, None, :, None] & (~pb)[:, None, None, :]
            nk = (keep.sum() * at.h).clamp(min=1)      # keep has one head slot, s has at.h
            neg_frac.append(float(((s < 0) & keep).sum() / nk))
            neg_mass.append(float((a * ((s < 0) & keep)).sum() /
                                  (a * keep).sum().clamp(min=1e-9)))
            for b in range(B):
                js = (si[b] >= 0).nonzero().flatten()
                it = (ti[b] >= 0).nonzero().flatten()
                if js.numel() == 0 or it.numel() == 0:
                    continue
                # s[b, h, query, key]: query = scored gene, key = perturbed gene
                sub = s[b][:, it, :][:, :, js]                       # (h, ni, nj)
                idx = (si[b][js][None, :] * nt + ti[b][it][:, None]).reshape(-1)
                sums[off:off + at.h].index_add_(1, idx, sub.reshape(at.h, -1).float())
                if off == 0:
                    cnts.index_add_(0, idx, torch.ones_like(idx, dtype=torch.float32))
            off += at.h
            x = blk.norm1(x + at(x, pb))
            x = blk.norm2(x + blk.ffn(x))
    return {"neg_frac": float(np.mean(neg_frac)), "neg_mass": float(np.mean(neg_mass)),
            "n_cells": int(len(rows))}, sums, cnts, ns, nt


def context_matrix(sums, cnts, ns, nt, min_pairs):
    """Mean in-context score per pair, z-scored per head, summed over heads."""
    ok = cnts >= min_pairs
    if int(ok.sum()) == 0:
        return None, None
    mean = sums / cnts.clamp(min=1.0)
    tot = torch.zeros(ns * nt, device=sums.device, dtype=torch.float64)
    for h in range(sums.shape[0]):
        z = mean[h][ok].double()
        tot[ok] += (z - z.mean()) / (z.std() + 1e-12)
    return tot.reshape(ns, nt).cpu().numpy(), ok.reshape(ns, nt).cpu().numpy()


# ---------------------------------------------------------------- main

ARMS = [
    ("aug/key/z (PRIMARY)",     dict(augmented=True,  orient="key",   center=True)),
    ("plain/key/z",             dict(augmented=False, orient="key",   center=True)),
    ("aug/query/z",             dict(augmented=True,  orient="query", center=True)),
    ("plain/query/z (old run)", dict(augmented=False, orient="query", center=True)),
    ("aug/key/scale",           dict(augmented=True,  orient="key",   center=False)),
]
PRIMARY = ARMS[0][0]


def run_dataset(tag, path, M, Mrand, args, rep):
    import anndata as ad
    log("\n" + "-" * 100)
    log("  %s" % tag)
    log("-" * 100)
    A = ad.read_h5ad(path)
    vocab = M.vocab
    vocab_upper = {k.upper(): v for k, v in vocab.items()}
    sym, hit, how, allhits = pick_symbols(A, vocab)
    log("    gene names: using %s, %.1f%% of %d genes are in the model vocabulary"
        % (how, 100 * hit, len(sym)))
    if hit < 0.20:
        log("    gene names match the vocabulary too poorly -- skipping this dataset")
        return
    cands = [c for c in ("perturbation", "condition", "gene", "guide_id", "gene_id",
                         "guide_identity", "perturbation_name") if c in A.obs.columns]
    if not cands:
        log("    no perturbation column found in obs -- skipping"); return
    best = None
    for c in cands:
        lb = A.obs[c].astype(str).values
        ks = {p: parse_label(p, vocab_upper) for p in set(lb)}
        n_single = sum(1 for k, _ in ks.values() if k == "single")
        n_ctrl = int(np.isin(lb, [p for p, (k, _) in ks.items() if k == "control"]).sum())
        log("    column '%s': %d distinct labels, %d single-gene, %d control cells"
            % (c, len(ks), n_single, n_ctrl))
        score = n_single if n_ctrl >= 30 else -1
        if best is None or score > best[0]:
            best = (score, c, lb, ks)
    col, lab, kinds = best[1], best[2], best[3]
    log("    using perturbation column '%s'" % col)
    ctrl_labels = sorted(p for p, (k, _) in kinds.items() if k == "control")
    single = {p: gn for p, (k, gn) in sorted(kinds.items()) if k == "single"}
    multi = sorted(p for p, (k, _) in kinds.items() if k == "multi")
    unmapped = sorted(p for p, (k, _) in kinds.items() if k == "unmapped")
    ctrl_mask = np.isin(lab, ctrl_labels)
    log("    controls: %d labels, %d cells   e.g. %s"
        % (len(ctrl_labels), int(ctrl_mask.sum()), ctrl_labels[:4]))
    log("    single-gene perturbations kept: %d labels" % len(single))
    log("    dropped: %d multi-gene labels, %d labels whose gene is not in the model vocabulary"
        % (len(multi), len(unmapped)))
    if unmapped:
        log("      not in vocabulary, first few: %s" % unmapped[:8])
    if int(ctrl_mask.sum()) < 30 or not single:
        log("    not enough control cells or no usable perturbation -- skipping"); return

    # measured log fold changes, depth-normalised
    Xn, was_raw = normalise(A.X)
    log("    expression matrix looked like %s, so log fold change = %s"
        % ("raw counts" if was_raw else "already normalised values",
           "log1p(CP10K) perturbed minus control" if was_raw else "mean perturbed minus mean control"))
    ctrl_rows = np.where(ctrl_mask)[0]
    pb_ctrl = pseudobulk(Xn, ctrl_rows)

    # the scored gene panel: genes the model knows, most expressed in control cells
    in_vocab = np.array([s in vocab for s in sym])
    cand = np.where(in_vocab)[0]
    cand = cand[np.argsort(-pb_ctrl[cand])][:args.n_genes]
    panel_cols = np.sort(cand)
    tgt_ids = [int(vocab[sym[c]]) for c in panel_cols]
    col_of_sym = {}
    for i, c in enumerate(panel_cols):
        col_of_sym.setdefault(sym[c].upper(), i)
    log("    scored gene panel: %d genes" % len(panel_cols))

    # one row per perturbation label with enough cells
    rows_by_label, meas_rows, src_syms, self_cols, labels = {}, [], [], {}, []
    n_small = 0
    for p, gn in sorted(single.items()):
        r = np.where(lab == p)[0]
        if len(r) < args.min_cells:
            n_small += 1; continue
        d = (pseudobulk(Xn, r) - pb_ctrl)[panel_cols]
        rows_by_label[p] = r
        meas_rows.append(d); src_syms.append(gn); labels.append(p)
        sc = col_of_sym.get(gn)
        self_cols[p] = sc
    log("    dropped %d labels with fewer than %d cells" % (n_small, args.min_cells))
    if len(meas_rows) < 5:
        log("    fewer than 5 usable perturbations -- skipping"); return
    meas = np.array(meas_rows)
    labels = np.array(labels)
    src_syms = np.array(src_syms)
    uq_src = sorted(set(src_syms.tolist()))
    src_ids = [int(vocab_upper[s]) for s in uq_src]
    src_index = np.array([uq_src.index(s) for s in src_syms])
    log("    usable perturbations: %d labels covering %d distinct genes"
        % (len(labels), len(uq_src)))

    valid = np.abs(meas) > args.eps
    for r, p in enumerate(labels):
        sc = self_cols.get(p)
        if sc is not None:
            valid[r, sc] = False                       # never score a gene against itself
    log("    scored gene pairs per perturbation: median %d" % int(np.median(valid.sum(1))))

    # the input bin a gene is given in the weights-only read
    cols, ids = M.map_genes(sym)
    Gt, Vt, NNt = M.tokenize(A.X[ctrl_rows[:min(200, len(ctrl_rows))]], cols, ids,
                             np.random.default_rng(0))
    gt, vt, padt = M._pack(Gt, Vt, NNt)
    mean_bin = int(round(float(vt[~padt].float().mean())))
    mean_bin = int(np.clip(mean_bin, 0, M.N_BINS - 1))
    log("    expression bin used for the weights-only read: %d of 0..%d"
        % (mean_bin, M.N_BINS - 1))

    ceil = split_half_ceiling(Xn, rows_by_label, ctrl_rows, panel_cols, self_cols,
                              np.random.default_rng(args.seed + 7), args.eps, args.min_targets,
                              args.n_boot)
    log("    split-half ceiling: %.4f over %d perturbations  (both halves use disjoint cells)"
        % (ceil["ceiling"], ceil["n"]))
    ceil["usable"] = bool(np.isfinite(ceil["ceiling"]) and ceil["ceiling"] > 0.52)
    if not ceil["usable"]:
        log("    WARNING: the measured signs barely agree with themselves, so this dataset cannot"
            " test any predictor. Accuracies below are shown but the ceiling share is not.")

    res = {}
    for name, kw in ARMS:
        S = signed_scores(M.net, src_ids, tgt_ids, mean_bin, **kw)
        res[name] = evaluate(S, src_index, meas, valid, src_syms, args.seed, args.n_boot,
                             args.n_rep, args.min_targets)
        if name == PRIMARY:
            S_primary = S
    S_rand = signed_scores(Mrand.net, src_ids, tgt_ids, mean_bin, **ARMS[0][1])
    res["untrained twin"] = evaluate(S_rand, src_index, meas, valid, src_syms, args.seed,
                                     args.n_boot, args.n_rep, args.min_targets)
    # The twin is a required control, so it has to be COMPARED, not just printed next to the
    # primary arm. Both arms are scored on the same rows (the row filter depends only on `valid`),
    # so the difference can be paired per perturbation and bootstrapped over perturbed genes.
    twin_cmp = None
    p0, t0_ = res[PRIMARY], res["untrained twin"]
    if p0 is not None and t0_ is not None and p0["rows"] == t0_["rows"]:
        twin_cmp = paired_arm_delta(p0["acc_per_row"], t0_["acc_per_row"],
                                    src_syms[np.array(p0["rows"])], args.n_boot, args.seed + 3)
    elif p0 is not None and t0_ is not None:
        twin_cmp = {"error": "primary and twin were scored on different perturbations"}

    # sensitivity: only the genes that moved most, where the measured sign is most reliable
    strong = np.zeros_like(valid)
    for r in range(meas.shape[0]):
        ok = valid[r]
        if ok.sum() < args.min_targets:
            continue
        thr = np.percentile(np.abs(meas[r][ok]), 80)
        strong[r] = ok & (np.abs(meas[r]) >= thr)
    top_key = PRIMARY + " top-20% responses"
    res[top_key] = evaluate(S_primary, src_index, meas, strong, src_syms, args.seed, args.n_boot,
                            args.n_rep, max(20, args.min_targets // 4))

    ctx_stats, ctx_res, ctx_cov = None, None, None
    if args.in_context:
        try:
            cell_rows = ctrl_rows
            ctx_stats, sums, cnts, ns, nt = context_pass(M, A.X, cols, ids, src_ids, tgt_ids,
                                                         cell_rows, args.ctx_bs, args.ctx_cells)
            log("    inside real cells: %.1f%% of scores are negative, and negative scores carry"
                " %.1f%% of the attention mass" % (100 * ctx_stats["neg_frac"],
                                                   100 * ctx_stats["neg_mass"]))
            Sc, okc = context_matrix(sums, cnts, ns, nt, args.min_pairs)
            if Sc is None:
                log("    no gene pair co-occurred in enough cells -- in-context arm skipped")
            else:
                vc = valid & okc[src_index]
                ctx_cov = {"pairs_with_data": int(okc.sum()),
                           "median_targets_per_row": float(np.median(vc.sum(1)))}
                log("    in-context coverage: %d pairs seen in at least %d cells, median %d scored"
                    " genes per perturbation" % (okc.sum(), args.min_pairs,
                                                 int(np.median(vc.sum(1)))))
                ctx_res = evaluate(Sc, src_index, meas, vc, src_syms, args.seed, args.n_boot,
                                   args.n_rep, max(20, args.min_targets // 4),
                                   src_cover=okc)
                if ctx_res is None:
                    log("    too few perturbations survive the co-occurrence filter -- skipped")
            del sums, cnts
        except Exception:
            log("    the in-context pass failed; the weights-only result is unaffected:")
            log(traceback.format_exc())

    # ---- table
    log("")
    log("    %-30s %8s %8s %8s %8s %22s %9s" %
        ("arm", "acc", "shuffle", "perm", "wrong", "acc minus shuffle [95%]", "% ceiling"))
    def line(nm, r):
        if r is None:
            log("    %-30s   (not enough perturbations)" % nm); return
        frac = frac_of_ceiling(r["acc"], ceil["ceiling"])
        fs = "      n/a" if not np.isfinite(frac) else "%8.1f%%" % frac
        log("    %-30s %8.4f %8.4f %8.4f %8.4f %+7.4f[%+.3f,%+.3f] %s" %
            (nm, r["acc"], r["shuffle"], r["perm"], r["wrong"], r["d_shuffle"],
             r["d_shuffle_ci"][0], r["d_shuffle_ci"][1], fs))
    for name, _ in ARMS:
        line(name, res[name])
    line("untrained twin", res["untrained twin"])
    line(top_key.replace(" responses", ""), res[top_key])
    if ctx_res is not None:
        line("in-context real scores", ctx_res)
    p = res[PRIMARY]
    if p is not None:
        log("    primary arm predicts 'up' for %.1f%% of pairs; %.1f%% of the measured changes"
            " are up" % (100 * p["frac_pred_up"], 100 * p["frac_meas_up"]))
    if twin_cmp and "delta" in twin_cmp:
        log("    primary arm minus untrained twin: %+.4f [%+.4f, %+.4f]  %s"
            % (twin_cmp["delta"], twin_cmp["ci"][0], twin_cmp["ci"][1],
               "the trained weights beat random ones"
               if twin_cmp["beats"] else "NO BETTER THAN RANDOM WEIGHTS"))
    elif twin_cmp:
        log("    primary arm vs untrained twin: %s" % twin_cmp["error"])

    rep[tag] = {"n_perturbation_labels": int(len(labels)), "n_perturbed_genes": len(uq_src),
                "n_dropped_multi": len(multi), "n_dropped_not_in_vocab": len(unmapped),
                "n_dropped_too_few_cells": n_small, "n_control_cells": int(ctrl_mask.sum()),
                "n_scored_genes": int(len(panel_cols)), "gene_name_field": how,
                "gene_name_hit_rate": hit, "matrix_was_raw_counts": was_raw,
                "mean_bin": mean_bin, "split_half_ceiling": ceil,
                "arms": res, "primary_vs_untrained_twin": twin_cmp,
                "in_context_stats": ctx_stats, "in_context": ctx_res,
                "in_context_coverage": ctx_cov}
    del A, Xn
    if DEV == "cuda":
        torch.cuda.empty_cache()


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--ckpt", default="/workspace/gen1/scratch_bilinear_314M.pt")
    ap.add_argument("--out", default="/workspace/out/t6_augmented.json")
    ap.add_argument("--data-dir", default="/workspace/data",
                    help="folder holding adamson.h5ad and norman.h5ad")
    ap.add_argument("--n-genes", type=int, default=1500, help="scored genes per dataset")
    ap.add_argument("--min-cells", type=int, default=30, help="cells needed per perturbation")
    ap.add_argument("--min-targets", type=int, default=50, help="scored genes needed per row")
    ap.add_argument("--eps", type=float, default=1e-9, help="a change smaller than this has no sign")
    ap.add_argument("--n-boot", type=int, default=2000)
    ap.add_argument("--n-rep", type=int, default=20, help="repeats inside each null")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--in-context", type=int, default=1)
    ap.add_argument("--ctx-cells", type=int, default=300)
    ap.add_argument("--ctx-bs", type=int, default=4)
    ap.add_argument("--min-pairs", type=int, default=20, help="cells a pair needs in-context")
    args = ap.parse_args()

    import embedders as E
    t0 = time.time()
    log("=" * 100)
    log("T6 AUGMENTED -- does the sign that squared attention discards predict the direction")
    log("                of a gene's response to a knockdown?")
    log("=" * 100)

    M = E.Scratch(args.ckpt, "t6aug", layer=-1)
    Mrand = E.Scratch(args.ckpt, "t6aug_rand", layer=-1, random_init=True)
    rep = {"config": vars(args)}

    log("\n  STEP 1 -- is the augmented score really the model's score?")
    idc = identity_check(M.net)
    log("    augmented form vs the model's own (Wq x + bq).(Wk y + bk): max relative error %.3e"
        % idc["aug_max_rel_err"])
    log("    plain Wq^T Wk (what the first run used):                  median relative error %.3e"
        % idc["plain_median_rel_err"])
    log("    EVERYTHING BELOW IS VOID unless the augmented error is about 1e-12 or smaller.")
    ok_identity = idc["aug_max_rel_err"] < 1e-9
    log("    identity check: %s" % ("PASS" if ok_identity else "FAIL -- do not use these numbers"))
    rep["identity_check"] = idc
    rep["identity_ok"] = bool(ok_identity)
    assert ok_identity, "augmented score does not reproduce the model's score -- stopping"

    bs_ = bias_share(M.net)
    picks = sorted({1, max(1, len(M.net.blocks) // 2), len(M.net.blocks)})
    log("\n  STEP 2 -- how much of the score did the first run drop?")
    log("    share of ||M~||^2 living in the bias row and column:")
    for li in picks:
        log("      layer %-3d  median %.3f   max %.3f" % (li, bs_[li]["median"], bs_[li]["max"]))
    allmed = float(np.median([v["median"] for v in bs_.values()]))
    log("    across all %d layers the median share is %.3f" % (len(bs_), allmed))
    rep["bias_share_by_layer"] = {str(k): v for k, v in bs_.items()}
    rep["bias_share_median_all_layers"] = allmed

    log("\n  STEP 3 -- score the sign against measured knockdown responses")
    for tag, path in (("adamson", os.path.join(args.data_dir, "adamson.h5ad")),
                      ("norman", os.path.join(args.data_dir, "norman.h5ad"))):
        try:
            run_dataset(tag, path, M, Mrand, args, rep)
        except Exception:
            log("    %s failed:" % tag)
            log(traceback.format_exc())

    # ---- verdict
    log("\n" + "=" * 100)
    dsets = [k for k in ("adamson", "norman") if k in rep]
    prim = {k: rep[k]["arms"].get(PRIMARY) for k in dsets}
    twincmp = {k: rep[k].get("primary_vs_untrained_twin") for k in dsets}
    beats_twin = {k: bool(twincmp[k] and twincmp[k].get("beats")) for k in dsets}
    pass_shuf = [k for k in dsets if prim[k] and prim[k]["beats_shuffle"]]
    pass_all = [k for k in dsets if prim[k] and prim[k]["beats_shuffle"]
                and prim[k]["beats_perm"] and prim[k]["beats_wrong"] and beats_twin[k]]
    for k in dsets:
        r = prim[k]
        if r is None:
            log("  %-8s no usable result" % k); continue
        c = rep[k]["split_half_ceiling"]["ceiling"]
        frac = frac_of_ceiling(r["acc"], c)
        fs = ("that is %.1f%% of what the data itself reproduces" % frac if np.isfinite(frac)
              else "the ceiling is at chance, so no share can be quoted")
        log("  %-8s primary arm %.4f, sign-shuffle %.4f, difference %+.4f [%+.4f, %+.4f];"
            " ceiling %.4f, %s"
            % (k, r["acc"], r["shuffle"], r["d_shuffle"], r["d_shuffle_ci"][0],
               r["d_shuffle_ci"][1], c, fs))
    log("")
    log("  Plan rule: publish only if the primary arm beats the sign-shuffle null on BOTH datasets.")
    log("  Beat it on: %s (%d of %d)" % (", ".join(pass_shuf) or "neither", len(pass_shuf), len(dsets)))
    log("  Stricter rule used here: it must also beat the within-row null, the wrong-gene null and")
    log("  the untrained twin.")
    log("  Beat all four on: %s (%d of %d)"
        % (", ".join(pass_all) or "neither", len(pass_all), len(dsets)))
    for k in dsets:
        t = twincmp[k]
        if t and "delta" in t:
            log("  %-8s primary minus untrained twin %+.4f [%+.4f, %+.4f]  %s"
                % (k, t["delta"], t["ci"][0], t["ci"][1],
                   "beats it" if t["beats"] else "does NOT beat it"))
        else:
            log("  %-8s untrained-twin comparison unavailable" % k)
    bad_ceiling = [k for k in dsets if not rep[k]["split_half_ceiling"].get("usable", False)]
    if bad_ceiling:
        log("  Note: on %s the measured signs do not reproduce themselves, so that dataset cannot"
            " support a claim either way." % ", ".join(bad_ceiling))
    if len(dsets) < 2:
        log("  Note: only %d of the 2 datasets gave a usable result, so the two-dataset rule"
            " cannot be met." % len(dsets))
    publish = len(pass_all) >= 2 and len(dsets) >= 2 and not bad_ceiling
    log("")
    if publish:
        log("  VERDICT: POSITIVE. The sign the squared attention throws away does predict which way"
            " a gene moves when another gene is knocked down, on both datasets, and it survives"
            " every control. Quote the numbers as a share of the split-half ceiling.")
    elif len(pass_shuf) >= 2:
        log("  VERDICT: NEGATIVE for the headline. It clears the weak sign-shuffle null on both"
            " datasets but not the nulls that keep the predictor's own up/down balance, so the"
            " apparent signal is a guessing bias, not gene-specific knowledge.")
    else:
        log("  VERDICT: NEGATIVE. Fixing the biases and the orientation did not rescue the sign"
            " channel. The sign in the weights does not predict the direction of a knockdown"
            " response on both datasets, so this stays a negative result.")
    log("  Reminder: several arms were tested. Only the pre-registered primary arm counts. A pass"
        " in a secondary arm alone is not a result.")
    log("  Reminder: this is a weights-only read. The layer-0 embedding stands in for every layer's"
        " hidden state, except in the in-context arm where it is measured directly.")
    rep["verdict"] = {"primary_arm": PRIMARY, "datasets": dsets,
                      "datasets_with_unusable_ceiling": bad_ceiling,
                      "beats_untrained_twin_on": [k for k in dsets if beats_twin[k]],
                      "beats_shuffle_on": pass_shuf, "beats_all_nulls_on": pass_all,
                      "publish_by_plan_rule": bool(len(pass_shuf) >= 2 and len(dsets) >= 2),
                      "publish_strict": bool(publish)}
    rep["runtime_min"] = float((time.time() - t0) / 60)
    os.makedirs(os.path.dirname(os.path.abspath(args.out)) or ".", exist_ok=True)
    with open(args.out, "w") as fh:
        json.dump(rep, fh, indent=2, default=float)
    log("\nwrote %s" % args.out)
