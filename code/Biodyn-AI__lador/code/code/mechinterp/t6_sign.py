"""
T6 -- the discarded sign channel.

THE IDEA. Because attention here is a = s^2 / sum s^2, a strongly NEGATIVE score gives a high
attention weight: the forward pass throws the sign of s away. But the sign is still sitting in the
weights. Does sign(s_gh) predict the DIRECTION -- up or down -- of the measured perturbation
response of gene h when gene g is knocked down?

WHY THIS ONE IS WORTH RUNNING. Sign is the only channel in this project's record with clean,
nuisance-free signal: curated-database sign beats a sign-shuffle control by +0.073 (SIGNOR) and
+0.029 (DoRothEA-A) across four datasets. A rank-1 magnitude nuisance cannot fake a sign, and no
expression-side method can access one. It is also the only readout a softmax model structurally
cannot have, because softmax USES the sign instead of discarding it.

CONTROLS, all mandatory:
  - sign-shuffle null (the primary control),
  - cluster bootstrap over PERTURBED GENES, never over pairs,
  - every number quoted as a fraction of the measured SPLIT-HALF CEILING of its own dataset.

The ceiling matters more here than anywhere else in this project: guide-set reproducibility spans
about 160x across the available perturbation datasets, and the field's default benchmark (K562) is
the worst one measured. Adamson is reported first for that reason.

PUBLISH IF sign accuracy beats the sign-shuffle interval on TWO datasets. DROP if one only.
"""
import argparse, json, sys, time
import numpy as np
import torch

sys.path.insert(0, "/workspace")
DEV = "cuda"


def log(*a):
    print(*a, flush=True)


@torch.no_grad()
def signed_scores(net, gene_ids, mean_bin, bs=256):
    """s_gh = x_g^T M_qk x_h, summed over layers and heads, SIGN PRESERVED.

    Each head is z-scored before summing so one large-magnitude head cannot dominate the sign.
    """
    n = len(gene_ids)
    ids = torch.tensor(gene_ids, device=DEV)
    x = (net.gene_emb(ids) + net.val_emb(torch.full((n,), int(mean_bin), device=DEV))).double()
    tot = torch.zeros(n, n, device=DEV, dtype=torch.float64)
    for blk in net.blocks:
        at = blk.attn
        dh, h = at.dh, at.h
        Wq, Wk = at.Wq.weight.double(), at.Wk.weight.double()
        for hh in range(h):
            sl = slice(hh * dh, (hh + 1) * dh)
            M = (Wq[sl, :].T @ Wk[sl, :]) / np.sqrt(dh)
            s = x @ M @ x.T
            tot += (s - s.mean()) / (s.std() + 1e-12)
    return tot.cpu().numpy()


def split_half_ceiling(A, pert_col, ctrl_mask, genes_idx, rng, min_cells=30):
    """How well does the measured sign agree with ITSELF on disjoint halves of the same cells?

    This is the ceiling. Nothing can predict the sign better than the data reproduces it.
    """
    import scipy.sparse as sp
    X = A.X
    lab = A.obs[pert_col].astype(str).values
    ctrl = np.asarray(X[ctrl_mask].mean(0)).ravel()
    ctrl = np.log1p(ctrl)
    accs = []
    for p in sorted(set(lab[~ctrl_mask])):
        rows = np.where(lab == p)[0]
        if len(rows) < min_cells:
            continue
        rng.shuffle(rows)
        h1, h2 = rows[:len(rows) // 2], rows[len(rows) // 2:]
        m1 = np.log1p(np.asarray(X[h1].mean(0)).ravel()) - ctrl
        m2 = np.log1p(np.asarray(X[h2].mean(0)).ravel()) - ctrl
        a, b = m1[genes_idx], m2[genes_idx]
        ok = (np.abs(a) > 1e-9) & (np.abs(b) > 1e-9)
        if ok.sum() > 50:
            accs.append(float((np.sign(a[ok]) == np.sign(b[ok])).mean()))
    return float(np.mean(accs)) if accs else np.nan, len(accs)


def evaluate(pred_sign, meas, valid, src_of_row, rng, n_boot=2000):
    """Sign accuracy, sign-shuffle null, and a cluster bootstrap over perturbed genes."""
    acc_rows, null_rows, keys = [], [], []
    for r in range(meas.shape[0]):
        ok = valid[r]
        if ok.sum() < 50:
            continue
        a = float((np.sign(pred_sign[r][ok]) == np.sign(meas[r][ok])).mean())
        # sign-shuffle: keep the magnitudes, randomise the predicted signs
        flip = rng.random(int(ok.sum())) < 0.5
        ps = np.sign(pred_sign[r][ok]).copy(); ps[flip] *= -1
        n = float((ps == np.sign(meas[r][ok])).mean())
        acc_rows.append(a); null_rows.append(n); keys.append(src_of_row[r])
    if len(acc_rows) < 5:
        return None
    acc_rows = np.array(acc_rows); null_rows = np.array(null_rows); keys = np.array(keys)
    uq = np.unique(keys)
    bs = []
    for _ in range(n_boot):
        pick = rng.choice(uq, len(uq), replace=True)
        idx = np.concatenate([np.where(keys == k)[0] for k in pick])
        bs.append(acc_rows[idx].mean())
    bsn = []
    for _ in range(n_boot):
        pick = rng.choice(uq, len(uq), replace=True)
        idx = np.concatenate([np.where(keys == k)[0] for k in pick])
        bsn.append(null_rows[idx].mean())
    return {"acc": float(acc_rows.mean()), "acc_ci": [float(np.percentile(bs, 2.5)),
                                                      float(np.percentile(bs, 97.5))],
            "null": float(null_rows.mean()), "null_ci": [float(np.percentile(bsn, 2.5)),
                                                         float(np.percentile(bsn, 97.5))],
            "n_perturbations": int(len(acc_rows))}


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--ckpt", default="/workspace/gen1/scratch_bilinear_314M.pt")
    ap.add_argument("--out", default="/workspace/out/t6_sign.json")
    ap.add_argument("--n-genes", type=int, default=1500)
    args = ap.parse_args()
    import anndata as ad
    import embedders as E
    t0 = time.time()
    log("=" * 100)
    log("T6 -- does the sign the squared attention discards predict perturbation direction?")
    log("=" * 100)

    M = E.Scratch(args.ckpt, "t6", layer=-1)
    net = M.net
    rep = {}
    for tag, path in (("adamson", "/workspace/data/adamson.h5ad"),
                      ("norman", "/workspace/data/norman.h5ad")):
        A = ad.read_h5ad(path)
        col = next(c for c in ("perturbation", "condition", "gene", "guide_id") if c in A.obs)
        lab = A.obs[col].astype(str).values
        low = np.char.lower(lab.astype(str))
        ctrl_mask = (np.char.find(low, "(mod)") >= 0) | (np.char.find(low, "gal4") >= 0) | \
                    np.isin(lab, ["control", "ctrl", "NTC", "non-targeting"])
        sym = np.array([str(v).upper() for v in A.var.index])
        cols, ids = M.gene_map(sym)
        # the panel: genes the model knows, most variable, capped for tractability
        Xc = A.X
        expr = np.asarray(Xc[ctrl_mask].mean(0)).ravel()
        known = np.zeros(len(sym), bool); known[cols] = True
        cand = np.where(known)[0]
        cand = cand[np.argsort(-expr[cand])][:args.n_genes]
        col2id = dict(zip(cols, ids))
        gidx = [int(c) for c in cand]
        vocab_ids = [int(col2id[c]) for c in gidx]
        mean_bin = 25
        S = signed_scores(net, vocab_ids, mean_bin)

        ctrl = np.log1p(np.asarray(Xc[ctrl_mask].mean(0)).ravel())
        rows, srcs = [], []
        targets = {}
        for p in sorted(set(lab[~ctrl_mask])):
            g = p.split("_")[0].upper()
            hit = np.where(np.array([s.upper() == g for s in sym[gidx]]))[0]
            if hit.size == 0:
                continue
            sel = lab == p
            if sel.sum() < 30:
                continue
            m = np.log1p(np.asarray(Xc[sel].mean(0)).ravel()) - ctrl
            rows.append(m[gidx]); srcs.append(int(hit[0])); targets[p] = len(rows) - 1
        if not rows:
            log("  %s: no perturbed gene is in the model vocabulary; skipped" % tag); continue
        meas = np.array(rows)
        pred = np.array([S[s] for s in srcs])
        valid = np.abs(meas) > 1e-9
        for r, s in enumerate(srcs):
            valid[r, s] = False                      # never score a gene against itself
        rng = np.random.default_rng(0)
        res = evaluate(pred, meas, valid, np.array(srcs), rng)
        ceil, nc = split_half_ceiling(A, col, ctrl_mask, np.array(gidx),
                                      np.random.default_rng(1))
        rep[tag] = {"result": res, "split_half_ceiling": ceil, "n_ceiling_perts": nc,
                    "n_genes": len(gidx)}
        if res:
            frac = (res["acc"] - 0.5) / max(ceil - 0.5, 1e-9) if np.isfinite(ceil) else np.nan
            log("\n  %s  (%d perturbations, %d genes)" % (tag, res["n_perturbations"], len(gidx)))
            log("    sign accuracy      %.4f  [%.4f, %.4f]" % (res["acc"], *res["acc_ci"]))
            log("    sign-shuffle null  %.4f  [%.4f, %.4f]" % (res["null"], *res["null_ci"]))
            log("    split-half ceiling %.4f  (over %d perturbations)" % (ceil, nc))
            log("    above the null     %s" % ("YES" if res["acc_ci"][0] > res["null_ci"][1] else "no"))
            log("    as a fraction of what the data itself reproduces: %.1f%%" % (100 * frac))
            rep[tag]["beats_null"] = bool(res["acc_ci"][0] > res["null_ci"][1])
            rep[tag]["fraction_of_ceiling"] = float(frac)
        del A

    n_pass = sum(1 for v in rep.values() if v.get("beats_null"))
    log("\n" + "=" * 100)
    log("  VERDICT: beats the sign-shuffle null on %d of %d datasets" % (n_pass, len(rep)))
    log("  The plan's rule: publish on two, drop on one.")
    log("  => %s" % ("PUBLISH" if n_pass >= 2 else "DROP -- one dataset is not enough"))
    rep["verdict"] = {"n_datasets_passing": n_pass, "publish": bool(n_pass >= 2)}
    with open(args.out, "w") as fh:
        json.dump(rep, fh, indent=2, default=float)
    log("\nwrote %s  (%.1f min)" % (args.out, (time.time() - t0) / 60))
