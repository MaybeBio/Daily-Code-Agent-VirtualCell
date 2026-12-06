"""Deeper models for the Norman interaction task, with ablations that say WHAT helps.

WHERE WE ARE. Predicting I_h = dAB_h - (dA_h + dB_h) for a held-out pair. Honest ceiling 0.745
(measured by splitting the double, BOTH singles and the control independently). Ridge on the summed
response alone gets 0.3748; gradient boosting with a per-gene baseline gets 0.4035, i.e. 54% of the
ceiling. What those learn is shrinkage — the real double is ~22% smaller than the sum of singles.

An MLP on the same three numbers would only relearn that. The point of a bigger model is to use
information the small ones could not:

  gene embedding      one learned vector per MEASURED gene. Lets each gene saturate in its own way
                      rather than sharing one global shrinkage curve.
  pair context        norms of dA, dB and their sum — the global size of the response, so the model
                      can shrink harder when more is happening overall.
  perturbed-gene emb  one learned vector per KNOCKED-OUT gene, summed over A and B (summed because an
                      interaction has no direction). **This is the only route to pair-SPECIFIC
                      structure** — the thing every method has failed to predict. If it adds nothing,
                      that is a clean statement that the interaction really is generic.

SPLIT. Five folds over PAIRS, so no gene of a test pair's double is ever trained on. Individual genes
DO recur across pairs, which is realistic: you would know a gene's behaviour from other experiments.
A stricter gene-disjoint split is a separate question, flagged but not run here.

OVERFITTING. 460k rows but only 115 pairs, so anything pair-level has an effective sample size near
115. Early stopping on held-out TRAINING pairs, weight decay, and small embeddings.
"""
import os, sys, json, argparse
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from unified_grn import SEED  # noqa: E402


def build_data(h5ad, top_genes, min_single, min_double):
    import scanpy as sc
    rng = np.random.default_rng(SEED)
    a = sc.read_h5ad(h5ad)
    if a.X.max() > 50:
        sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
    X = a.X.tocsr(); lab = a.obs["perturbation"].astype(str).values
    low = np.array([x.lower() for x in lab])
    ctrl = np.flatnonzero(np.isin(low, ["control", "ctrl"]))
    gm = np.asarray(X.mean(0)).ravel(); keep = np.argsort(-gm)[:top_genes]
    cmean = np.asarray(X[ctrl].mean(0)).ravel()[keep]

    def delta(i):
        return np.asarray(X[i].mean(0)).ravel()[keep] - cmean

    sing = {p: np.flatnonzero(lab == p) for p in np.unique(lab)
            if "_" not in p and p.lower() not in ("control", "ctrl")}
    sing = {p: i for p, i in sing.items() if len(i) >= min_single}
    DA = {p: delta(i) for p, i in sing.items()}
    pert_ids = {g: i for i, g in enumerate(sorted(sing))}
    P, I, A_, B_, PA, PB = [], [], [], [], [], []
    for p in np.unique(lab):
        if "_" not in p or (lab == p).sum() < min_double:
            continue
        x, y = p.split("_", 1)
        if x not in sing or y not in sing:
            continue
        P.append(p); I.append(delta(np.flatnonzero(lab == p)) - (DA[x] + DA[y]))
        A_.append(DA[x]); B_.append(DA[y]); PA.append(pert_ids[x]); PB.append(pert_ids[y])
    return (np.stack(I), np.stack(A_), np.stack(B_), np.array(PA), np.array(PB),
            cmean, len(pert_ids), P)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--h5ad", required=True); ap.add_argument("--top-genes", type=int, default=4000)
    ap.add_argument("--min-single", type=int, default=60); ap.add_argument("--min-double", type=int, default=120)
    ap.add_argument("--folds", type=int, default=5); ap.add_argument("--epochs", type=int, default=60)
    ap.add_argument("--ceiling", type=float, default=0.745); ap.add_argument("--out", required=True)
    ap.add_argument("--ckpt", default=""); ap.add_argument("--vocab", default="")
    ap.add_argument("--hidden", type=int, default=128); ap.add_argument("--depth", type=int, default=3)
    ap.add_argument("--gdim", type=int, default=16)
    ap.add_argument("--only", default="", help="run only this variant name")
    ap.add_argument("--gene-emb", default="learned",
                    help="learned | foundation (init from the 314M model, then fine-tune) | "
                         "foundation-frozen")
    args = ap.parse_args()
    import torch, torch.nn as nn
    rng = np.random.default_rng(SEED); torch.manual_seed(SEED)
    dev = "mps" if torch.backends.mps.is_available() else ("cuda" if torch.cuda.is_available() else "cpu")

    I, A_, B_, PA, PB, base, n_pert, names = build_data(
        args.h5ad, args.top_genes, args.min_single, args.min_double)
    NP_, G = I.shape
    print(f"[data] {NP_} pairs x {G} genes = {NP_*G:,} rows | {n_pert} distinct perturbed genes | {dev}",
          flush=True)
    FE = None
    if args.gene_emb != "learned":
        # the per-gene embedding is the component that demonstrably matters (0.393 -> 0.497); this
        # asks whether the foundation model's gene vectors beat 16 numbers learned from 115 pairs
        import scanpy as sc2
        from norman_transformer import foundation_embeddings
        a2 = sc2.read_h5ad(args.h5ad)
        gm2 = np.asarray(a2.X.tocsr().mean(0)).ravel(); k2 = np.argsort(-gm2)[: args.top_genes]
        gnames = [str(a2.var_names[j]) for j in k2]
        FE, nhit = foundation_embeddings(args.ckpt, args.vocab, gnames, 16)
        print(f"[emb] {args.gene_emb}: {nhit}/{len(gnames)} genes found in the model vocab", flush=True)
    nA = np.linalg.norm(A_, axis=1); nB = np.linalg.norm(B_, axis=1)
    nS = np.linalg.norm(A_ + B_, axis=1)

    class Net(nn.Module):
        def __init__(self, use_gene, use_ctx, use_pert, dg=None, dp=16, h=None):
            dg = args.gdim if dg is None else dg
            h = args.hidden if h is None else h
            super().__init__()
            self.use_gene, self.use_ctx, self.use_pert = use_gene, use_ctx, use_pert
            d = 4                                    # dA, dB, dA+dB, baseline
            if use_ctx:
                d += 3
            if use_gene:
                self.ge = nn.Embedding(G, dg)
                if FE is not None:
                    self.ge.weight.data.copy_(torch.tensor(FE))
                    if args.gene_emb == "foundation-frozen":
                        self.ge.weight.requires_grad_(False)
                else:
                    nn.init.normal_(self.ge.weight, 0, 0.01)
                d += dg
            if use_pert:
                self.pe = nn.Embedding(n_pert, dp); nn.init.normal_(self.pe.weight, 0, 0.01); d += dp
            layers = [nn.Linear(d, h), nn.GELU()]
            for _ in range(max(0, args.depth - 2)):
                layers += [nn.Linear(h, h), nn.GELU()]
            layers += [nn.Linear(h, h // 2), nn.GELU(), nn.Linear(h // 2, 1)]
            self.f = nn.Sequential(*layers)

        def forward(self, x, gi, pa, pb, ctx):
            v = [x]
            if self.use_ctx:
                v.append(ctx)
            if self.use_gene:
                v.append(self.ge(gi))
            if self.use_pert:
                v.append(self.pe(pa) + self.pe(pb))   # summed: an interaction has no direction
            return self.f(torch.cat(v, 1)).squeeze(-1)

    gi_all = torch.arange(G, device=dev).repeat(NP_)
    fold = rng.integers(0, args.folds, NP_)
    variants = [("MLP: dA,dB,baseline", False, False, False),
                ("+ pair context", False, True, False),
                ("+ gene embedding", True, True, False),
                ("+ perturbed-gene emb", True, True, True)]
    out = {}
    if args.only:
        variants = [v for v in variants if v[0] == args.only]
    for nm, ug, uc, up in variants:
        pred = np.zeros_like(I)
        for f in range(args.folds):
            tr = np.flatnonzero(fold != f); te = np.flatnonzero(fold == f)
            if len(te) == 0:
                continue
            rng.shuffle(tr); va, tr = tr[:max(2, len(tr) // 6)], tr[max(2, len(tr) // 6):]

            def pack(idx):
                x = np.stack([A_[idx].ravel(), B_[idx].ravel(), (A_[idx] + B_[idx]).ravel(),
                              np.tile(base, len(idx))], 1).astype(np.float32)
                ctx = np.repeat(np.stack([nA[idx], nB[idx], nS[idx]], 1), G, 0).astype(np.float32)
                return (torch.tensor(x, device=dev), gi_all[:len(idx) * G],
                        torch.tensor(np.repeat(PA[idx], G), device=dev),
                        torch.tensor(np.repeat(PB[idx], G), device=dev),
                        torch.tensor(ctx, device=dev),
                        torch.tensor(I[idx].ravel().astype(np.float32), device=dev))
            Xtr = pack(tr); Xva = pack(va); Xte = pack(te)
            mu, sd = Xtr[0].mean(0, keepdim=True), Xtr[0].std(0, keepdim=True) + 1e-6
            net = Net(ug, uc, up).to(dev)
            opt = torch.optim.AdamW(net.parameters(), lr=2e-3, weight_decay=1e-3)
            lossf = nn.MSELoss()
            best, bstate, bad = 1e9, None, 0
            n = Xtr[0].shape[0]
            for ep in range(args.epochs):
                perm = torch.randperm(n, device=dev)
                net.train()
                for i in range(0, n, 16384):
                    b = perm[i:i + 16384]
                    p_ = net((Xtr[0][b] - mu) / sd, Xtr[1][b], Xtr[2][b], Xtr[3][b], Xtr[4][b])
                    opt.zero_grad(); lossf(p_, Xtr[5][b]).backward(); opt.step()
                net.eval()
                with torch.no_grad():
                    vl = lossf(net((Xva[0] - mu) / sd, Xva[1], Xva[2], Xva[3], Xva[4]), Xva[5]).item()
                if vl < best - 1e-7:
                    best, bstate, bad = vl, {k: v.detach().clone() for k, v in net.state_dict().items()}, 0
                else:
                    bad += 1
                    if bad >= 8:
                        break
            net.load_state_dict(bstate); net.eval()
            with torch.no_grad():
                pred[te] = net((Xte[0] - mu) / sd, Xte[1], Xte[2], Xte[3],
                               Xte[4]).cpu().numpy().reshape(len(te), G)
        per = np.array([np.corrcoef(pred[i], I[i])[0, 1] for i in range(NP_) if pred[i].std() > 0])
        bs = np.array([per[rng.integers(0, len(per), len(per))].mean() for _ in range(2000)])
        lo, hi = np.percentile(bs, [2.5, 97.5])
        ss = 1 - ((I - pred) ** 2).sum() / (I ** 2).sum()
        out[nm] = dict(corr=float(per.mean()), lo=float(lo), hi=float(hi), var=float(ss),
                       frac_ceiling=float(per.mean() / args.ceiling))
        print(f"  h{args.hidden} d{args.depth} g{args.gdim} {nm:<22} corr {per.mean():+.4f} [{lo:+.4f},{hi:+.4f}]  var {ss:+.3f}  "
              f"{100*per.mean()/args.ceiling:5.1f}% of ceiling", flush=True)
    json.dump(out, open(args.out, "w"), indent=1)
    print(f"\nreference: ridge sum-only 0.3748 | GBM 0.4035 | honest ceiling {args.ceiling}")
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
