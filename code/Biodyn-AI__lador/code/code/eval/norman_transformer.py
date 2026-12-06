"""Transformer for the Norman interaction task, and foundation-model gene embeddings.

TWO THINGS AT ONCE, so they can be compared on one split.

1. ARCHITECTURE. The MLP predicts each gene independently. A transformer lets genes attend to each
   other, which is the natural way to express "when gene X is pushed, gene Y compensates" — the kind
   of structure a per-gene model cannot represent at all.

   THE SAMPLE-SIZE TRAP AND THE FIX. One pair = one 4,000-gene profile, so a sequence model over whole
   profiles has 115 training examples. Instead each training step samples a RANDOM SUBSET of genes
   from a pair. Genes still attend to each other, but every pair yields many distinct inputs. At
   evaluation the full gene set is scored in tiles of the same size.

2. GENE EMBEDDING SOURCE. A learned 16-d vector per measured gene was the single biggest win so far
   (0.393 -> 0.497), and it is currently learned from 115 pairs. Our 314M model has a vector for every
   gene built from millions of cells. **This is the one remaining place an SCFM could contribute
   something real**, and it is a fair test because the component is already known to matter.
   Modes: learned (from scratch) | foundation (initialised from the model, then fine-tuned) |
   foundation-frozen (used as-is).

Five-fold CV over PAIRS throughout; honest ceiling 0.745.
"""
import os, sys, json, argparse
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from unified_grn import SEED  # noqa: E402
from norman_mlp import build_data  # noqa: E402


def foundation_embeddings(ckpt, vocab, genes, dim):
    """Gene vectors from our 314M model, PCA-reduced to `dim`."""
    import torch, json as js
    from sklearn.decomposition import PCA
    from scale_lib import ScratchSCGPT, N_BINS
    scv = js.load(open(vocab))
    ck = torch.load(ckpt, map_location="cpu", weights_only=False); c = ck["config"]
    m = ScratchSCGPT(len(scv), "bilinear", c["d"], c["layers"], c["heads"], c["dff"], N_BINS)
    m.load_state_dict({k.replace("_orig_mod.", ""): v for k, v in ck["model"].items()}); del ck
    E = m.gene_emb.weight.detach().numpy()
    E = E / (np.linalg.norm(E, axis=1, keepdims=True) + 1e-8)
    idx = np.array([scv.get(g, -1) for g in genes])
    out = np.zeros((len(genes), E.shape[1]), np.float32)
    hit = idx >= 0
    out[hit] = E[idx[hit]]
    red = PCA(n_components=dim, random_state=SEED).fit_transform(out)
    red = (red - red.mean(0)) / (red.std(0) + 1e-8)
    return red.astype(np.float32), int(hit.sum())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--h5ad", required=True); ap.add_argument("--ckpt", required=True)
    ap.add_argument("--vocab", required=True); ap.add_argument("--top-genes", type=int, default=4000)
    ap.add_argument("--dim", type=int, default=64); ap.add_argument("--layers", type=int, default=2)
    ap.add_argument("--heads", type=int, default=4); ap.add_argument("--gdim", type=int, default=16)
    ap.add_argument("--subset", type=int, default=256); ap.add_argument("--epochs", type=int, default=40)
    ap.add_argument("--reps", type=int, default=16, help="random gene subsets per pair per epoch")
    ap.add_argument("--modes", default="learned,foundation,foundation-frozen")
    ap.add_argument("--arch", default="transformer", choices=["transformer", "mlp"])
    ap.add_argument("--ceiling", type=float, default=0.745); ap.add_argument("--out", required=True)
    args = ap.parse_args()
    import torch, torch.nn as nn
    rng = np.random.default_rng(SEED); torch.manual_seed(SEED)
    dev = "mps" if torch.backends.mps.is_available() else ("cuda" if torch.cuda.is_available() else "cpu")

    I, A_, B_, PA, PB, base, n_pert, names = build_data(args.h5ad, args.top_genes, 60, 120)
    NP_, G = I.shape
    import scanpy as sc
    a = sc.read_h5ad(args.h5ad)
    gm = np.asarray(a.X.tocsr().mean(0)).ravel(); keep = np.argsort(-gm)[: args.top_genes]
    gene_names = [str(a.var_names[j]) for j in keep]
    FE, nhit = foundation_embeddings(args.ckpt, args.vocab, gene_names, args.gdim)
    print(f"[data] {NP_} pairs x {G} genes | {nhit}/{G} genes found in the model vocab | "
          f"arch={args.arch} dim={args.dim} layers={args.layers} | {dev}", flush=True)

    Xg = np.stack([A_, B_, A_ + B_], -1).astype(np.float32)          # (pairs, genes, 3)
    baseT = torch.tensor(base.astype(np.float32), device=dev)
    FEt = torch.tensor(FE, device=dev)
    # CONTROLS for "foundation embeddings help the transformer" (0.3261 -> 0.4223 at d128L4).
    # A large transformer with 4,000 freely-learned gene vectors overfits 115 pairs; FIXING the
    # embedding removes that freedom, so the gain may be pure regularisation rather than biology.
    #   random-frozen      fresh random vectors, fixed -> tests regularisation alone
    #   shuffled-frozen    the SAME foundation vectors on the WRONG genes -> identical statistics,
    #                      gene mapping destroyed. This is the tight control.
    RNDt = torch.tensor(rng.standard_normal(FE.shape).astype(np.float32), device=dev)
    SHUFt = torch.tensor(FE[rng.permutation(FE.shape[0])], device=dev)
    #   zero-frozen        all zeros -> carries NOTHING. Separates "the contents of the fixed vector
    #                      do not matter" from "the model has learned to ignore the fixed input".
    FIXED = {"foundation-frozen": FEt, "random-frozen": RNDt, "shuffled-frozen": SHUFt,
             "zero-frozen": torch.zeros_like(FEt)}

    class Net(nn.Module):
        def __init__(self, mode):
            super().__init__()
            self.mode = mode
            if mode == "learned":
                self.ge = nn.Embedding(G, args.gdim); nn.init.normal_(self.ge.weight, 0, 0.01)
            elif mode == "foundation":
                self.ge = nn.Embedding(G, args.gdim); self.ge.weight.data.copy_(FEt)
            self.inp = nn.Linear(4 + args.gdim, args.dim)
            if args.arch == "transformer":
                lay = nn.TransformerEncoderLayer(args.dim, args.heads, args.dim * 4, dropout=0.1,
                                                 batch_first=True, norm_first=True, activation="gelu")
                self.body = nn.TransformerEncoder(lay, args.layers)
            else:
                self.body = nn.Sequential(*sum([[nn.Linear(args.dim, args.dim), nn.GELU()]
                                                for _ in range(args.layers)], []))
            self.head = nn.Sequential(nn.LayerNorm(args.dim), nn.Linear(args.dim, 1))

        def forward(self, x, gi):
            e = FIXED[self.mode][gi] if self.mode in FIXED else self.ge(gi)
            h = self.inp(torch.cat([x, baseT[gi].unsqueeze(-1), e], -1))
            h = self.body(h)
            return self.head(h).squeeze(-1)

    fold = rng.integers(0, 5, NP_)
    out = {}
    for mode in args.modes.split(","):
        pred = np.zeros_like(I)
        for f in range(5):
            tr = np.flatnonzero(fold != f); te = np.flatnonzero(fold == f)
            if len(te) == 0:
                continue
            rng.shuffle(tr); va, tr = tr[:max(2, len(tr) // 6)], tr[max(2, len(tr) // 6):]
            net = Net(mode).to(dev)
            opt = torch.optim.AdamW(net.parameters(), lr=1e-3, weight_decay=1e-2)
            lossf = nn.MSELoss()
            best, bstate, bad = 1e9, None, 0
            for ep in range(args.epochs):
                net.train()
                order = rng.permutation(np.repeat(tr, args.reps))
                for i in range(0, len(order), 8):
                    bp = order[i:i + 8]
                    gi = torch.tensor(np.stack([rng.choice(G, args.subset, replace=False)
                                                for _ in bp]), device=dev)
                    x = torch.tensor(np.stack([Xg[p][gi[k].cpu().numpy()]
                                               for k, p in enumerate(bp)]), device=dev)
                    y = torch.tensor(np.stack([I[p][gi[k].cpu().numpy()]
                                               for k, p in enumerate(bp)]).astype(np.float32), device=dev)
                    opt.zero_grad(); lossf(net(x, gi), y).backward(); opt.step()
                net.eval()
                with torch.no_grad():
                    vs = []
                    for p in va:
                        gi = torch.tensor(np.arange(G)[None, :args.subset], device=dev)
                        x = torch.tensor(Xg[p][None, :args.subset], device=dev)
                        y = torch.tensor(I[p][None, :args.subset].astype(np.float32), device=dev)
                        vs.append(lossf(net(x, gi), y).item())
                    vl = float(np.mean(vs))
                if vl < best - 1e-8:
                    best, bstate, bad = vl, {k: v.detach().clone() for k, v in net.state_dict().items()}, 0
                else:
                    bad += 1
                    if bad >= 6:
                        break
            net.load_state_dict(bstate); net.eval()
            with torch.no_grad():
                for p in te:
                    acc = np.zeros(G, np.float32)
                    for s in range(0, G, args.subset):
                        sl = np.arange(s, min(s + args.subset, G))
                        gi = torch.tensor(sl[None, :], device=dev)
                        x = torch.tensor(Xg[p][None, sl], device=dev)
                        acc[sl] = net(x, gi).cpu().numpy()[0]
                    pred[p] = acc
        per = np.array([np.corrcoef(pred[i], I[i])[0, 1] for i in range(NP_) if pred[i].std() > 0])
        bs = np.array([per[rng.integers(0, len(per), len(per))].mean() for _ in range(2000)])
        lo, hi = np.percentile(bs, [2.5, 97.5])
        out[f"{args.arch} d{args.dim}L{args.layers} [{mode}]"] = dict(
            corr=float(per.mean()), lo=float(lo), hi=float(hi),
            frac=float(per.mean() / args.ceiling))
        print(f"  {args.arch} d{args.dim}L{args.layers} [{mode:<18}] corr {per.mean():+.4f} "
              f"[{lo:+.4f},{hi:+.4f}]  {100*per.mean()/args.ceiling:5.1f}% of ceiling", flush=True)
    json.dump(out, open(args.out, "w"), indent=1)
    print(f"\nreference: ridge 0.3748 | GBM 0.4035 | MLP+gene-emb 0.4968 | ceiling {args.ceiling}")


if __name__ == "__main__":
    main()
