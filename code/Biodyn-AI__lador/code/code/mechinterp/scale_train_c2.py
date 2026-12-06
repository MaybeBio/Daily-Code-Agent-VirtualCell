"""Train the 52M scaled bilinear model on a tokenized cache. Faithful recipe port (batch 16, lr 3e-4,
OneCycleLR, clip 0.5, mask 0.4, best-checkpoint) — only the DATA differs from the local 71k run.

Usage:
  python scale_train.py --cache cache.pt --vocab vocab.json --steps 40000 --tag _1M --out-dir ./ckpt
"""
import os, sys, json, time, argparse
import numpy as np, torch
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scale_lib_c2 import ScratchSCGPT, batch_of, N_BINS  # noqa: E402

SEED = 20260713


def device():
    if torch.cuda.is_available():
        return "cuda"
    if getattr(torch.backends, "mps", None) and torch.backends.mps.is_available():
        return "mps"
    return "cpu"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache", required=True)
    ap.add_argument("--vocab", required=True)
    ap.add_argument("--steps", type=int, default=40000)
    ap.add_argument("--batch", type=int, default=16)
    ap.add_argument("--lr", type=float, default=3e-4)
    ap.add_argument("--d", type=int, default=512)
    ap.add_argument("--layers", type=int, default=8)
    ap.add_argument("--heads", type=int, default=4)
    ap.add_argument("--dff", type=int, default=1024)
    ap.add_argument("--mask", type=float, default=0.4)
    ap.add_argument("--clip", type=float, default=0.5)
    ap.add_argument("--warmup", type=float, default=0.1)
    ap.add_argument("--kind", default="bilinear")
    ap.add_argument("--attn", default="sqnorm", choices=["sqnorm", "softmax"])
    ap.add_argument("--seed", type=int, default=SEED)
    ap.add_argument("--tag", default="_scale")
    ap.add_argument("--out-dir", default="./ckpt")
    ap.add_argument("--eval-every", type=int, default=1000)
    ap.add_argument("--calib", type=int, default=0, help="if set: time this many steps then exit")
    args = ap.parse_args()

    dev = device()
    os.makedirs(args.out_dir, exist_ok=True)
    torch.manual_seed(args.seed)
    vocab = json.load(open(args.vocab)); V = len(vocab)
    data = torch.load(args.cache)
    N = data["gid"].shape[0]
    # SPLIT_SEED is deliberately fixed: every arm and every seed is scored on the SAME
    # held-out cells, otherwise capability parity compares different test sets.
    perm = torch.randperm(N, generator=torch.Generator().manual_seed(SEED))
    n_val = min(2000, N // 10)
    val_idx, tr_idx = perm[:n_val], perm[n_val:]
    print(f"[tr] attn={args.attn} ffn={args.kind} dev={dev} cells={N} ({len(tr_idx)} train/{len(val_idx)} val) V={V} "
          f"d={args.d} L={args.layers} steps={args.steps} batch={args.batch} lr={args.lr}", flush=True)

    cfg = dict(d=args.d, layers=args.layers, heads=args.heads, dff=args.dff, steps=args.steps,
               batch=args.batch, lr=args.lr, maxlen=data["gid"].shape[1], n_cells=N, mask_ratio=args.mask,
               kind=args.kind, attn=args.attn)
    m = ScratchSCGPT(V, args.kind, args.d, args.layers, args.heads, args.dff, N_BINS,
                     args.attn).to(dev)
    npar = sum(p.numel() for p in m.parameters())
    nffn = sum(p.numel() for b in m.blocks for p in b.ffn.parameters())
    print(f"[tr] params {npar/1e6:.2f}M (FFN {nffn/1e6:.2f}M)", flush=True)
    opt = torch.optim.AdamW(m.parameters(), lr=args.lr, weight_decay=1e-2)
    sch = torch.optim.lr_scheduler.OneCycleLR(opt, max_lr=args.lr, total_steps=args.steps, pct_start=args.warmup)
    g = torch.Generator(device=dev).manual_seed(args.seed)
    rngi = np.random.default_rng(args.seed)
    log = []; t0 = time.time(); best_val = -1.0; n_skip = 0; tcal = None

    def evaluate():
        m.eval(); ps, ts = [], []
        with torch.no_grad():
            for b in range(0, len(val_idx), args.batch):
                idx = val_idx[b:b + args.batch]
                gid, vin, pad, mask, val = batch_of(data, idx, dev, g, args.mask)
                p = m(gid, vin, pad)
                if mask.any():
                    ps.append(p[mask].float().cpu().numpy()); ts.append(val[mask].float().cpu().numpy())
        m.train()
        p = np.concatenate(ps); t = np.concatenate(ts)
        return float(np.corrcoef(p, t)[0, 1]), float(((p - t) ** 2).mean())

    ckpt_path = os.path.join(args.out_dir, f"scratch_{args.kind}{args.tag}.pt")
    for step in range(1, args.steps + 1):
        if args.calib and step == 6:
            tcal = time.time()
        idx = tr_idx[torch.from_numpy(rngi.choice(len(tr_idx), args.batch, replace=False))]
        gid, vin, pad, mask, val = batch_of(data, idx, dev, g, args.mask)
        pred = m(gid, vin, pad)
        loss = ((pred - val)[mask] ** 2).mean()
        if not torch.isfinite(loss):
            n_skip += 1; opt.zero_grad(set_to_none=True); sch.step(); continue
        opt.zero_grad(); loss.backward()
        gn = torch.nn.utils.clip_grad_norm_(m.parameters(), args.clip)
        if not torch.isfinite(gn):
            n_skip += 1; opt.zero_grad(set_to_none=True); sch.step(); continue
        opt.step(); sch.step()
        if args.calib and step == args.calib:
            sps = (time.time() - tcal) / (args.calib - 5)
            print(f"[tr] CALIB {args.kind}: {sps:.4f} s/step -> {sps*1000/60:.2f} min per 1000 steps", flush=True)
            return
        if step % args.eval_every == 0 or step == args.steps:
            c, mse = evaluate()
            log.append(dict(step=step, train_mse=float(loss), val_corr=c, val_mse=mse, n_skip=n_skip))
            print(f"[tr] step {step}/{args.steps} train_mse={float(loss):.3f} val_corr={c:.3f} "
                  f"val_mse={mse:.3f} skip={n_skip} best={best_val:.3f} ({(time.time()-t0)/60:.1f}m)", flush=True)
            if c > best_val:
                best_val = c
                torch.save({"model": m.state_dict(), "kind": args.kind, "log": log, "config": cfg,
                            "best_val_corr": best_val, "best_step": step}, ckpt_path)
    print(f"[tr] DONE best_val_corr={best_val:.4f} -> {ckpt_path}", flush=True)
    json.dump({"config": cfg, "log": log, "best_val_corr": best_val, "params": npar},
              open(os.path.join(args.out_dir, f"train{args.tag}.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
