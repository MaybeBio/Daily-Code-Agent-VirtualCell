"""Train the GPL-objective + our-tensor-blocks model on a tokenized cache.
Input per cell = its expressed genes PERMUTED (random order), rank injected via RoPE; the model predicts
full-vocab phi at a sample of positions; GPL loss over the cell's ranking. Only the objective + rank-RoPE
differ from our masked-value model.

  python gpl_train.py --cache cache.pt --vocab vocab.json --steps 8000 --tag _gpl1M
"""
import os, sys, json, time, argparse
import numpy as np, torch
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gpl_model import GPLTensor  # noqa: E402
from gpl_loss import gpl_loss_positions  # noqa: E402

SEED = 20260725


def device():
    return "cuda" if torch.cuda.is_available() else ("mps" if torch.backends.mps.is_available() else "cpu")


def make_batch(data, idx, dev, rng, n_pos, maxlen):
    """Build permuted input (gid_in, ranks, pad), full-vocab counts (B,V-scatter), sampled positions."""
    B = len(idx)
    gid = data["gid"][idx].numpy(); val = data["val"][idx].numpy(); n = data["n"][idx].numpy()
    L = maxlen
    gid_in = np.zeros((B, L), np.int64); ranks = np.zeros((B, L), np.int64); pad = np.ones((B, L), bool)
    pos_sel = np.zeros((B, n_pos), np.int64)
    for b in range(B):
        nb = int(n[b])
        perm = rng.permutation(nb)               # random input order
        gid_in[b, :nb] = gid[b, :nb][perm]
        ranks[b, :nb] = perm                     # original expression rank (0=most expressed) via RoPE
        pad[b, :nb] = False
        # sample positions from the LATER half (more context) — early low-context positions make the
        # full-ranking target near-impossible and dominate the loss with noise.
        lo = max(1, nb // 2)
        pool = np.arange(lo, nb) if nb > lo else np.array([max(0, nb - 1)])
        pos_sel[b] = rng.choice(pool, size=n_pos, replace=len(pool) < n_pos)
    gid_t = torch.from_numpy(gid_in).to(dev); ranks_t = torch.from_numpy(ranks).to(dev)
    pad_t = torch.from_numpy(pad).to(dev); pos_t = torch.from_numpy(pos_sel).to(dev)
    # full-vocab counts via scatter of binned values (our binned val preserves the expression ranking)
    V = data["V"]
    counts = torch.zeros(B, V, dtype=torch.float32)
    for b in range(B):
        nb = int(n[b]); counts[b, gid[b, :nb]] = torch.from_numpy(val[b, :nb].astype(np.float32))
    return gid_t, ranks_t, pad_t, pos_t, counts.to(dev)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache", required=True); ap.add_argument("--vocab", required=True)
    ap.add_argument("--steps", type=int, default=8000); ap.add_argument("--batch", type=int, default=8)
    ap.add_argument("--lr", type=float, default=3e-4); ap.add_argument("--n-pos", type=int, default=8)
    ap.add_argument("--d", type=int, default=512); ap.add_argument("--layers", type=int, default=8)
    ap.add_argument("--heads", type=int, default=4); ap.add_argument("--dff", type=int, default=1024)
    ap.add_argument("--warmup", type=float, default=0.1); ap.add_argument("--clip", type=float, default=1.0)
    ap.add_argument("--tag", default="_gpl"); ap.add_argument("--out-dir", default="./ckpt")
    ap.add_argument("--bf16", action="store_true"); ap.add_argument("--compile", action="store_true")
    ap.add_argument("--resume", action="store_true",
                    help="continue from <out-dir>/gpl_tensor<tag>_last.pt (model+optimizer+sched+RNG+step)")
    ap.add_argument("--eval-every", type=int, default=500); ap.add_argument("--calib", type=int, default=0)
    ap.add_argument("--stop-at", type=int, default=0,
                    help="stop cleanly after this step, keeping the LR schedule of --steps. For "
                         "time-limited cluster allocations: rerun with --resume to continue.")
    args = ap.parse_args()
    dev = device(); os.makedirs(args.out_dir, exist_ok=True); torch.manual_seed(SEED)
    vocab = json.load(open(args.vocab)); V = len(vocab)
    data = torch.load(args.cache); data["V"] = V; N = data["gid"].shape[0]; maxlen = data["gid"].shape[1]
    perm = torch.randperm(N, generator=torch.Generator().manual_seed(SEED))
    n_val = min(1000, max(1, N // 10))
    val_idx, tr_idx = perm[:n_val], perm[n_val:]
    print(f"[gpl] dev={dev} cells={N} V={V} d={args.d} L={args.layers} steps={args.steps} "
          f"batch={args.batch} n_pos={args.n_pos}", flush=True)
    m = GPLTensor(V, args.d, args.layers, args.heads, args.dff).to(dev)
    if args.compile:
        m.encode = torch.compile(m.encode)      # the hot path; module-level compile is a no-op here
    npar = sum(p.numel() for p in m.parameters())
    print(f"[gpl] params {npar/1e6:.2f}M", flush=True)
    opt = torch.optim.AdamW(m.parameters(), lr=args.lr, betas=(0.9, 0.95), weight_decay=1e-2)
    sch = torch.optim.lr_scheduler.OneCycleLR(opt, max_lr=args.lr, total_steps=args.steps, pct_start=args.warmup)
    rng = np.random.default_rng(SEED); log = []; t0 = time.time(); best = 1e9; tcal = None
    start_step = 0
    last_path = os.path.join(args.out_dir, f"gpl_tensor{args.tag}_last.pt")
    if args.resume and os.path.exists(last_path):
        # A 315M GPL run is days long and the YCluster VMs can be stopped, so resume must be EXACT,
        # not just "reload the weights": optimizer moments, the OneCycle position, and the sampling RNG
        # all have to come back or the run silently restarts its LR schedule and re-draws seen cells.
        ck = torch.load(last_path, map_location=dev)
        sd = {k.replace("_orig_mod.", ""): v for k, v in ck["model"].items()}
        m.load_state_dict(sd)
        opt.load_state_dict(ck["opt"]); sch.load_state_dict(ck["sched"])
        rng.bit_generator.state = ck["rng"]
        start_step = ck["step"]; best = ck.get("best_val_nll", 1e9); log = ck.get("log", [])
        if ck.get("total_steps") != args.steps:
            print(f"[gpl] WARNING: resuming a run scheduled for {ck.get('total_steps')} steps with "
                  f"--steps {args.steps}; the LR schedule will not match.", flush=True)
        print(f"[gpl] RESUMED from step {start_step}/{args.steps} (best_val_nll={best:.3f})", flush=True)
    elif args.resume:
        print(f"[gpl] --resume given but {last_path} absent; starting fresh", flush=True)

    def save(path, step, **extra):
        torch.save({"model": m.state_dict(), "opt": opt.state_dict(), "sched": sch.state_dict(),
                    "rng": rng.bit_generator.state, "step": step, "total_steps": args.steps,
                    "config": dict(d=args.d, layers=args.layers, heads=args.heads, dff=args.dff,
                                   kind="gpl_tensor"),
                    "log": log, "best_val_nll": best, **extra}, path)

    @torch.no_grad()
    def evaluate():
        m.eval(); nlls = []; sps = []
        for b0 in range(0, len(val_idx), args.batch):
            idx = val_idx[b0:b0 + args.batch]
            if len(idx) == 0:
                continue
            gid, ranks, pad, pos, counts = make_batch(data, idx, dev, np.random.default_rng(0), args.n_pos, maxlen)
            with torch.autocast("cuda", torch.bfloat16, enabled=args.bf16 and dev == "cuda"):
                h = m.encode(gid, ranks, pad)
                hsel = torch.gather(h, 1, pos[..., None].expand(-1, -1, m.d))
                phi = m.logits_at(hsel)
            nll, _, _ = gpl_loss_positions(phi.float(), counts, m.depth_scale)
            nlls.append(nll.item())
        m.train()
        return float(np.mean(nlls))

    for step in range(start_step + 1, args.steps + 1):
        if args.calib and step == start_step + 6:
            tcal = time.time()
        idx = tr_idx[torch.from_numpy(rng.choice(len(tr_idx), args.batch, replace=False))]
        gid, ranks, pad, pos, counts = make_batch(data, idx, dev, rng, args.n_pos, maxlen)
        with torch.autocast("cuda", torch.bfloat16, enabled=args.bf16 and dev == "cuda"):
            h = m.encode(gid, ranks, pad)
            hsel = torch.gather(h, 1, pos[..., None].expand(-1, -1, m.d))
            phi = m.logits_at(hsel)
        loss, binm, rankm = gpl_loss_positions(phi.float(), counts, m.depth_scale)
        if not torch.isfinite(loss):
            opt.zero_grad(set_to_none=True); sch.step(); continue
        opt.zero_grad(); loss.backward()
        torch.nn.utils.clip_grad_norm_(m.parameters(), args.clip)
        opt.step(); sch.step()
        if args.calib and step == start_step + args.calib:
            print(f"[gpl] CALIB {(time.time()-tcal)/(args.calib-5):.3f} s/step", flush=True); return
        if step % args.eval_every == 0 or step == args.steps:
            vnll = evaluate()
            log.append(dict(step=step, train_nll=float(loss), binary=float(binm), ranking=float(rankm), val_nll=vnll))
            print(f"[gpl] step {step}/{args.steps} train_nll={float(loss):.2f} (bin {float(binm):.1f} "
                  f"rank {float(rankm):.1f}) val_nll={vnll:.2f} ({(time.time()-t0)/60:.1f}m)", flush=True)
            if vnll < best:
                best = vnll
                save(os.path.join(args.out_dir, f"gpl_tensor{args.tag}.pt"), step)
            # ALWAYS write the resume point, not only on a val improvement — otherwise a crash after a
            # plateau rewinds to whenever val last improved, which can be tens of thousands of steps.
            save(last_path, step)
        if args.stop_at and step >= args.stop_at:
            save(last_path, step)
            print(f"[gpl] STOPPED at step {step}/{args.steps} -> {last_path} (rerun with --resume)", flush=True)
            return
    print(f"[gpl] DONE best_val_nll={best:.3f}", flush=True)


if __name__ == "__main__":
    main()
