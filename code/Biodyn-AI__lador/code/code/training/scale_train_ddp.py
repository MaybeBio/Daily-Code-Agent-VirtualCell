"""Multi-GPU (DDP) trainer for the scaled run. Same model/objective as scale_train.py; adds:
  * DistributedDataParallel  -> N GPUs = same compute in 1/N wall-clock (455 A40-h = 19d on 1 GPU, 4.7d on 4)
  * bf16 autocast            -> measured 2.2-2.4x at d>=1024, and numerically safe for our sqnorm
                                attention (100-step fp32-vs-bf16 loss gap 0.08-0.26%; see calib_bf16.py)
  * mmap multi-shard streaming -> trains straight off the 49 census shards, no giant merged cache file
                                (the volume has no room for one) and the page cache is shared by all ranks
  * optional gradient checkpointing for the widest configs

DDP is the right parallelism here: a 471M model + AdamW in bf16/fp32 master is ~7.5GB, so it fits one A40
and we only need to split DATA, not the model.

  torchrun --nproc_per_node=4 scale_train_ddp.py --shard-dir /workspace/census96m --vocab vocab.json \
      --d 1280 --layers 24 --heads 8 --steps 60000 --batch 16 --bf16 --tag _470M
"""
import os, sys, glob, json, time, argparse
import numpy as np, torch
import torch.distributed as dist
from torch.nn.parallel import DistributedDataParallel as DDP
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scale_lib import ScratchSCGPT, N_BINS  # noqa: E402

SEED = 20260727


class RamShardPool:
    """Keeps a POOL of shards fully in RAM and rotates them.

    Why not mmap: the corpus lives on a network volume (MooseFS). torch.load(mmap=True) there dies with
    SIGBUS ("Bus error", exit 135) once a page fetch fails -- it killed a run after 15k steps and then
    crashed every restart. Regular reads into RAM are robust; a rotating pool bounds memory (~5GB/shard)
    while still mixing data, since one shard is 2M contiguous joinids (i.e. only a few datasets/tissues).
    """

    def __init__(self, shard_dir, pool=6, swap_every=5000, seed=0, n_val=2000):
        self.paths = sorted(glob.glob(os.path.join(shard_dir, "shard_*.pt")))
        if not self.paths:
            raise SystemExit(f"no shards in {shard_dir}")
        self.rng = np.random.default_rng(seed)
        self.order = self.rng.permutation(len(self.paths))
        self.ptr = 0
        self.swap_every = swap_every
        self.pool = []
        for _ in range(min(pool, len(self.paths))):
            self._load_next()
        self.maxlen = self.pool[0]["gid"].shape[1]
        # fixed val set, held permanently in RAM (never sampled for training)
        v = self.pool[0]
        self.val = {k: v[k][:n_val].clone() for k in ("gid", "val", "n")}
        self.n_val = n_val
        self.total = int(sum(d["gid"].shape[0] for d in self.pool)) * len(self.paths) // max(1, len(self.pool))

    def _load_next(self):
        p = self.paths[self.order[self.ptr % len(self.paths)]]
        self.ptr += 1
        for attempt in range(6):               # network volume throws ENXIO/SIGBUS under load
            try:
                d = torch.load(p); break
            except Exception as e:
                if attempt == 5:
                    raise
                print(f"[pool] read failed ({type(e).__name__}) on {os.path.basename(p)}, retry {attempt+1}", flush=True)
                time.sleep(10)
        self.pool.append({"gid": d["gid"], "val": d["val"], "n": d["n"], "path": p})

    def maybe_swap(self, step):
        if self.swap_every and step % self.swap_every == 0 and len(self.paths) > len(self.pool):
            self.pool.pop(0)
            self._load_next()
            return True
        return False

    def sample(self, batch, rng, train=True):
        if not train:
            d, lo = self.val, 0
            rows = np.arange(min(batch, d["gid"].shape[0]))
        else:
            si = int(rng.integers(len(self.pool)))
            d = self.pool[si]
            lo = self.n_val if si == 0 else 0          # never sample the held-out val rows
            hi = d["gid"].shape[0]
            rows = np.sort(rng.choice(hi - lo, min(batch, hi - lo), replace=False) + lo)
        r = torch.from_numpy(np.asarray(rows))
        return d["gid"][r].long(), d["val"][r].float(), d["n"][r].long()


def make_batch(ds, batch, dev, gen, mask_ratio, rng, train=True):
    gid, val, n = ds.sample(batch, rng, train)
    gid = gid.to(dev, non_blocking=True); val = val.to(dev, non_blocking=True); n = n.to(dev, non_blocking=True)
    L = gid.shape[1]
    pad = torch.arange(L, device=dev)[None, :] >= n[:, None]
    vbin = val.clamp(0, N_BINS - 1).long()
    vbin = torch.where(pad, torch.full_like(vbin, N_BINS + 1), vbin)
    r = torch.rand(gid.shape, device=dev, generator=gen)
    mask = (~pad) & (r < mask_ratio)
    vin = torch.where(mask, torch.full_like(vbin, N_BINS), vbin)
    return gid, vin, pad, mask, val


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--shard-dir"); ap.add_argument("--cache"); ap.add_argument("--vocab", required=True)
    ap.add_argument("--d", type=int, default=1280); ap.add_argument("--layers", type=int, default=24)
    ap.add_argument("--heads", type=int, default=8); ap.add_argument("--dff-mult", type=int, default=2)
    ap.add_argument("--steps", type=int, default=60000); ap.add_argument("--batch", type=int, default=16)
    ap.add_argument("--accum", type=int, default=1); ap.add_argument("--lr", type=float, default=3e-4)
    ap.add_argument("--mask", type=float, default=0.4); ap.add_argument("--clip", type=float, default=1.0)
    ap.add_argument("--warmup", type=float, default=0.02); ap.add_argument("--bf16", action="store_true")
    ap.add_argument("--grad-ckpt", action="store_true")
    ap.add_argument("--eval-every", type=int, default=1000); ap.add_argument("--n-val", type=int, default=2000)
    ap.add_argument("--tag", default="_ddp"); ap.add_argument("--out-dir", default="./ckpt")
    ap.add_argument("--calib", type=int, default=0)
    ap.add_argument("--pool", type=int, default=6, help="shards held in RAM (~5GB each)")
    ap.add_argument("--swap-every", type=int, default=5000, help="rotate one shard out every N steps")
    ap.add_argument("--compile", action="store_true", help="torch.compile the model")
    ap.add_argument("--resume", action="store_true", help="continue from latest<tag>.pt if present")
    args = ap.parse_args()

    ddp = int(os.environ.get("WORLD_SIZE", 1)) > 1
    if ddp:
        dist.init_process_group("nccl")
        rank, world = dist.get_rank(), dist.get_world_size()
        local = int(os.environ["LOCAL_RANK"]); torch.cuda.set_device(local); dev = f"cuda:{local}"
    else:
        rank, world, local, dev = 0, 1, 0, "cuda"
    m0 = rank == 0

    def log(*a):
        if m0:
            print(*a, flush=True)

    torch.manual_seed(SEED); os.makedirs(args.out_dir, exist_ok=True)
    vocab = json.load(open(args.vocab)); V = len(vocab)
    ds = RamShardPool(args.shard_dir, pool=args.pool, swap_every=args.swap_every,
                      seed=SEED + rank, n_val=args.n_val)
    log(f"[ddp] world={world} shards={len(ds.paths)} pool={len(ds.pool)} (swap every {args.swap_every}) "
        f"val={args.n_val} seq={ds.maxlen} V={V} bf16={args.bf16}")

    model = ScratchSCGPT(V, "bilinear", args.d, args.layers, args.heads, args.d * args.dff_mult, N_BINS).to(dev)
    if args.grad_ckpt:
        from torch.utils.checkpoint import checkpoint

        def _enc(gid, vbin, pad, _m=model):        # recompute blocks in backward: ~40% less activation mem
            x = _m.gene_emb(gid) + _m.val_emb(vbin)
            for b in _m.blocks:
                x = checkpoint(b, x, pad, use_reentrant=False)
            return x
        model.encode = _enc
    if args.compile:
        model = torch.compile(model)     # fuses our many small unfused attention/FFN ops
    npar = sum(p.numel() for p in model.parameters())
    log(f"[ddp] params {npar/1e6:.1f}M  global_batch={args.batch*world*args.accum} "
        f"(per-gpu {args.batch} x {world} gpus x {args.accum} accum)")
    net = DDP(model, device_ids=[local]) if ddp else model

    opt = torch.optim.AdamW(net.parameters(), lr=args.lr, betas=(0.9, 0.95), weight_decay=1e-2)
    sch = torch.optim.lr_scheduler.OneCycleLR(opt, max_lr=args.lr, total_steps=args.steps,
                                              pct_start=args.warmup)
    gen = torch.Generator(device=dev).manual_seed(SEED + rank)
    rng = np.random.default_rng(SEED + rank)              # different data per rank
    logbuf = []; t0 = time.time(); best = -1.0; tcal = None; n_bad = 0

    @torch.no_grad()
    def evaluate():
        net.eval(); ps, ts = [], []
        for _ in range(max(1, args.n_val // args.batch)):
            gid, vin, pad, mask, val = make_batch(ds, args.batch, dev, gen, args.mask, rng, train=False)
            with torch.autocast("cuda", torch.bfloat16, enabled=args.bf16):
                p = net(gid, vin, pad)
            if mask.any():
                ps.append(p.float()[mask].cpu().numpy()); ts.append(val.float()[mask].cpu().numpy())
        net.train()
        p = np.concatenate(ps); t = np.concatenate(ts)
        return float(np.corrcoef(p, t)[0, 1]), float(((p - t) ** 2).mean())

    ckpt = os.path.join(args.out_dir, f"scratch_bilinear{args.tag}.pt")
    latest = os.path.join(args.out_dir, f"latest{args.tag}.pt")
    cfg = dict(d=args.d, layers=args.layers, heads=args.heads, dff=args.d * args.dff_mult,
               steps=args.steps, batch=args.batch, world=world, lr=args.lr, maxlen=ds.maxlen,
               n_cells=len(ds.paths) * 2_000_000, mask_ratio=args.mask, kind="bilinear", bf16=args.bf16)

    # ---- RESUME: multi-day runs get OOM-killed / pods die / hosts crash. Restart from `latest`,
    # which carries optimizer + scheduler + step + best, so a restart costs at most --eval-every steps.
    start_step = 0
    if args.resume and os.path.exists(latest):
        sd = torch.load(latest, map_location=dev)
        (net.module if ddp else net).load_state_dict(sd["model"])
        opt.load_state_dict(sd["opt"]); sch.load_state_dict(sd["sch"])
        start_step = sd["step"]; best = sd["best"]; logbuf = sd.get("log", [])
        rng = np.random.default_rng(SEED + rank + 1000 * start_step)   # fresh data stream, no replay
        log(f"[ddp] RESUMED from step {start_step} (best_val_corr={best:.4f})")
    elif args.resume:
        log(f"[ddp] no checkpoint at {latest} — starting fresh")

    def save_latest(step, best):
        tmp = latest + ".tmp"                                    # atomic: never a half-written resume file
        torch.save({"model": (net.module if ddp else net).state_dict(), "opt": opt.state_dict(),
                    "sch": sch.state_dict(), "step": step, "best": best, "log": logbuf,
                    "config": cfg}, tmp)
        os.replace(tmp, latest)

    for step in range(start_step + 1, args.steps + 1):
        ds.maybe_swap(step)
        if args.calib and step == 6:
            torch.cuda.synchronize(); tcal = time.time()
        opt.zero_grad(set_to_none=True)
        for a_ in range(args.accum):
            gid, vin, pad, mask, val = make_batch(ds, args.batch, dev, gen, args.mask, rng, train=True)
            sync = (a_ == args.accum - 1)
            ctx = net.no_sync() if (ddp and not sync) else torch.enable_grad()
            with ctx:
                with torch.autocast("cuda", torch.bfloat16, enabled=args.bf16):
                    pred = net(gid, vin, pad)
                    loss = ((pred.float() - val.float())[mask] ** 2).mean() / args.accum
                loss.backward()
        torch.nn.utils.clip_grad_norm_(net.parameters(), args.clip)
        opt.step(); sch.step()
        if args.calib and step == args.calib:
            torch.cuda.synchronize()
            sec = (time.time() - tcal) / (args.calib - 5)
            tps = args.batch * world * args.accum * ds.maxlen / sec
            log(f"[ddp] CALIB {sec:.3f}s/step  {tps:,.0f} tok/s aggregate  "
                f"peak={torch.cuda.max_memory_allocated()/1e9:.1f}GB/gpu")
            break
        if step % args.eval_every == 0 or step == args.steps:
            c, mse = evaluate()
            if m0:
                logbuf.append(dict(step=step, train_mse=float(loss) * args.accum, val_corr=c, val_mse=mse))
                log(f"[ddp] step {step}/{args.steps} train_mse={float(loss)*args.accum:.3f} "
                    f"val_corr={c:.4f} ({(time.time()-t0)/60:.1f}m)")
                if np.isfinite(c) and (c > best or not os.path.exists(ckpt)):
                    best = max(c, best)
                    sd = (net.module if ddp else net).state_dict()
                    torch.save({"model": sd, "kind": "bilinear", "log": logbuf, "config": cfg,
                                "best_val_corr": best, "best_step": step}, ckpt)
                save_latest(step, best)
            # DIVERGENCE GUARD: collapse-to-mean is finite (mse~200, val_corr nan), so the isfinite
            # checks never fire and an unattended run burns days on a dead model. Abort instead.
            n_bad = n_bad + 1 if (not np.isfinite(c) or c < 0.05) else 0
            if n_bad >= 2:
                log(f"[ddp] DIVERGED (val_corr={c} for {n_bad} evals) — aborting, lower --lr")
                if ddp:
                    dist.destroy_process_group()
                sys.exit(3)
    if m0 and not args.calib:
        log(f"[ddp] DONE best_val_corr={best:.4f} -> {ckpt}")
    if ddp:
        dist.destroy_process_group()


if __name__ == "__main__":
    main()
