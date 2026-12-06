"""SELF-CONTAINED benchmark for a new GPU cluster. No repo, no data, no deps beyond torch+numpy.
Answers "how long will the real run take on your hardware" using the ACTUAL model architecture.

  python cluster_benchmark.py                      # single GPU
  torchrun --nproc_per_node=4 cluster_benchmark.py # 4-GPU scaling (run both, compare)

Reports tok/s, peak memory, projected days for the 1.13B / 46.5B-token target, and checks that
bf16 is numerically safe for our squared-score attention.
"""
import os, sys, time, math, json
import numpy as np, torch, torch.nn as nn

V, SEQ, N_BINS = 60697, 512, 51
TARGET_PARAMS, TARGET_TOKENS = 1.131e9, 46.46e9     # compute-optimal full-corpus run


class QuadAttn(nn.Module):
    """sqnorm quadratic attention: a = s^2 / sum s^2 (this is why bf16 needs checking)."""
    def __init__(self, d, h):
        super().__init__()
        self.h, self.dh, self.d = h, d // h, d
        self.Wq, self.Wk, self.Wv, self.Wo = (nn.Linear(d, d) for _ in range(4))

    def forward(self, x, pad):
        B, L, _ = x.shape
        q = self.Wq(x).view(B, L, self.h, self.dh).transpose(1, 2)
        k = self.Wk(x).view(B, L, self.h, self.dh).transpose(1, 2)
        v = self.Wv(x).view(B, L, self.h, self.dh).transpose(1, 2)
        s = (q @ k.transpose(-2, -1)) / math.sqrt(self.dh)
        s = s.masked_fill(pad[:, None, None, :], 0.0)
        a = s * s
        a = a / (a.sum(-1, keepdim=True) + 1e-6)
        return self.Wo((a @ v).transpose(1, 2).reshape(B, L, self.d))


class Block(nn.Module):
    def __init__(self, d, h, dff):
        super().__init__()
        self.attn = QuadAttn(d, h)
        self.l1a = nn.Linear(d, dff); self.l1b = nn.Linear(d, dff); self.l2 = nn.Linear(dff, d)
        self.n1 = nn.LayerNorm(d); self.n2 = nn.LayerNorm(d)

    def forward(self, x, pad):
        x = self.n1(x + self.attn(x, pad))
        return self.n2(x + self.l2(self.l1a(x) * self.l1b(x)))    # bilinear FFN


class Model(nn.Module):
    def __init__(self, d, L, h, dff):
        super().__init__()
        self.ge = nn.Embedding(V, d); self.ve = nn.Embedding(N_BINS + 2, d)
        self.blocks = nn.ModuleList([Block(d, h, dff) for _ in range(L)])
        self.dec = nn.Sequential(nn.Linear(d, d), nn.GELU(), nn.Linear(d, 1))

    def forward(self, gid, vb, pad):
        x = self.ge(gid) + self.ve(vb)
        for b in self.blocks:
            x = b(x, pad)
        return self.dec(x).squeeze(-1)


def bench(d, L, h, batch, steps, compile_on, dev, ddp, world, accum=1):
    torch.manual_seed(0)
    # Build directly ON the GPU. `Model(...).to(dev)` materialises the whole model in HOST ram first;
    # with 4 ranks x 1.13B fp32 that is ~18GB of CPU RAM and the OOM killer takes a rank out.
    with torch.device(dev):
        m = Model(d, L, h, 2 * d)
    tot = sum(p.numel() for p in m.parameters())
    if compile_on:
        m = torch.compile(m)
    if ddp:
        from torch.nn.parallel import DistributedDataParallel as DDP
        m = DDP(m, device_ids=[dev.index])
    opt = torch.optim.AdamW(m.parameters(), lr=1e-4, betas=(0.9, 0.95))
    g = torch.Generator(device=dev).manual_seed(0)
    gid = torch.randint(0, V - 3, (batch, SEQ), device=dev)
    vb = torch.randint(0, N_BINS - 1, (batch, SEQ), device=dev)
    val = vb.float(); pad = torch.zeros(batch, SEQ, dtype=torch.bool, device=dev)
    torch.cuda.reset_peak_memory_stats(); t0 = None
    for s in range(steps + 6):
        opt.zero_grad()
        for a in range(accum):
            # no_sync on all but the last micro-batch: the 2.26GB all-reduce then happens once per
            # `accum` micro-batches instead of every one. This is THE fix for DDP without NVLink.
            last = (a == accum - 1)
            ctx = m.no_sync() if (ddp and not last) else torch.enable_grad()
            with ctx:
                with torch.autocast("cuda", torch.bfloat16):
                    pred = m(gid, vb, pad)
                    mask = torch.rand(pred.shape, device=dev, generator=g) < 0.4
                    loss = ((pred.float() - val)[mask] ** 2).mean() / accum
                loss.backward()
        torch.nn.utils.clip_grad_norm_(m.parameters(), 1.0); opt.step()
        if s == 5:
            torch.cuda.synchronize(); t0 = time.time()
    torch.cuda.synchronize()
    sec = (time.time() - t0) / steps
    return tot, batch * accum * SEQ * world / sec, torch.cuda.max_memory_allocated() / 1e9, sec


def main():
    ddp = int(os.environ.get("WORLD_SIZE", 1)) > 1
    if ddp:
        import torch.distributed as dist
        dist.init_process_group("nccl")
        rank, world = dist.get_rank(), dist.get_world_size()
        local = int(os.environ["LOCAL_RANK"]); torch.cuda.set_device(local)
        dev = torch.device(f"cuda:{local}")
    else:
        rank, world, dev = 0, 1, torch.device("cuda:0")
    m0 = rank == 0
    if m0:
        print(f"GPU: {torch.cuda.get_device_name(0)} x{world} | torch {torch.__version__}", flush=True)
        print(f"target: {TARGET_PARAMS/1e9:.2f}B params on {TARGET_TOKENS/1e9:.1f}B tokens\n", flush=True)

    # sanity: does bf16 survive the squared-score attention on THIS hardware?
    if m0 and not ddp:
        torch.manual_seed(0); mm = Model(512, 4, 8, 1024).to(dev)
        gid = torch.randint(0, V - 3, (4, SEQ), device=dev); vb = torch.randint(0, 49, (4, SEQ), device=dev)
        pad = torch.zeros(4, SEQ, dtype=torch.bool, device=dev)
        with torch.no_grad():
            a = mm(gid, vb, pad).float()
            with torch.autocast("cuda", torch.bfloat16):
                b = mm(gid, vb, pad).float()
        print(f"[bf16 check] median rel err {torch.median(torch.abs(a-b)/torch.abs(a).clamp(min=1e-6)):.2e} "
              f"(ours on A40: 6e-4..2e-3 -> safe)\n", flush=True)

    cfgs = [(2048, 24, 16, 16, 1, "1.13B accum=1"),
            (2048, 24, 16, 16, 4, "1.13B accum=4"),
            (2048, 24, 16, 16, 8, "1.13B accum=8"),
            (2048, 24, 16, 8, 16, "1.13B b8 accum=16")]
    out = {}
    for d, L, h, batch, accum, label in cfgs:
        for comp in (True,):
            try:
                tot, tps, mem, sec = bench(d, L, h, batch, 8, comp, dev, ddp, world, accum)
            except torch.cuda.OutOfMemoryError:
                if m0:
                    print(f"  d={d} L={L} b={batch} compile={comp}: OOM", flush=True)
                torch.cuda.empty_cache(); continue
            if m0:
                days = TARGET_TOKENS / tps / 86400
                print(f"  {label:52s} compile={str(comp):5s} {tot/1e6:7.0f}M "
                      f"{tps:9,.0f} tok/s {mem:5.1f}GB/gpu -> {days:5.1f} days", flush=True)
                out[f"d{d}_L{L}_b{batch}_c{int(comp)}"] = dict(params=tot, tok_s=tps, gb=mem, days=days)
            torch.cuda.empty_cache()
    if m0:
        json.dump(out, open("cluster_benchmark.json", "w"), indent=1)
        print("\nwrote cluster_benchmark.json", flush=True)
        print("NOTE: torch.compile gave us 2.6x — if it is not faster here, check torch>=2.4 and warmup.", flush=True)


if __name__ == "__main__":
    main()
