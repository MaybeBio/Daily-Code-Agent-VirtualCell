"""Calibration for the $200 sizing decision. Replaces two ASSUMPTIONS with measurements:
  (1) the bf16/AMP speedup (I assumed 2.2x)
  (2) throughput at d>512 (I assumed tokens/s ~ 1/non-embedding-params)
and adds the safety check that matters for our architecture:
  (3) does bf16 survive the sqnorm attention?  a = s^2/sum(s^2) SQUARES the scores, which eats
      bf16's 8-bit mantissa. If fp32-vs-bf16 predictions diverge or the loss curve separates, bf16
      is off the table and the fp32 row is the real budget.

Synthetic data (throughput/numerics don't depend on content), so no corpus needed -> runs anywhere.

  python calib_bf16.py --configs 512x8,1024x16,1280x20 --batch 64 --steps 30 --out calib.json
"""
import os, sys, time, json, argparse
import numpy as np, torch
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scale_lib import ScratchSCGPT, batch_of, N_BINS  # noqa: E402

V_DEFAULT = 60697
MAXLEN = 512


def synth(n_cells, maxlen, V, seed=0):
    g = torch.Generator().manual_seed(seed)
    return {"gid": torch.randint(0, V - 3, (n_cells, maxlen), generator=g, dtype=torch.int32),
            "val": torch.randint(1, N_BINS, (n_cells, maxlen), generator=g).to(torch.int8),
            "n": torch.full((n_cells,), maxlen, dtype=torch.long)}


def build(d, L, V, dev, heads=8):
    dff = d * 2                      # our bilinear FFN convention (dff = 2d in scale_lib terms)
    m = ScratchSCGPT(V, "bilinear", d, L, heads, dff, N_BINS).to(dev)
    tot = sum(p.numel() for p in m.parameters())
    emb = m.gene_emb.weight.numel() + m.val_emb.weight.numel()
    return m, tot, tot - emb


def run_steps(m, data, dev, batch, steps, bf16, warmup=5, capture_losses=False):
    opt = torch.optim.AdamW(m.parameters(), lr=1e-4, weight_decay=1e-2)
    g = torch.Generator(device=dev).manual_seed(0)
    rng = np.random.default_rng(0)
    N = data["gid"].shape[0]
    torch.cuda.reset_peak_memory_stats()
    losses = []
    t0 = None
    for s in range(steps + warmup):
        idx = torch.from_numpy(rng.choice(N, batch, replace=False))
        gid, vin, pad, mask, val = batch_of(data, idx, dev, g, 0.4)
        with torch.autocast(device_type="cuda", dtype=torch.bfloat16, enabled=bf16):
            pred = m(gid, vin, pad)
            loss = ((pred.float() - val.float())[mask] ** 2).mean()
        opt.zero_grad(); loss.backward()
        torch.nn.utils.clip_grad_norm_(m.parameters(), 1.0)
        opt.step()
        if capture_losses:
            losses.append(float(loss))
        if s == warmup - 1:
            torch.cuda.synchronize(); t0 = time.time()
    torch.cuda.synchronize()
    sec_step = (time.time() - t0) / steps
    return sec_step, torch.cuda.max_memory_allocated() / 1e9, losses


@torch.no_grad()
def numerics(m, data, dev, batch=8):
    """same weights, same batch: fp32 vs bf16 forward. Corr + max abs err on predictions."""
    g = torch.Generator(device=dev).manual_seed(0)
    idx = torch.arange(batch)
    gid, vin, pad, mask, val = batch_of(data, idx, dev, g, 0.4)
    p32 = m(gid, vin, pad).float()
    with torch.autocast(device_type="cuda", dtype=torch.bfloat16):
        p16 = m(gid, vin, pad).float()
    a, b = p32[mask].cpu().numpy(), p16[mask].cpu().numpy()
    corr = float(np.corrcoef(a, b)[0, 1]) if a.size > 1 else float("nan")
    denom = np.maximum(np.abs(a), 1e-6)
    return corr, float(np.max(np.abs(a - b))), float(np.median(np.abs(a - b) / denom))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--configs", default="512x8,1024x16,1280x20")
    ap.add_argument("--batch", type=int, default=64); ap.add_argument("--steps", type=int, default=30)
    ap.add_argument("--loss-steps", type=int, default=100)
    ap.add_argument("--vocab-size", type=int, default=V_DEFAULT)
    ap.add_argument("--out", default="calib.json")
    args = ap.parse_args()
    dev = "cuda"
    print(f"[calib] {torch.cuda.get_device_name(0)} | torch {torch.__version__}", flush=True)
    data = synth(4096, MAXLEN, args.vocab_size)
    out = {"gpu": torch.cuda.get_device_name(0), "torch": torch.__version__, "configs": {}}

    for cfg in args.configs.split(","):
        d, L = (int(x) for x in cfg.split("x"))
        rec = {}
        for bf16 in (False, True):
            batch = args.batch
            while batch >= 4:
                try:
                    torch.manual_seed(0)
                    m, tot, blk = build(d, L, args.vocab_size, dev)
                    sec, mem, _ = run_steps(m, data, dev, batch, args.steps, bf16)
                    tps = batch * MAXLEN / sec
                    tag = "bf16" if bf16 else "fp32"
                    rec[tag] = dict(sec_step=sec, batch=batch, tok_s=tps, peak_gb=mem,
                                    params_M=tot / 1e6, nonemb_M=blk / 1e6)
                    print(f"[calib] d={d} L={L} {tag}: {sec:.3f}s/step b={batch} "
                          f"{tps:,.0f} tok/s peak={mem:.1f}GB ({tot/1e6:.0f}M params)", flush=True)
                    if bf16:                       # numerics + loss-curve comparison once per config
                        c, mx, rel = numerics(m, data, dev)
                        rec["numerics"] = dict(corr=c, max_abs=mx, median_rel=rel)
                        print(f"[calib]   numerics fp32-vs-bf16: corr={c:.6f} max_abs={mx:.4f} med_rel={rel:.2e}", flush=True)
                        torch.manual_seed(0); m2, *_ = build(d, L, args.vocab_size, dev)
                        _, _, l32 = run_steps(m2, data, dev, batch, args.loss_steps, False, capture_losses=True)
                        torch.manual_seed(0); m3, *_ = build(d, L, args.vocab_size, dev)
                        _, _, l16 = run_steps(m3, data, dev, batch, args.loss_steps, True, capture_losses=True)
                        f32, f16 = float(np.mean(l32[-20:])), float(np.mean(l16[-20:]))
                        rec["loss_curve"] = dict(fp32_final=f32, bf16_final=f16,
                                                 rel_gap=abs(f16 - f32) / max(f32, 1e-9))
                        print(f"[calib]   {args.loss_steps}-step loss: fp32={f32:.3f} bf16={f16:.3f} "
                              f"rel_gap={abs(f16-f32)/max(f32,1e-9):.3%}", flush=True)
                    del m; torch.cuda.empty_cache()
                    break
                except torch.cuda.OutOfMemoryError:
                    torch.cuda.empty_cache(); batch //= 2
                    print(f"[calib] d={d} L={L} OOM -> batch {batch}", flush=True)
        if "fp32" in rec and "bf16" in rec:
            rec["bf16_speedup"] = rec["bf16"]["tok_s"] / rec["fp32"]["tok_s"]
            print(f"[calib] d={d} L={L} => bf16 speedup {rec['bf16_speedup']:.2f}x", flush=True)
        out["configs"][cfg] = rec
    json.dump(out, open(args.out, "w"), indent=1)
    print(f"[calib] wrote {args.out}", flush=True)


if __name__ == "__main__":
    main()
