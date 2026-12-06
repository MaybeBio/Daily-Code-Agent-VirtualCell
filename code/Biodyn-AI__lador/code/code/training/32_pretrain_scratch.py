"""Part 11a — pretrain a scGPT-like model FROM SCRATCH: natively bilinear vs a matched GELU control.

Everything in Parts 1-10 is a bilinear *distillation* of a GELU-trained scGPT.  Part 10's negative (the
weights-only gene-gene interaction carries no regulatory signal, only abundance) therefore has an escape
hatch: maybe regulatory structure exists in the model but cannot survive being FITTED THROUGH a bilinear
approximation.  Pearce & Dooms train bilinear models NATIVELY -- that is the setting their claims assume.

So we train from random init on the raw tissue data (~97k cells, immune+kidney+lung), with scGPT's masked-
value objective, and we train TWO arms:

    bilinear   FFN = linear2( (W1a x) . (W1b x) )        d_ff = 512      3*d*d_ff params
    gelu       FFN = linear2( GELU(W1 x) )               d_ff = 768      2*d*d_ff params  -> PARAM-MATCHED

THE CONTROL IS THE POINT.  A from-scratch negative is worthless on its own -- if the bilinear model shows no
regulatory signal, that could just mean the model is undertrained or the data too small.  The GELU arm is the
yardstick: same data, same steps, same budget, same evaluation.
  - If GELU learns and bilinear does not -> bilinearity costs capability.
  - If BOTH learn but NEITHER shows regulatory signal -> the negative is about scGPT/the data, not about the
    bilinear approximation, and Part 10's conclusion is upheld in its strongest form.
  - If bilinear DOES show regulatory signal -> Part 10 was an artefact of distillation, and this is a finding.

Architecture (deliberately the Route-A object, so the weights-only read applies directly):
    gene embedding (exact table) + value embedding (52-bin exact table, Step 0 leak 2)
    N x [ post-norm block: LN(x + sqnorm-quadratic-attn(x)) ; LN(x + FFN(x)) ]
    scalar decoder -> predicted bin value;  MSE on masked positions (scGPT's MVC objective)

Writes ckpt/scratch_{bilinear,gelu}.pt + 32_pretrain_scratch.json (val masked-value correlation curves).
Env: ~/anaconda3/envs/bio_mech_interp/bin/python, PYTORCH_ENABLE_MPS_FALLBACK=1.
"""
import os, sys, json, time, math
import numpy as np
import torch
import torch.nn as nn
import h5py

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import scgpt_io as S           # noqa: E402

SEED = 20260713
MAXLEN = int(os.environ.get("PT_LEN", "512"))
N_BINS = 51
D = int(os.environ.get("PT_D", "256"))
NL = int(os.environ.get("PT_LAYERS", "4"))
NH = int(os.environ.get("PT_HEADS", "4"))
DFF = int(os.environ.get("PT_DFF", "512"))            # bilinear d_ff; gelu uses 1.5x for param parity
STEPS = int(os.environ.get("PT_STEPS", "12000"))
BATCH = int(os.environ.get("PT_BATCH", "16"))
LR = float(os.environ.get("PT_LR", "1e-3"))
MASK_RATIO = float(os.environ.get("PT_MASK", "0.4"))
MAX_CELLS = int(os.environ.get("PT_CELLS", "60000"))
ARMS = os.environ.get("PT_ARMS", "bilinear,gelu").split(",")
TAG = os.environ.get("PT_TAG", "")   # namespace checkpoints/json so a scaled run does not clobber the small one
CACHE = os.path.join(HERE, "ckpt", f"scratch_data_{MAXLEN}_{MAX_CELLS}.pt")
MASK_BIN = -1.0                                        # value used for masked positions


# ---------------------------------------------------------------- data
def build_dataset(vocab):
    if os.path.exists(CACHE):
        d = torch.load(CACHE)
        print(f"[pt] loaded cached dataset {tuple(d['gid'].shape)}", flush=True)
        return d
    rng = np.random.default_rng(SEED)
    gene_maps = {t: S._build_gene_name_map(p)[0] for t, p in S.TISSUES.items()}
    gids, vals, ns = [], [], []
    for t, p in S.TISSUES.items():
        with h5py.File(p, "r") as f:
            n_cells = int(f["X"]["indptr"].shape[0]) - 1
            n_genes = len(gene_maps[t])
            take = min(n_cells, MAX_CELLS // len(S.TISSUES))
            sel = rng.permutation(n_cells)[:take]
            print(f"[pt] {t}: {take}/{n_cells} cells", flush=True)
            for k, ci in enumerate(sel):
                expr = S._load_sparse_row(f["X"], int(ci), n_genes)
                r = S.tokenize_cell_scgpt(expr, gene_maps[t], vocab, vocab["<pad>"],
                                          max_seq_len=MAXLEN, n_bins=N_BINS, rng=rng)
                if r is None or r["n_genes"] == 0:
                    continue
                gids.append(np.asarray(r["gene_ids"], dtype=np.int32))
                vals.append(np.asarray(r["gene_values"], dtype=np.float32))
                ns.append(int(r["n_genes"]))
                if (k + 1) % 5000 == 0:
                    print(f"[pt]   {t} {k+1}/{take}", flush=True)
    d = {"gid": torch.from_numpy(np.stack(gids)),
         "val": torch.from_numpy(np.stack(vals)),
         "n": torch.tensor(ns, dtype=torch.long)}
    torch.save(d, CACHE)
    print(f"[pt] built dataset {tuple(d['gid'].shape)} -> {CACHE}", flush=True)
    return d


# ---------------------------------------------------------------- model
class QuadAttn(nn.Module):
    """sqnorm quadratic attention: a = s^2 / sum s^2 -- the Route-A attention."""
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


class BilinearFFN(nn.Module):
    def __init__(self, d, dff):
        super().__init__()
        self.linear1a = nn.Linear(d, dff); self.linear1b = nn.Linear(d, dff)
        self.linear2 = nn.Linear(dff, d)

    def forward(self, x):
        return self.linear2(self.linear1a(x) * self.linear1b(x))


class GeluFFN(nn.Module):
    def __init__(self, d, dff):
        super().__init__()
        self.linear1 = nn.Linear(d, dff); self.linear2 = nn.Linear(dff, d)

    def forward(self, x):
        return self.linear2(nn.functional.gelu(self.linear1(x)))


class Block(nn.Module):
    def __init__(self, d, h, dff, kind):
        super().__init__()
        self.attn = QuadAttn(d, h)
        self.ffn = BilinearFFN(d, dff) if kind == "bilinear" else GeluFFN(d, dff)
        self.norm1 = nn.LayerNorm(d); self.norm2 = nn.LayerNorm(d)

    def forward(self, x, pad):
        x = self.norm1(x + self.attn(x, pad))
        return self.norm2(x + self.ffn(x))


class ScratchSCGPT(nn.Module):
    def __init__(self, V, kind):
        super().__init__()
        dff = DFF if kind == "bilinear" else int(DFF * 1.5)     # parameter parity
        self.kind = kind
        self.gene_emb = nn.Embedding(V, D)
        self.val_emb = nn.Embedding(N_BINS + 2, D)              # bins 0..50 + mask + pad (exact table)
        self.blocks = nn.ModuleList([Block(D, NH, dff, kind) for _ in range(NL)])
        self.dec = nn.Sequential(nn.Linear(D, D), nn.GELU(), nn.Linear(D, 1))

    def encode(self, gid, vbin, pad):
        x = self.gene_emb(gid) + self.val_emb(vbin)
        for b in self.blocks:
            x = b(x, pad)
        return x

    def forward(self, gid, vbin, pad):
        return self.dec(self.encode(gid, vbin, pad)).squeeze(-1)


def load_scratch(kind="bilinear", tag=None, map_location="cpu"):
    """Load a scratch checkpoint and build the model at the CHECKPOINT'S OWN config.

    D/NL/NH/DFF are module globals read from env vars, so a downstream eval that forgets to
    re-export PT_D/PT_LAYERS/PT_DFF would build a differently-shaped model than the checkpoint
    it loads.  Reading the config back off the checkpoint makes every eval self-configuring.
    tag defaults to $PT_TAG ("" -> ckpt/scratch_<kind>.pt, the original single-run behaviour);
    an absolute path is used as-is.
    """
    global D, NL, NH, DFF
    if tag is None:
        tag = os.environ.get("PT_TAG", "")
    path = tag if os.path.isabs(tag) else os.path.join(HERE, "ckpt", f"scratch_{kind}{tag}.pt")
    ck = torch.load(path, map_location=map_location)
    c = ck.get("config", {})
    D, NL, NH, DFF = (c.get("d", D), c.get("layers", NL), c.get("heads", NH), c.get("dff", DFF))
    vocab = S.load_vocab()
    model = ScratchSCGPT(len(vocab), kind)
    model.load_state_dict(ck["model"])          # shape mismatch here = wrong ckpt, and it is LOUD
    print(f"[ck] {os.path.basename(path)}: d={D} layers={NL} heads={NH} dff={DFF} "
          f"val_corr={ck.get('best_val_corr', ck['log'][-1]['val_corr']):.3f}", flush=True)
    return model, ck


def batch_of(data, idx, dev, rng, mask_ratio):
    gid = data["gid"][idx].long().to(dev)
    val = data["val"][idx].to(dev)
    n = data["n"][idx].to(dev)
    L = gid.shape[1]
    ar = torch.arange(L, device=dev)[None, :]
    pad = ar >= n[:, None]
    vbin = val.clamp(0, N_BINS - 1).long()
    vbin = torch.where(pad, torch.full_like(vbin, N_BINS + 1), vbin)          # pad token
    r = torch.rand(gid.shape, device=dev, generator=rng)
    mask = (~pad) & (r < mask_ratio)
    vin = torch.where(mask, torch.full_like(vbin, N_BINS), vbin)              # mask token
    return gid, vin, pad, mask, val


def main():
    dev = S.get_device(); torch.manual_seed(SEED)
    vocab = S.load_vocab()
    V = len(vocab)
    data = build_dataset(vocab)
    N = data["gid"].shape[0]
    perm = torch.randperm(N, generator=torch.Generator().manual_seed(SEED))
    val_idx, tr_idx = perm[:2000], perm[2000:]
    print(f"[pt] cells: {len(tr_idx)} train / {len(val_idx)} val; seq={MAXLEN} vocab={V}", flush=True)

    out = {"config": dict(d=D, layers=NL, heads=NH, dff=DFF, steps=STEPS, batch=BATCH, lr=LR,
                          maxlen=MAXLEN, n_cells=N, mask_ratio=MASK_RATIO), "arms": {}}
    for kind in ARMS:
        torch.manual_seed(SEED)
        m = ScratchSCGPT(V, kind).to(dev)
        npar = sum(p.numel() for p in m.parameters())
        nffn = sum(p.numel() for b in m.blocks for p in b.ffn.parameters())
        print(f"\n[pt] ===== arm = {kind} =====  params {npar/1e6:.2f}M (FFN {nffn/1e6:.2f}M)", flush=True)
        opt = torch.optim.AdamW(m.parameters(), lr=LR, weight_decay=1e-2)
        sch = torch.optim.lr_scheduler.OneCycleLR(opt, max_lr=LR, total_steps=STEPS,
                                                  pct_start=float(os.environ.get("PT_WARMUP_FRAC","0.1")))
        g = torch.Generator(device=dev).manual_seed(SEED)
        rngi = np.random.default_rng(SEED)
        log = []
        t0 = time.time()

        def evaluate():
            m.eval(); ps, ts = [], []
            with torch.no_grad():
                for b in range(0, 512, BATCH):
                    idx = val_idx[b:b + BATCH]
                    gid, vin, pad, mask, val = batch_of(data, idx, dev, g, MASK_RATIO)
                    p = m(gid, vin, pad)
                    ps.append(p[mask].float().cpu().numpy()); ts.append(val[mask].float().cpu().numpy())
            m.train()
            p = np.concatenate(ps); t = np.concatenate(ts)
            return float(np.corrcoef(p, t)[0, 1]), float(((p - t) ** 2).mean())

        calib = int(os.environ.get("PT_CALIB", "0"))       # if set: time this many steps then exit
        clip = float(os.environ.get("PT_CLIP", "0.5"))
        best_val = -1.0; n_skip = 0                          # save the BEST model, not the latest
        tcal = None
        for step in range(1, STEPS + 1):
            if calib and step == 6:
                tcal = time.time()                          # start timing after warmup/compile
            idx = torch.from_numpy(rngi.choice(len(tr_idx), BATCH, replace=False))
            idx = tr_idx[idx]
            gid, vin, pad, mask, val = batch_of(data, idx, dev, g, MASK_RATIO)
            pred = m(gid, vin, pad)
            loss = ((pred - val)[mask] ** 2).mean()
            if not torch.isfinite(loss):                    # a spike would corrupt every weight via AdamW
                n_skip += 1; opt.zero_grad(set_to_none=True); sch.step(); continue
            opt.zero_grad(); loss.backward()
            gn = torch.nn.utils.clip_grad_norm_(m.parameters(), clip)
            if not torch.isfinite(gn):
                n_skip += 1; opt.zero_grad(set_to_none=True); sch.step(); continue
            opt.step(); sch.step()
            if step % 25 == 0 and dev == "mps":
                torch.mps.empty_cache()
            if calib and step == calib:
                sps = (time.time() - tcal) / (calib - 5)
                print(f"[pt] CALIB {kind}: {sps:.3f} s/step  -> "
                      f"{sps*1000/3600:.2f} h per 1000 steps  "
                      f"(free={os.popen('df -g /System/Volumes/Data|tail -1').read().split()[3]}GB)",
                      flush=True)
                return
            if step % 1000 == 0 or step == STEPS:
                c, mse = evaluate()
                log.append(dict(step=step, train_mse=float(loss), val_corr=c, val_mse=mse, n_skip=n_skip))
                print(f"[pt] {kind} step {step}/{STEPS} train_mse={float(loss):.3f} "
                      f"val_corr={c:.3f} val_mse={mse:.3f} skip={n_skip} best={best_val:.3f} "
                      f"({(time.time()-t0)/60:.1f}m)", flush=True)
                if c > best_val:                            # only overwrite the checkpoint on improvement
                    best_val = c
                    torch.save({"model": m.state_dict(), "kind": kind, "log": log,
                                "config": out["config"], "best_val_corr": best_val, "best_step": step},
                               os.path.join(HERE, "ckpt", f"scratch_{kind}{TAG}.pt"))
        c, mse = evaluate()
        c = max(c, best_val)
        out["arms"][kind] = dict(params=npar, ffn_params=nffn, final_val_corr=c, final_val_mse=mse, log=log)
        print(f"[pt] {kind} FINAL val masked-value corr = {c:.3f}", flush=True)
        json.dump(out, open(os.path.join(HERE, f"32_pretrain_scratch{TAG}.json"), "w"), indent=1)

    print("\n[pt] ===== SUMMARY =====", flush=True)
    for k, v in out["arms"].items():
        print(f"[pt]  {k:9s} params {v['params']/1e6:.2f}M  val masked-value corr {v['final_val_corr']:.3f}",
              flush=True)
    print("[pt] If both arms learn comparably, the bilinear form is not the bottleneck and a null on "
          "regulatory signal cannot be blamed on bilinearity.", flush=True)


if __name__ == "__main__":
    main()
