"""STATE SE-600M attention-GRN on the canonical benchmark cells. RUN WITH .venv_state/bin/python.

Faithful input: STATE's OWN Inference wrapper + create_dataloader build the cell "sentence" (ESM2
protein-embedding tokens, CLS at position 0, counts/RDA/dataset-correction signals, pad_length 2048),
so the model sees exactly what it was trained on. We feed it the SAME 600 cells as every other model
on the benchmark, selected by the row indices stored in native600.npz.

Attention weights: FlashTransformerEncoderLayer computes attention with
F.scaled_dot_product_attention, which returns no weights. Each layer holds a single fused
`qkv_proj`, so we capture each layer's INPUT via a forward-pre-hook and recompute
softmax(QK^T/sqrt(head_dim)) exactly, then head-mean — the same reduction every other adapter uses.

Writes ATT (per layer) + CNT over the benchmark's (TF x target) pool; scoring happens separately in
the main environment so the null/estimator code stays single-sourced.
"""
import os, sys, json, math, argparse
import numpy as np, torch

ROUTE_STATE = "/Volumes/Crucial X6/MacBook/Code/biomi_automation/projects/biotensor/codebase/route_state"
sys.path.insert(0, ROUTE_STATE)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prep", required=True); ap.add_argument("--h5ad", required=True)
    ap.add_argument("--out", required=True); ap.add_argument("--cells", type=int, default=600)
    ap.add_argument("--batch", type=int, default=1)
    args = ap.parse_args()

    d = np.load(args.prep, allow_pickle=True)
    pool = [str(x) for x in d["pool"]]; tfs = [str(x) for x in d["tfs"]]
    rows_wanted = d["cells"]                       # the canonical 600 cell indices
    col = {g: j for j, g in enumerate(pool)}; row = {t: i for i, t in enumerate(tfs)}
    T, P = len(tfs), len(pool)
    print(f"[state] pool {P} x {T} TFs | cells {len(rows_wanted)}", flush=True)

    from state_loader import load_state_se, load_protein_embeds
    dev = "cpu"    # 2048-token attention on MPS is unreliable; CPU is slower but correct
    model, cfg, GENES, info = load_state_se(device=dev, dtype=torch.float32)
    pe_dict, gene_list, _ = load_protein_embeds()
    NL, dm, nh = info["nlayers"], info["d_model"], int(cfg.model.nhead)
    print(f"[state] loaded d={dm} L={NL} heads={nh} missing={len(info['missing'])}", flush=True)

    # ---- subset the benchmark h5ad to exactly the canonical cells ----
    import anndata as ad
    A = ad.read_h5ad(args.h5ad)
    A = A[rows_wanted[:args.cells]].copy()
    print(f"[state] subset adata: {A.shape}", flush=True)

    from state.emb.inference import Inference
    from state.emb.data import create_dataloader
    inferer = Inference(cfg=cfg)
    inferer.init_from_model(model, protein_embeds=pe_dict)
    A = inferer._convert_to_csr(A)
    gene_col = inferer._auto_detect_gene_column(A)
    cfg.model.batch_size = args.batch
    dl = create_dataloader(cfg, adata=A, adata_name="bench", shape_dict=None,
                           data_dir=os.path.dirname(args.h5ad), shuffle=False,
                           protein_embeds=pe_dict, precision=None, gene_column=gene_col)

    # ---- capture each layer's INPUT, recompute exact attention from its fused qkv_proj ----
    layers = model.transformer_encoder.layers
    cap = {}
    hooks = [l.register_forward_pre_hook(
        (lambda idx: (lambda m, inp: cap.__setitem__(idx, inp[0].detach())))(i))
        for i, l in enumerate(layers)]

    ATT = [np.zeros((T, P)) for _ in range(NL)]
    CNT = np.zeros((T, P))
    g2sym = GENES                                   # token index -> gene symbol
    done = 0
    with torch.no_grad():
        for bi, batch in enumerate(dl):
            model._compute_embedding_for_batch(batch)
            toks = batch[0].cpu().numpy()           # (B, Tseq) token indices into GENES
            counts = batch[7].cpu().numpy() if batch[7] is not None else None
            B, Tseq = toks.shape
            for b in range(B):
                valid = np.zeros(Tseq, bool); valid[1:] = True    # position 0 is CLS
                if counts is not None:
                    valid &= (counts[b, :Tseq] > 0)
                pos = np.nonzero(valid)[0]
                tp, gp = [], []
                for p in pos:
                    ti = int(toks[b, p])
                    if ti < 0 or ti >= len(g2sym):
                        continue
                    s = g2sym[ti]
                    if s in row:
                        tp.append((p, row[s]))
                    if s in col:
                        gp.append((p, col[s]))
                if not tp or not gp:
                    continue
                tpa = np.array([p for p, _ in tp]); tra = np.array([r for _, r in tp])
                gpa = np.array([p for p, _ in gp]); gca = np.array([c for _, c in gp])
                rr, cc = np.meshgrid(tra, gca, indexing="ij")
                np.add.at(CNT, (rr.ravel(), cc.ravel()), 1.0)
                keep = torch.from_numpy(np.unique(np.r_[tpa, gpa]))   # only positions we score
                for Li in range(NL):
                    src = cap[Li][b:b + 1]                            # (1, S, d)
                    # S == Tseq + 1: _compute_embedding_for_batch APPENDS a learnable dataset token
                    # (torch.cat(..., dim=1)), so positions 0..Tseq-1 still align with batch[0] and
                    # the extra column is the dataset token. Attend over the full S, read our columns.
                    S = src.shape[1]
                    lay = layers[Li]
                    qkv = lay.qkv_proj(src)
                    q, k, _ = torch.chunk(qkv, 3, dim=-1)
                    hd = dm // nh
                    q = q.view(1, S, nh, hd).transpose(1, 2)
                    k = k.view(1, S, nh, hd).transpose(1, 2)
                    # only the rows we need (TF positions) -> avoids a 2048x2048xheads tensor
                    qs = q[:, :, keep, :]
                    a = torch.softmax((qs @ k.transpose(-2, -1)) / math.sqrt(hd), dim=-1)
                    a = a.mean(1)[0].numpy()                          # head-mean, (len(keep), Tseq)
                    kidx = {int(v): i for i, v in enumerate(keep.numpy())}
                    sub = a[np.array([kidx[int(p)] for p in tpa])][:, gpa]
                    np.add.at(ATT[Li], (rr.ravel(), cc.ravel()), sub.ravel())
                done += 1
            if bi % 20 == 0:
                print(f"  cells {done}/{args.cells}", flush=True)
                np.savez_compressed(args.out, att=np.stack(ATT), cnt=CNT, n_cells=done)
    for h in hooks:
        h.remove()
    np.savez_compressed(args.out, att=np.stack(ATT), cnt=CNT, n_cells=done)
    print(f"[state] wrote {args.out} ({done} cells)", flush=True)


if __name__ == "__main__":
    main()
