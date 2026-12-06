"""Per-layer cell embeddings from frozen UCE (33-layer checkpoint, d=1280).

Re-implements the input pipeline of snap-stanford/UCE (eval_data.py / evaluate.py):
each cell is a "sentence" of 1024 genes sampled with replacement with probability
proportional to log1p(count), grouped by chromosome (random chromosome order) and
sorted by genomic start within each chromosome; gene tokens are frozen ESM-2 protein
embeddings (5120-d). Expression magnitude reaches the model only through how often a
gene is sampled.

Fidelity note: the reference code passes the float tensor (1 - mask) as
src_key_padding_mask, which PyTorch treats as an additive bias (+1 on padded
positions) rather than a hard mask. We reproduce that behaviour so the hidden states
match the released pipeline.

Saves <outdir>/<name>_mean.npy and <name>_cls.npy, (cells, 34, 1280); layer 0 = projected ESM-2 tokens + positional
encoding.
"""
import argparse
import math

import numpy as np
import pandas as pd
import scanpy as sc
import torch
import torch.nn as nn

p = argparse.ArgumentParser()
p.add_argument("--random_init", action="store_true", help="untrained transformer on the same frozen ESM-2 tokens")
p.add_argument("--data", default="data/pbmc50k.h5ad")
p.add_argument("--gene_ref", default="data/pbmc50k.h5ad", help="dataset that defines the gene filter (min 10 cells)")
p.add_argument("--name", default=None)
p.add_argument("--outdir", default="emb")
p.add_argument("--batch_size", type=int, default=32)
p.add_argument("--seed", type=int, default=0)
p.add_argument("--variant", default="full", choices=["full", "emb_only", "nocontext"],
               help="ablations: emb_only = pretrained input projection + random-init blocks; "
                    "nocontext = pretrained weights, every token attends only to itself")
p.add_argument("--context_until", type=int, default=0,
               help="with --variant nocontext: the first K blocks run intact, self-only attention starts after block K")
args = p.parse_args()
name = args.name or ("uce33_random" if args.random_init else "uce33")

CK = "ckpt/uce"
MODEL, NLAYERS = f"{CK}/33l_8ep_1024t_1280.torch", 33
D, NHEAD, DHID, TOKEN_DIM, OUT = 1280, 20, 5120, 5120, 1280
PAD, CHROM_RIGHT, CLS, CHROM_OFFSET, SAMPLE = 0, 2, 3, 143574, 1024
HUMAN_OFFSET = 13466  # species_offsets.pkl['human']
torch.manual_seed(args.seed)
np.random.seed(args.seed)
dev = "cuda"


def full_block(i, o):
    return nn.Sequential(nn.Linear(i, o), nn.LayerNorm(o), nn.GELU(), nn.Dropout(0.05))


class PositionalEncoding(nn.Module):
    def __init__(self, max_len=1536):
        super().__init__()
        position = torch.arange(max_len).unsqueeze(1)
        div = torch.exp(torch.arange(0, D, 2) * (-math.log(10000.0) / D))
        pe = torch.zeros(max_len, 1, D)
        pe[:, 0, 0::2] = torch.sin(position * div)
        pe[:, 0, 1::2] = torch.cos(position * div)
        self.register_buffer("pe", pe)


class UCE(nn.Module):  # attribute names mirror the reference TransformerModel so the checkpoint loads strictly
    def __init__(self, nlayers, n_tokens):
        super().__init__()
        self.pos_encoder = PositionalEncoding()
        self.encoder = nn.Sequential(nn.Linear(TOKEN_DIM, D), nn.GELU(), nn.LayerNorm(D))
        self.transformer_encoder = nn.TransformerEncoder(nn.TransformerEncoderLayer(D, NHEAD, DHID, 0.05), nlayers)
        self.decoder = nn.Sequential(full_block(D, 1024), full_block(1024, OUT), full_block(OUT, OUT), nn.Linear(OUT, OUT))
        self.binary_decoder = nn.Sequential(full_block(OUT + 1280, 2048), full_block(2048, 512), full_block(512, 128), nn.Linear(128, 1))
        self.gene_embedding_layer = nn.Sequential(nn.Linear(TOKEN_DIM, D), nn.GELU(), nn.LayerNorm(D))
        self.pe_embedding = nn.Embedding(n_tokens, TOKEN_DIM)

    def forward(self, tok, mask, nocontext=False, context_until=0):
        """tok: (seq, batch) token ids; mask: (batch, seq) 1 = real token. Returns hidden states and raw tokens."""
        raw = nn.functional.normalize(self.pe_embedding(tok), dim=2)
        h = self.encoder(raw) * math.sqrt(D) + self.pos_encoder.pe[: tok.size(0)]
        hidden = [h]
        for i, layer in enumerate(self.transformer_encoder.layers):
            if nocontext and i >= context_until:
                # self-only attention: with a single key the weight is 1, so the block is out_proj(W_v x) + MLP per token
                a = layer.self_attn
                v = nn.functional.linear(h, a.in_proj_weight[2 * D:], a.in_proj_bias[2 * D:])
                h = layer.norm1(h + a.out_proj(v))
                h = layer.norm2(h + layer.linear2(layer.activation(layer.linear1(h))))
            else:
                h = layer(h, src_key_padding_mask=(1 - mask))  # float mask: additive, as in the reference code
            hidden.append(h)
        official = nn.functional.normalize(self.decoder(h)[0], dim=1)
        return hidden, official, raw


# ---- gene -> token / chromosome / start tables (human) ----
ref = sc.read_h5ad(args.gene_ref, backed="r")
ad = sc.read_h5ad(args.data)
assert (ad.var_names == ref.var_names).all()
ref_X = sc.read_h5ad(args.gene_ref).X
expressed = np.asarray((ref_X > 0).sum(0)).ravel() >= 10
del ref_X

human_pe = torch.load(f"{CK}/pe/protein_embeddings/Homo_sapiens.GRCh38.gene_symbol_to_embedding_ESM2.pt", weights_only=True)
pe_genes = {g.upper(): i for i, g in enumerate(human_pe.keys())}
del human_pe
chrom = pd.read_csv(f"{CK}/species_chrom.csv")
chrom["spec_chrom"] = pd.Categorical(chrom["species"] + "_" + chrom["chromosome"].astype(str))
chrom["code"] = chrom["spec_chrom"].cat.codes
hc = chrom[chrom["species"] == "human"].drop_duplicates("gene_symbol").set_index("gene_symbol")

upper = [g.upper() for g in ad.var_names]
keep = np.array([e and (g in pe_genes) and (g in hc.index) for g, e in zip(upper, expressed)])
genes = [g for g, k in zip(upper, keep) if k]
tok_idx = np.array([pe_genes[g] + HUMAN_OFFSET for g in genes])
g_chrom = hc.loc[genes, "code"].values.astype(np.int64)
g_start = hc.loc[genes, "start"].values
print(f"genes usable by UCE: {keep.sum()}/{len(keep)}")
X = ad.X[:, keep].tocsr()


def sentence(row):
    w = np.log1p(row.data)
    choice = row.indices[np.random.choice(len(w), size=SAMPLE, p=w / w.sum(), replace=True)]
    ch = g_chrom[choice]
    uq = np.unique(ch)
    np.random.shuffle(uq)
    out = [CLS]
    for c in uq:
        loc = choice[ch == c]
        out.append(int(c) + CHROM_OFFSET)
        out.extend(tok_idx[loc[np.argsort(g_start[loc], kind="stable")]])
        out.append(CHROM_RIGHT)
    return np.array(out, dtype=np.int64)


# ---- model ----
sd = torch.load(MODEL, map_location="cpu", weights_only=True)
n_tokens = sd["pe_embedding.weight"].shape[0]
model = UCE(NLAYERS, n_tokens)
if args.random_init:
    model.pe_embedding.weight.data.copy_(sd["pe_embedding.weight"])  # ESM-2 tokens are inputs, not learned weights
else:
    rnd = {k: v.clone() for k, v in model.state_dict().items()}
    model.load_state_dict(sd, strict=True)
    print("loaded", MODEL)
    if args.variant == "emb_only":  # the transformer blocks go back to random init
        model.load_state_dict({k: v for k, v in rnd.items() if k.startswith("transformer_encoder.")}, strict=False)
del sd
model.eval().to(dev)

N, NL = X.shape[0], NLAYERS
out_mean = np.zeros((N, NL + 1, D), dtype=np.float16)
out_cls = np.zeros((N, NL + 1, D), dtype=np.float16)
with torch.no_grad():
    for s in range(0, N, args.batch_size):
        sents = [sentence(X[i]) for i in range(s, min(s + args.batch_size, N))]
        L = max(len(t) for t in sents)
        tok = torch.full((len(sents), L), PAD, dtype=torch.long)
        for j, t in enumerate(sents):
            tok[j, : len(t)] = torch.from_numpy(t)
        tok = tok.to(dev)
        mask = (tok != PAD).float()
        is_gene = ((tok >= 4) & (tok < CHROM_OFFSET)).float()
        wgt = (is_gene / is_gene.sum(1, keepdim=True)).t().unsqueeze(-1)  # (seq, batch, 1)
        with torch.autocast("cuda", dtype=torch.bfloat16):
            hidden, _, _ = model(tok.t(), mask, nocontext=args.variant == "nocontext", context_until=args.context_until)
        sl = slice(s, s + len(sents))
        for l, h in enumerate(hidden):
            h = h.float()
            out_mean[sl, l] = (h * wgt).sum(0).cpu().numpy()
            out_cls[sl, l] = h[0].cpu().numpy()
        del hidden, h
        torch.cuda.empty_cache()
        if (s // args.batch_size) % 100 == 0:
            print(f"{s}/{N} len {L}", flush=True)

np.save(f"{args.outdir}/{name}_mean.npy", out_mean)
np.save(f"{args.outdir}/{name}_cls.npy", out_cls)
print("saved", name, out_mean.shape)
