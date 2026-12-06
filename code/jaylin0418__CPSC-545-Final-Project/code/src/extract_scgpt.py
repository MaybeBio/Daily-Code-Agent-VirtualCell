"""Per-layer cell embeddings from the frozen scGPT whole-human checkpoint.

Minimal re-implementation of the scGPT encoder (gene embedding + continuous value
encoder + 12 post-norm transformer layers) so that the `scgpt` package and its
flash-attn / torchtext dependencies are not needed. Input pipeline follows
scgpt.tasks.embed_data: non-zero genes only, per-cell quantile binning into 51 bins,
<cls> prepended, random sampling down to 1200 tokens.

Saves emb/<name>_mean.npy and emb/<name>_cls.npy with shape (cells, 13, 512);
layer 0 is the input embedding before any transformer layer.
"""
import argparse
import json

import numpy as np
import scanpy as sc
import torch
import torch.nn as nn

p = argparse.ArgumentParser()
p.add_argument("--random_init", action="store_true", help="untrained control: same architecture, no checkpoint")
p.add_argument("--data", default="data/pbmc50k.h5ad")
p.add_argument("--name", default=None)
p.add_argument("--max_len", type=int, default=1200)
p.add_argument("--batch_size", type=int, default=128)
p.add_argument("--variant", default="full", choices=["full", "emb_only", "nocontext"],
               help="ablations: emb_only = pretrained gene/value embeddings + random-init blocks; "
                    "nocontext = pretrained weights, every token attends only to itself")
p.add_argument("--context_until", type=int, default=0,
               help="with --variant nocontext: the first K blocks run intact, self-only attention starts after block K")
p.add_argument("--seed", type=int, default=0)
p.add_argument("--outdir", default="emb")
args = p.parse_args()
name = args.name or ("scgpt_random" if args.random_init else "scgpt")

CKPT = "ckpt/scgpt_human"
D, NHEAD, DHID, NLAYERS, NBINS, PAD_VALUE = 512, 8, 512, 12, 51, -2
torch.manual_seed(args.seed)
rng = np.random.default_rng(args.seed)
dev = "cuda"


class ScGPTEncoder(nn.Module):
    def __init__(self, ntoken, pad_id):
        super().__init__()
        self.embedding = nn.Embedding(ntoken, D, padding_idx=pad_id)
        self.enc_norm = nn.LayerNorm(D)
        self.v_linear1 = nn.Linear(1, D)
        self.v_linear2 = nn.Linear(D, D)
        self.v_norm = nn.LayerNorm(D)
        layer = nn.TransformerEncoderLayer(D, NHEAD, DHID, dropout=0.0, batch_first=True, activation="relu")
        self.layers = nn.TransformerEncoder(layer, NLAYERS, enable_nested_tensor=False).layers

    def forward(self, genes, values, pad_mask, nocontext=False, context_until=0):
        g = self.enc_norm(self.embedding(genes))
        v = self.v_norm(self.v_linear2(torch.relu(self.v_linear1(values.clamp(max=512).unsqueeze(-1)))))
        h = g + v
        hidden = [h]
        for i, layer in enumerate(self.layers):
            if nocontext and i >= context_until:
                # self-only attention: with a single key the attention weight is 1, so the block reduces to
                # out_proj(W_v x) + MLP, applied to every token independently
                a = layer.self_attn
                v = torch.nn.functional.linear(h, a.in_proj_weight[2 * D:], a.in_proj_bias[2 * D:])
                h = layer.norm1(h + a.out_proj(v))
                h = layer.norm2(h + layer.linear2(torch.relu(layer.linear1(h))))
            else:
                h = layer(h, src_key_padding_mask=pad_mask)
            hidden.append(h)
        return hidden


def load_state(model):
    sd = torch.load(f"{CKPT}/best_model.pt", map_location="cpu")
    new = {}
    for k, v in sd.items():
        if k.startswith("encoder."):
            new[k.replace("encoder.", "")] = v
        elif k.startswith("value_encoder."):
            new[k.replace("value_encoder.", "v_")] = v
        elif k.startswith("transformer_encoder.layers."):
            k = k.replace("transformer_encoder.", "")
            k = k.replace("self_attn.Wqkv.weight", "self_attn.in_proj_weight")
            k = k.replace("self_attn.Wqkv.bias", "self_attn.in_proj_bias")
            new[k] = v
    model.load_state_dict(new, strict=True)
    print("loaded scGPT checkpoint, tensors:", len(new))


def bin_values(x):
    """scGPT per-cell quantile binning of non-zero values into 1..NBINS-1."""
    bins = np.quantile(x, np.linspace(0, 1, NBINS - 1))
    left = np.digitize(x, bins)
    right = np.digitize(x, bins, right=True)
    return np.ceil(rng.random(len(x)) * (right - left) + left).astype(np.float32)


vocab = json.load(open(f"{CKPT}/vocab.json"))
pad_id, cls_id = vocab["<pad>"], vocab["<cls>"]
ad = sc.read_h5ad(args.data)
gene_ids = np.array([vocab.get(g, -1) for g in ad.var_names])
print(f"genes in scGPT vocab: {(gene_ids >= 0).sum()}/{len(gene_ids)}")
X = ad.X[:, gene_ids >= 0].tocsr()
gene_ids = gene_ids[gene_ids >= 0]

# tokenise all cells once
tokens = []
for i in range(X.shape[0]):
    row = X[i]
    g, v = gene_ids[row.indices], row.data
    if len(g) > args.max_len - 1:
        sel = rng.choice(len(g), args.max_len - 1, replace=False)
        g, v = g[sel], v[sel]
    tokens.append((np.concatenate([[cls_id], g]), np.concatenate([[PAD_VALUE], bin_values(v)])))
lengths = np.array([len(t[0]) for t in tokens])
print("token length median/max:", np.median(lengths), lengths.max())

model = ScGPTEncoder(len(vocab), pad_id)
if not args.random_init:
    rnd = {k: v.clone() for k, v in model.state_dict().items()}
    load_state(model)
    if args.variant == "emb_only":  # the transformer blocks go back to random init
        model.load_state_dict({k: v for k, v in rnd.items() if k.startswith("layers.")}, strict=False)
model.eval().to(dev)

N = len(tokens)
out_mean = np.zeros((N, NLAYERS + 1, D), dtype=np.float16)
out_cls = np.zeros((N, NLAYERS + 1, D), dtype=np.float16)
order = np.argsort(lengths)
with torch.no_grad():
    for s in range(0, N, args.batch_size):
        idx = order[s:s + args.batch_size]
        L = lengths[idx].max()
        genes = torch.full((len(idx), L), pad_id, dtype=torch.long)
        vals = torch.full((len(idx), L), float(PAD_VALUE))
        for j, i in enumerate(idx):
            genes[j, :lengths[i]] = torch.from_numpy(tokens[i][0])
            vals[j, :lengths[i]] = torch.from_numpy(tokens[i][1].astype(np.float32))
        genes, vals = genes.to(dev), vals.to(dev)
        pad = genes == pad_id
        with torch.autocast("cuda", dtype=torch.bfloat16):
            hidden = model(genes, vals, pad, nocontext=args.variant == "nocontext", context_until=args.context_until)
        m = (~pad).float()
        m[:, 0] = 0  # exclude <cls> from the mean pool
        m = (m / m.sum(1, keepdim=True)).unsqueeze(-1)
        for l, h in enumerate(hidden):
            h = h.float()
            out_mean[idx, l] = (h * m).sum(1).cpu().numpy()
            out_cls[idx, l] = h[:, 0].cpu().numpy()
        del hidden, h
        torch.cuda.empty_cache()  # batch shapes change every step; without this the allocator's reserved pool grows without bound
        if (s // args.batch_size) % 50 == 0:
            print(f"{s}/{N}", flush=True)

np.save(f"{args.outdir}/{name}_mean.npy", out_mean)
np.save(f"{args.outdir}/{name}_cls.npy", out_cls)
print("saved", name, out_mean.shape)
