"""Per-layer cell embeddings from frozen Geneformer-V2-104M (12 layers, d=768).

Tokenisation follows geneformer.tokenizer: counts are normalised to 10k per cell,
divided by the pretraining-corpus gene medians, and genes are sorted by that value
(descending); the top 4094 are kept and wrapped in <cls> ... <eos>. Expression
magnitude never reaches the model, only the rank order.

Saves emb/<name>_mean.npy and emb/<name>_cls.npy with shape (cells, 13, 768);
layer 0 is the embedding-layer output (token + position, LayerNorm).
"""
import argparse
import pickle

import numpy as np
import scanpy as sc
import torch
from transformers import BertConfig, BertModel

p = argparse.ArgumentParser()
p.add_argument("--random_init", action="store_true", help="untrained control: same architecture, no checkpoint")
p.add_argument("--data", default="data/pbmc50k.h5ad")
p.add_argument("--name", default=None)
p.add_argument("--max_len", type=int, default=4096)
p.add_argument("--batch_size", type=int, default=48)
p.add_argument("--attn_budget", type=int, default=60_000_000, help="max batch * seq_len^2")
p.add_argument("--variant", default="full", choices=["full", "emb_only", "nocontext"],
               help="ablations of the pretrained model: emb_only = pretrained embedding module + random-init blocks; "
                    "nocontext = pretrained weights, but every "
                    "token attends only to itself (each gene is processed alone, so no gene-gene interaction)")
p.add_argument("--context_until", type=int, default=0,
               help="with --variant nocontext: the first K blocks run intact, self-only attention starts after block K")
p.add_argument("--seed", type=int, default=0)
p.add_argument("--outdir", default="emb")
args = p.parse_args()
name = args.name or ("geneformer_random" if args.random_init else "geneformer")

CKPT = "ckpt/geneformer"
torch.manual_seed(args.seed)
dev = "cuda"

tok = pickle.load(open(f"{CKPT}/geneformer/token_dictionary_gc104M.pkl", "rb"))
med = pickle.load(open(f"{CKPT}/geneformer/gene_median_dictionary_gc104M.pkl", "rb"))
name2id = pickle.load(open(f"{CKPT}/geneformer/gene_name_id_dict_gc104M.pkl", "rb"))

ad = sc.read_h5ad(args.data)
ens = [name2id.get(g) for g in ad.var_names]
keep = np.array([e is not None and e in tok and e in med for e in ens])
print(f"genes in Geneformer vocab: {keep.sum()}/{len(keep)}")
gene_tok = np.array([tok[e] for e, k in zip(ens, keep) if k])
gene_med = np.array([med[e] for e, k in zip(ens, keep) if k], dtype=np.float32)
n_counts = np.asarray(ad.X.sum(1)).ravel()  # total counts over all genes, as in the reference tokenizer
X = ad.X[:, keep].tocsr()

tokens = []
for i in range(X.shape[0]):
    row = X[i]
    v = row.data / n_counts[i] * 1e4 / gene_med[row.indices]
    o = np.argsort(-v, kind="stable")[: args.max_len - 2]
    tokens.append(np.concatenate([[tok["<cls>"]], gene_tok[row.indices][o], [tok["<eos>"]]]))
lengths = np.array([len(t) for t in tokens])
print("token length median/max:", np.median(lengths), lengths.max())

if args.random_init:
    model = BertModel(BertConfig.from_pretrained(f"{CKPT}/Geneformer-V2-104M"), add_pooling_layer=False)
else:
    model = BertModel.from_pretrained(f"{CKPT}/Geneformer-V2-104M", add_pooling_layer=False)
if args.variant == "emb_only":
    rnd = BertModel(BertConfig.from_pretrained(f"{CKPT}/Geneformer-V2-104M"), add_pooling_layer=False)
    model.encoder.load_state_dict(rnd.encoder.state_dict())
    del rnd
model.eval().to(dev)
NL, D = model.config.num_hidden_layers, model.config.hidden_size

N = len(tokens)
out_mean = np.zeros((N, NL + 1, D), dtype=np.float16)
out_cls = np.zeros((N, NL + 1, D), dtype=np.float16)
order = np.argsort(lengths)
# batches hold a fixed budget of batch * length^2 (attention memory), so long cells get small batches
batches, s = [], 0
while s < N:
    bs = int(max(1, min(args.batch_size, args.attn_budget // int(lengths[order[s]]) ** 2)))
    while bs > 1 and bs * int(lengths[order[min(s + bs, N) - 1]]) ** 2 > args.attn_budget:
        bs -= 1
    batches.append(order[s:s + bs]); s += bs
print("batches:", len(batches), flush=True)
with torch.no_grad():
    for bi, idx in enumerate(batches):
        L = lengths[idx].max()
        ids = torch.zeros((len(idx), L), dtype=torch.long)
        for j, i in enumerate(idx):
            ids[j, :lengths[i]] = torch.from_numpy(tokens[i])
        ids = ids.to(dev)
        att = ids != 0
        with torch.autocast("cuda", dtype=torch.bfloat16):
            if args.variant == "nocontext":
                # softmax over a single key is 1, so a length-1 sequence per token equals self-only attention
                h = model.embeddings(input_ids=ids)
                hidden = [h]
                ext = torch.zeros(ids.shape, device=dev, dtype=h.dtype).masked_fill(~att, torch.finfo(h.dtype).min)[:, None, None, :]
                for i, layer in enumerate(model.encoder.layer):
                    if i < args.context_until:  # intact block
                        h = layer(h, attention_mask=ext)
                        h = h[0] if isinstance(h, tuple) else h
                    else:  # closed form of self-only attention: weight 1 on the token itself
                        a = layer.attention
                        h = a.output.LayerNorm(a.output.dense(a.self.value(h)) + h)
                        h = layer.output.LayerNorm(layer.output.dense(layer.intermediate(h)) + h)
                    hidden.append(h)
            else:
                hidden = model(input_ids=ids, attention_mask=att, output_hidden_states=True).hidden_states
        m = att.float()
        m[:, 0] = 0  # exclude <cls>
        m[torch.arange(len(idx)), torch.as_tensor(lengths[idx] - 1)] = 0  # exclude <eos>
        m = (m / m.sum(1, keepdim=True)).unsqueeze(-1)
        for l, h in enumerate(hidden):
            h = h.float()
            out_mean[idx, l] = (h * m).sum(1).cpu().numpy()
            out_cls[idx, l] = h[:, 0].cpu().numpy()
        if bi % 200 == 0:
            print(f"batch {bi}/{len(batches)} len {L}", flush=True)

np.save(f"{args.outdir}/{name}_mean.npy", out_mean)
np.save(f"{args.outdir}/{name}_cls.npy", out_cls)
print("saved", name, out_mean.shape)
