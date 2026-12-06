"""Real scGPT (whole-human, 12L/8H/512d) cell embeddings on the SAME labeled cells, per-layer sweep +
kNN/ARI eval — head-to-head with our 1M model. Our tokenization IS scGPT's (same vocab, same 51-bin scheme),
so the cache feeds straight in. Runs via the pinned scgpt package (torchtext stubbed, flash-attn not needed).
"""
import os, sys, json
import numpy as np, torch
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, "/workspace/stubs"); sys.path.insert(0, "/workspace/scGPT"); sys.path.insert(0, HERE)
from scgpt.model.model import TransformerModel  # noqa: E402
from celltype_bench import evaluate  # noqa: E402

dev = "cuda" if torch.cuda.is_available() else "cpu"
vocab = json.load(open("vocab.json"))
model = TransformerModel(ntoken=len(vocab), d_model=512, nhead=8, d_hid=512, nlayers=12, vocab=vocab,
                         dropout=0.2, pad_token="<pad>", pad_value=-2.0, input_emb_style="continuous",
                         use_fast_transformer=False, do_mvc=False, do_dab=False, use_batch_labels=False,
                         cell_emb_style="avg-pool", n_cls=1)
ck = torch.load("best_model.pt", map_location="cpu")
sd = {k.replace("Wqkv.", "in_proj_"): v for k, v in ck.items()}
miss, unexp = model.load_state_dict(sd, strict=False)
print(f"[scgpt] loaded whole-human: {len(miss)} missing / {len(unexp)} unexpected params", flush=True)
model.transformer_encoder.enable_nested_tensor = False   # else hook outputs are nested tensors
model.transformer_encoder.use_nested_tensor = False
model.to(dev).eval()

data = torch.load("celltype.pt")
y = data["y"].numpy(); names = data["label_names"]
counts = np.bincount(y, minlength=len(names)); keep_types = set(np.where(counts >= 20)[0])
keep = np.array([yi in keep_types for yi in y]); yk = y[keep]
print(f"[scgpt] {keep.sum()} cells / {len(keep_types)} types (>=20 each)", flush=True)

NL = 12
caps = {}
for li in range(NL):
    model.transformer_encoder.layers[li].register_forward_hook(
        (lambda L: (lambda m, i, o: caps.__setitem__(L, o)))(li))

gidA, valA, nA = data["gid"], data["val"], data["n"]
embL = {li: [] for li in range(NL)}
B = 32
with torch.no_grad():
    for b in range(0, gidA.shape[0], B):
        gid = gidA[b:b + B].long().to(dev); val = valA[b:b + B].float().to(dev); nn_ = nA[b:b + B].to(dev)
        L = gid.shape[1]; pad = torch.arange(L, device=dev)[None, :] >= nn_[:, None]
        _ = model._encode(src=gid, values=val, src_key_padding_mask=pad)
        m = (~pad).float().unsqueeze(-1)
        for li in range(NL):
            x = caps[li]
            embL[li].append(((x * m).sum(1) / m.sum(1).clamp(min=1)).float().cpu())
        if b % 3200 == 0:
            print(f"[scgpt] embedded {b}/{gidA.shape[0]}", flush=True)

out = {}
for li in range(NL):
    E = torch.cat(embL[li]).numpy()[keep]
    evaluate(f"scGPT L{li}", E, yk, out)
json.dump(out, open("scgpt_bench.json", "w"), indent=1)
print("[scgpt] wrote scgpt_bench.json", flush=True)
