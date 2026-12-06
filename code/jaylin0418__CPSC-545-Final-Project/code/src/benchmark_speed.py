"""Wall-clock check: Geneformer forward time vs. token budget and depth.

FLOPs are not wall-clock, so we time the actual forward pass (bf16 autocast, batch of 16 identical-length
random-token sequences, 5 timed repeats after warm-up) for each (tokens, layers) setting. Run on an idle GPU.
Writes results/speed.csv.
"""
import time

import pandas as pd
import torch
from transformers import BertModel

dev = "cuda"
model = BertModel.from_pretrained("ckpt/geneformer/Geneformer-V2-104M", add_pooling_layer=False).eval().to(dev)
layers = model.encoder.layer
rows = []
with torch.no_grad():
    for n_layers in (4, 8, 12):
        model.encoder.layer = layers[:n_layers]
        for k in (256, 512, 1024, 2048, 4096):
            ids = torch.randint(4, 20000, (16, k), device=dev)
            ts = []
            for i in range(7):
                torch.cuda.synchronize(); t0 = time.perf_counter()
                with torch.autocast("cuda", dtype=torch.bfloat16):
                    model(input_ids=ids)
                torch.cuda.synchronize(); ts.append(time.perf_counter() - t0)
            rows.append((n_layers, k, 1000 * sorted(ts[2:])[2] / 16))
            print(rows[-1], flush=True)
df = pd.DataFrame(rows, columns=["layers", "tokens", "ms_per_cell"])
df["speedup_vs_full"] = df.ms_per_cell.iloc[-1] / df.ms_per_cell
df.to_csv("results/speed.csv", index=False)
print(df.round(2).to_string(index=False))
