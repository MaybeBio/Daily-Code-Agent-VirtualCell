"""Speed of Geneformer against input length (Table S7): wall-clock time of one forward pass through all 12 blocks.

bf16 autocast, batches of 16 random token sequences of exactly k tokens, median of 5 timed repeats after 2 warm-up
passes, for k = 256 ... 4,096. Run on an otherwise idle GPU. Writes results/speed.csv.
"""
import time

import pandas as pd
import torch
from transformers import BertModel

dev = "cuda"
model = BertModel.from_pretrained("ckpt/geneformer/Geneformer-V2-104M", add_pooling_layer=False).eval().to(dev)
rows = []
with torch.no_grad():
    for k in (256, 512, 1024, 2048, 4096):
        ids = torch.randint(4, 20000, (16, k), device=dev)
        ts = []
        for i in range(7):
            torch.cuda.synchronize(); t0 = time.perf_counter()
            with torch.autocast("cuda", dtype=torch.bfloat16):
                model(input_ids=ids)
            torch.cuda.synchronize(); ts.append(time.perf_counter() - t0)
        rows.append((k, 1000 * sorted(ts[2:])[2] / 16))  # median of the 5 timed passes, per cell
        print(rows[-1], flush=True)
df = pd.DataFrame(rows, columns=["tokens", "ms_per_cell"])
df["speedup_vs_full"] = df.ms_per_cell.iloc[-1] / df.ms_per_cell
df.to_csv("results/speed.csv", index=False)
print(df.round(2).to_string(index=False))
