"""Recompute Table 1 from the archived donor-split sweep and check every cell."""
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path
import re
from statistics import median

import pandas as pd
from layer_selected_table import selected

paper = Path(__file__).resolve().parents[1]
data = pd.read_csv(paper / "data/alpha_sweep_all_layers.csv").rename(columns={"donor_split": "split"})
scores = {model: selected(group).composite for model, group in data.groupby("model")}
models = ["scGPT", "TranscriptFormer", "UCE", "Geneformer", "scGPT (106 d.)"]
methods = {"Diff-of-means": "diffmeans", "Logistic probe": "probe", "Random": "random", "SAE clamp-10": "sae:clamp10"}
for basis in ("PCA", "ICA", "SAE"):
    for k, key in [(1, "top1"), (10, "combo10")]:
        methods[f"{basis} top-{k}"] = f"{basis.lower()}:{key}"

table = (paper / "main.tex").read_text().split(r"\label{tab:main}")[1].split(r"\bottomrule")[0]
errors = []
for name, key in methods.items():
    row, = [line for line in table.splitlines() if line.strip().startswith(name + " &")]
    expected = re.findall(r"\d+\.\d+", row)
    values = [Decimal(f"{scores[m][key]:.2f}") for m in models]
    values.insert(4, median(values[:4]).quantize(Decimal(".01"), rounding=ROUND_HALF_UP))
    print(f"{name:16}", *values)
    if list(map(str, values)) != expected:
        errors.append(f"{name} differs from manuscript {expected}")
if errors:
    raise SystemExit("\n".join(errors))
print("All 60 entries match Table 1.")
