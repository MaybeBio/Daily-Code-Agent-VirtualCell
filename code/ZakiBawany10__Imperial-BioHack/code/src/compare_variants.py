"""Compare the current ranking with variants A, B, C. Prints a markdown table.

Run after: python3 src/merge.py && python3 src/merge.py --variant {A,B,C}
"""
import pandas as pd

GENES = ["TNF", "JAK1", "JAK2", "JAK3", "TYK2", "IL12B", "IL23A", "ITGA4", "ITGB7", "S1PR1",
         "S1PR5", "TNFSF15", "IL6ST", "OSMR"]
SMOKE = {"TNF", "TNFSF15", "ITGA4", "IL23A", "IL12B", "JAK1", "IL6ST", "OSMR", "IL11"}
RUNS = {"current": "data/ranking_full.csv", "A": "data/ranking_A.csv",
        "B": "data/ranking_B.csv", "C": "data/ranking_C.csv"}

expr = pd.read_csv("scores/scores_expression.csv")
no_rna = set(expr.groupby("ensembl_id").pct_expressing.max().loc[lambda s: s < 0.10].index)
runs = {k: pd.read_csv(v) for k, v in RUNS.items()}
top = {k: r.head(100) for k, r in runs.items()}
cur = set(top["current"].symbol)

rows = {}
for g in GENES:
    rows[g] = {k: (int(r.loc[r.symbol == g, "rank"].iloc[0]) if (r.symbol == g).any() else "—")
               for k, r in runs.items()}
summary = {}
for k, t in top.items():
    s = set(t.symbol)
    ct = t.cell_type.value_counts()
    summary[k] = {
        "smoke test (of 9)": len(SMOKE & s),
        "enter / leave vs current": "—" if k == "current" else f"+{len(s - cur)} / -{len(cur - s)}",
        "fibro / macro / tie": f"{ct.get('fibroblast', 0)} / {ct.get('macrophage', 0)} / {ct.get('tie', 0)}",
        "novel (phase 0)": int((t.clin_max_phase == 0).sum()),
        "no RNA in either cell type": int(t.ensembl_id.isin(no_rna).sum()),
    }

cols = list(RUNS)
lines = ["| | " + " | ".join(cols) + " |", "|---|" + "---|" * len(cols)]
lines += [f"| {g} | " + " | ".join(str(v[c]) for c in cols) + " |" for g, v in rows.items()]
lines += [f"| **{m}** | " + " | ".join(str(summary[c][m]) for c in cols) + " |"
          for m in next(iter(summary.values()))]
print("\n".join(lines))
for k in ["A", "B", "C"]:
    s = set(top[k].symbol)
    print(f"\n{k} enters: {', '.join(sorted(s - cur))}\n{k} leaves: {', '.join(sorted(cur - s))}")
