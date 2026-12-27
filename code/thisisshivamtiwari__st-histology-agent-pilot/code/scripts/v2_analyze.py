"""Follow-up Part B analysis (plan in README, 24 Dec): 3 runs per question per condition (13 Dec run + r2 + r3).
Measures: top-1 and top-2 accuracy per run, how often the agent picks the same top cluster in all 3 runs, and the
paired measured-minus-predicted difference per question. Checks failure lines 3 and 4; folds in the gate and Part A.
Writes results/v2/agent_repeats.json and results/v2/agent_repeats.png."""
import json
from pathlib import Path
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
R, V = ROOT / "results", ROOT / "results" / "v2"
RUNS = {"r1 (13 Dec)": "{c}.json", "r2": "v2/{c}_r2.json", "r3": "v2/{c}_r3.json"}
gt = json.load(open(R / "agent_world.json"))["gt"]
types = list(gt)


def load(cond):
    runs = {}
    for name, pat in RUNS.items():
        rows = {r["cell_type"]: r for r in json.load(open(R / pat.format(c=f"agent_{cond}")))}
        runs[name] = rows
    return runs


out, top1 = {}, {}
for cond in ["measured", "predicted"]:
    runs = load(cond)
    t1 = {n: sum(runs[n][t]["top1_correct"] for t in types) for n in runs}
    t2 = {n: sum(runs[n][t]["top1_in_gt_top2"] for t in types) for n in runs}
    picks = {t: [runs[n][t]["answer"][0] if runs[n][t]["answer"] else None for n in runs] for t in types}
    same3 = sum(len(set(p)) == 1 and p[0] is not None for p in picks.values())
    per_q = {t: sum(runs[n][t]["top1_correct"] for n in runs) for t in types}
    out[cond] = dict(top1_per_run=t1, top1_mean=round(float(np.mean(list(t1.values()))), 2), top1_range=[min(t1.values()), max(t1.values())],
                     top2_per_run=t2, top2_mean=round(float(np.mean(list(t2.values()))), 2),
                     no_answer_per_run={n: sum(not runs[n][t]["answer"] for t in types) for n in runs},
                     same_top_pick_all_3_runs=same3, correct_runs_per_question=per_q, picks=picks,
                     calls=sum(runs[n][t]["calls"] for n in runs for t in types),
                     cost_usd=round(sum(runs[n][t]["cost_usd"] for n in runs for t in types), 3))
    top1[cond] = t1

paired = {t: out["measured"]["correct_runs_per_question"][t] - out["predicted"]["correct_runs_per_question"][t] for t in types}
gap = out["measured"]["top1_mean"] - out["predicted"]["top1_mean"]
res = dict(agent=out, paired_measured_minus_predicted_correct_runs=paired,
           paired_summary=dict(measured_better=sum(v > 0 for v in paired.values()), predicted_better=sum(v < 0 for v in paired.values()),
                               equal=sum(v == 0 for v in paired.values())),
           failure_lines=dict(f3_predicted_more_than_3_lower=bool(gap > 3), f4_measured_same_pick_all_3_below_10=bool(out["measured"]["same_top_pick_all_3_runs"] < 10)),
           mean_top1_gap_measured_minus_predicted=round(gap, 2))
for name in ["gate.json", "section2_summary.json"]:
    if (V / name).exists():
        res[name.removesuffix(".json")] = json.load(open(V / name))
json.dump(res, open(V / "agent_repeats.json", "w"), indent=1)
print(json.dumps({k: v for k, v in res.items() if k != "agent"}, indent=1))
for c in out:
    print(c, {k: out[c][k] for k in ["top1_per_run", "top1_mean", "top2_mean", "same_top_pick_all_3_runs", "no_answer_per_run", "calls", "cost_usd"]})

# one panel: correct top-1 answers out of 20, per run, measured vs predicted
fig, ax = plt.subplots(figsize=(6, 3.4), dpi=150)
x = np.arange(len(RUNS)); w = 0.36
for k, (cond, col) in enumerate([("measured", "#2a78d6"), ("predicted", "#eb6834")]):
    vals = [top1[cond][n] for n in RUNS]
    bars = ax.bar(x + (k - 0.5) * w, vals, w - 0.03, color=col, label=f"tools read {cond} expression")
    ax.bar_label(bars, color="#333333", fontsize=8, padding=2)
ax.set_xticks(x, list(RUNS)); ax.set_ylim(0, 20); ax.set_ylabel("correct top cluster (of 20)")
ax.spines[["top", "right"]].set_visible(False); ax.grid(axis="y", color="#e5e5e5", lw=0.6); ax.set_axisbelow(True)
ax.legend(frameon=False, fontsize=8, loc="upper right")
ax.set_title("Same 20 questions, three runs", fontsize=10, loc="left")
fig.tight_layout(); fig.savefig(V / "agent_repeats.png")
