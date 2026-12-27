"""Follow-up gate (plan in README, 24 Dec): the rebuilt caches must reproduce the 13 Dec numbers before anything new is
scored. Run after `embed.py`, then `ST_OUT=results/v2/gate predict.py` and `ST_OUT=results/v2/gate agent_prep.py`.
  predict: blocked-CV median r 0.19 and 14 genes above 0.3 (same 50 genes)
  agent world: the same 14 clusters and the same reference ranking for all 20 cell types, so the agent repeats
               ask the same questions with the same answers as 13 Dec
Writes results/v2/gate.json; exit code 1 if either part fails."""
import json, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
R, G = ROOT / "results", ROOT / "results" / "v2" / "gate"
old_p, new_p = json.load(open(R / "predict_summary.json")), json.load(open(G / "predict_summary.json"))
old_w, new_w = json.load(open(R / "agent_world.json")), json.load(open(G / "agent_world.json"))

predict_ok = (old_p["genes"] == new_p["genes"] and abs(new_p["blocked"]["median_r"] - 0.19) <= 0.005
              and new_p["blocked"]["n_r_gt_0_3"] == 14)
diff = [t for t in old_w["gt"] if old_w["gt"][t]["ranking"] != new_w["gt"].get(t, {}).get("ranking")]
world_ok = old_w["n_clusters"] == new_w["n_clusters"] and old_w["markers"] == new_w["markers"] and not diff
res = dict(predict=dict(ok=predict_ok, dec13=old_p["blocked"], rebuilt=new_p["blocked"], same_genes=old_p["genes"] == new_p["genes"]),
           agent_world=dict(ok=world_ok, clusters_dec13=old_w["n_clusters"], clusters_rebuilt=new_w["n_clusters"],
                            same_markers=old_w["markers"] == new_w["markers"], ranking_differs_for=diff),
           ok=predict_ok and world_ok)
json.dump(res, open(ROOT / "results" / "v2" / "gate.json", "w"), indent=1)
print(json.dumps(res, indent=1))
sys.exit(0 if res["ok"] else 1)
