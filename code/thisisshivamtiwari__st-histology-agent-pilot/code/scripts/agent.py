"""A 3-tool agent (Claude Haiku via the Claude Code CLI, JSON tool calls) answers 20 templated questions:
"Which cluster is richest in <cell type>?"  Two conditions: tools read MEASURED expression, or expression PREDICTED
from histology alone. Scored against the marker-score ranking of Leiden clusters (results/agent_world.json).
usage: agent.py measured|predicted [run tag; writes results/v2/agent_<cond>_<tag>.json]"""
import json, os, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np, pandas as pd

ROOT = Path(__file__).resolve().parents[1]
COND = sys.argv[1]
TAG = sys.argv[2] if len(sys.argv) > 2 else ""
W = np.load(ROOT / "cache" / "agent_world.npz", allow_pickle=True)
WJ = json.load(open(ROOT / "results" / "agent_world.json"))
genes = list(W["genes"]); EXPR = W["E"] if COND == "measured" else W["P"]; CL = W["clusters"]; XY = W["xy"]
gidx = {g.upper(): i for i, g in enumerate(genes)}
MAX_TURNS = 6


def pos(x, y):
    qx = (XY[:, 0] < x).mean(); qy = (XY[:, 1] < y).mean()
    return ("top" if qy < 0.33 else "bottom" if qy > 0.66 else "middle") + "-" + ("left" if qx < 0.33 else "right" if qx > 0.66 else "centre")


def cluster_spots():
    out = []
    for k in range(int(CL.max()) + 1):
        m = CL == k
        out.append(dict(cluster=k, spots=int(m.sum()), position=pos(*XY[m].mean(0))))
    return out


def gene_map(gene):
    i = gidx.get(str(gene).upper())
    if i is None:
        return {"error": f"gene {gene} not available; use genes returned by marker_lookup"}
    v = EXPR[:, i]; z = (v - v.mean()) / (v.std() + 1e-9)
    s = pd.Series(z).groupby(CL).mean().sort_values(ascending=False)
    return {"gene": genes[i], "mean_z_by_cluster_top5": {int(k): round(float(x), 2) for k, x in s.head(5).items()},
            "lowest_cluster": int(s.index[-1])}


def marker_lookup(cell_type):
    for t, ms in WJ["markers"].items():
        if t.lower() == str(cell_type).lower():
            return {"cell_type": t, "markers": ms[:15]}
    return {"error": "unknown cell type", "known": list(WJ["markers"])}


TOOLS = {"cluster_spots": lambda a: cluster_spots(), "gene_map": lambda a: gene_map(a.get("gene")),
         "marker_lookup": lambda a: marker_lookup(a.get("cell_type"))}
SYS = ("You analyse a spatial transcriptomics section of an adult mouse brain (10x Visium). Spots are grouped into unnamed "
       "clusters. Tools: cluster_spots{} lists clusters with size and position; marker_lookup{cell_type} returns PanglaoDB marker "
       "genes; gene_map{gene} returns the clusters where that gene is highest (mean z-score). Reply with ONE JSON object per turn: "
       '{"tool": "<name>", "args": {...}} to call a tool, or {"answer": [<cluster ids, best first, at most 3>], "why": "<one sentence>"} '
       f"to finish. You have at most {MAX_TURNS} turns; answer by the last one.")


def call(prompt):
    for attempt in range(3):
        try:
            p = subprocess.run(["claude", "-p", "--model", "haiku", "--tools", "", "--strict-mcp-config", "--setting-sources", "",
                                "--no-session-persistence", "--output-format", "json", "--system-prompt", SYS],
                               input=prompt, capture_output=True, text=True, timeout=900,
                               env=dict(os.environ, MAX_THINKING_TOKENS="0"), cwd=str(ROOT / "results"))
            d = json.loads(p.stdout); t = d["result"]
            return json.loads(t[t.find("{"): t.rfind("}") + 1]), d.get("total_cost_usd", 0)
        except Exception as e:
            print("retry", attempt, repr(e)[:160], file=sys.stderr, flush=True); time.sleep(15)
    return None, 0


def run(cell_type):
    transcript = f"Question: which cluster is richest in {cell_type}?\n"
    cost, calls, tools_used = 0.0, 0, []
    for turn in range(MAX_TURNS):
        j, c = call(transcript + f"\n(turn {turn + 1} of {MAX_TURNS}) Your JSON:")
        cost += c; calls += 1
        if j is None:
            break
        if "answer" in j:
            return dict(cell_type=cell_type, answer=[int(x) for x in j["answer"][:3]], why=j.get("why", ""), calls=calls,
                        cost_usd=cost, tools=tools_used)
        name = j.get("tool"); args = j.get("args", {}) or {}
        res = TOOLS[name](args) if name in TOOLS else {"error": "unknown tool"}
        tools_used.append(f"{name}({json.dumps(args)})")
        transcript += f"\nYou called {name} {json.dumps(args)} -> {json.dumps(res)}\n"
    return dict(cell_type=cell_type, answer=[], why="no answer", calls=calls, cost_usd=cost, tools=tools_used)


if __name__ == "__main__":
    with ThreadPoolExecutor(4) as ex:
        res = list(ex.map(run, list(WJ["gt"])))
    for r in res:
        rk = WJ["gt"][r["cell_type"]]["ranking"]
        r["gt_top1"] = rk[0]; r["top1_correct"] = bool(r["answer"] and r["answer"][0] == rk[0])
        r["top1_in_gt_top2"] = bool(r["answer"] and r["answer"][0] in rk[:2])
    out = ROOT / "results" / (f"v2/agent_{COND}_{TAG}.json" if TAG else f"agent_{COND}.json")
    out.parent.mkdir(exist_ok=True)
    json.dump(res, open(out, "w"), indent=1)
    print(COND, "top1", sum(r["top1_correct"] for r in res), "/", len(res), "| top1 in GT top2",
          sum(r["top1_in_gt_top2"] for r in res), "| calls", sum(r["calls"] for r in res), "| $", round(sum(r["cost_usd"] for r in res), 3))
