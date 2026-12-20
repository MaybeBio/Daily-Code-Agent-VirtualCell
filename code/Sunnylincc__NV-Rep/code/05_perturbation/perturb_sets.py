"""Joint knockdown of gene sets, with the same model, propagation and readouts as perturb.py.
Sets: a selected gene set (joint_knockdown_set in candidate_genes.json), and the top 5, 10 and 20 vulnerability-driving genes of the NV-Rep gene ranking.
Null: 100 random sets of the same size, each gene drawn from the expression- and detection-matched pool of a set member.
Also records the gene-ranking perturbation score of each single candidate. Writes perturb_sets.csv, perturb_sets_null.csv."""
import os
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "perturb.py")).read().split("rows, cells_rows = [], []")[0]
exec(src)
import pandas as pd, numpy as np

def perturbed_set(js, cells):
    P = Ld[cells].copy(); D = np.zeros_like(P)
    for j in js:
        d = -P[:, j]
        keep, beta = propagate(j)
        D[:, keep] += d[:, None] * beta[None, :]
    P = np.clip(P + D, 0, None)
    P[:, js] = 0
    return P

RK = pd.read_csv(os.path.join(os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")), "03_gene_ranking", "nvrep_rgc_outputs") + "/"
                 "multi_component_gene_ranking_primary/ranking_05_combined_primary_score.csv")
vul = RK[RK.combined_direction == "vulnerability_driving"].sort_values("combined_primary_rank_desc").gene.tolist()
vul = [g for g in vul if g.upper() in gi]
SETS = {CFG.get("joint_knockdown_label", "Selected genes"): list(CFG["joint_knockdown_set"]),
        "Top 5 vulnerability genes": vul[:5], "Top 10 vulnerability genes": vul[:10], "Top 20 vulnerability genes": vul[:20]}

mu = Ld[tgt].mean(0); det = (Ld[tgt] > 0).mean(0)
ok = np.where(det >= 0.05)[0]
qmu = pd.Series(pd.qcut(mu[ok], 10, labels=False, duplicates="drop"), index=ok)
qdet = pd.Series(pd.qcut(det[ok], 5, labels=False, duplicates="drop"), index=ok)
def pool_for(j):
    if j not in qmu.index: return ok
    return ok[(qmu.values == qmu[j]) & (qdet.values == qdet[j])]

rng = np.random.default_rng(1); rows, nulls = [], []
for name, gs in SETS.items():
    js = [gi[g.upper()] for g in gs]
    dp, sh, sdp = readout(perturbed_set(js, tgt))
    seed_sh = []
    rows.append(dict(set=name, genes=";".join(gs), n=len(gs), dP_sus=dp.mean(), shift=sh.mean(),
                     shift_C28=sh[sub[tgt] == "28_FmidiOFF"].mean(), shift_C36=sh[sub[tgt] == "36_Novel"].mean(),
                     frac_cells_shift_pos=float((sh > 0).mean())))
    for b in range(100):
        rj = [int(rng.choice(pool_for(j))) for j in js]
        dpn, shn, _ = readout(perturbed_set(rj, tgt))
        nulls.append(dict(set=name, rep=b, dP_sus=dpn.mean(), shift=shn.mean()))
    n = pd.DataFrame([x for x in nulls if x["set"] == name])
    rows[-1]["null_pct_shift"] = float((n["shift"] >= rows[-1]["shift"]).mean())
    rows[-1]["null_mean_shift"] = float(n["shift"].mean())
    print(rows[-1], flush=True)
pd.DataFrame(rows).to_csv("perturb_sets.csv", index=False); pd.DataFrame(nulls).to_csv("perturb_sets_null.csv", index=False)
cand = RK.set_index("gene").reindex(CAND)[["perturbation_score", "combined_primary_rank_desc", "combined_direction"]]
cand.to_csv("candidate_ranking_scores.csv"); print(cand)
