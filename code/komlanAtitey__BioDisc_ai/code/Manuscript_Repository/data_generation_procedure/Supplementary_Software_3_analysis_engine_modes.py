#!/usr/bin/env python3
"""
BioDisc modes evaluation: Run Analysis + Hypothesis Evaluation.
Computes real, reproducible numbers characterising the two knowledge-driven modes:
  A. Hypothesis Evaluation - construct-validity discrimination of coherent (true) vs incoherent
     (decoy) hypotheses by the grounded plausibility/confidence scores (ROC-AUC, Mann-Whitney,
     Cliff's delta), plus determinism.
  B. Run Analysis - robustness of the mechanism prioritisation to the choice of rank-aggregation
     method (Spearman across composite/ensemble/Borda/TOPSIS/Bayesian), determinism, and coverage
     across several diseases.
Writes modes_data.json.
"""
from __future__ import annotations
import json, warnings, itertools
import numpy as np
warnings.filterwarnings("ignore")
from scipy import stats as sps
from sklearn.metrics import roc_auc_score

from biodisc import genesets
from biodisc.hypothesis_eval import evaluate_hypothesis
from biodisc import BioDiscPipeline, ProjectConfig, DiseaseProfile
from biodisc.ranking.ensemble import ensemble_ranking
from biodisc.ranking.mcda import topsis_ranking
from biodisc.ranking.bayesian import bayesian_ranking

CRIT = ["literature_support", "biological_plausibility", "network_centrality",
        "robustness", "reproducibility", "statistical_confidence"]
CRIT_W = {"literature_support": 0.20, "biological_plausibility": 0.20, "network_centrality": 0.15,
          "robustness": 0.15, "reproducibility": 0.15, "statistical_confidence": 0.15}

def cliffs(a, b):
    a, b = np.asarray(a), np.asarray(b)
    gt = sum((x > b).sum() for x in a); lt = sum((x < b).sum() for x in a)
    return (gt - lt) / (len(a) * len(b))

# ----------------- A. Hypothesis Evaluation construct validity ----------------- #
def hypothesis_discrimination(disease="Alzheimer's disease", seed=7):
    lib = genesets.library()
    big = [(k, v) for k, v in lib.items() if len(v) >= 6]
    rng = np.random.default_rng(seed)
    procs = ["co-regulate", "jointly drive", "cooperate in", "converge on"]

    def score_set(hs):
        plaus, conf = [], []
        for h in hs:
            r = evaluate_hypothesis(h, disease=disease, seed=seed)["scores"]
            plaus.append(r["plausibility"]); conf.append(r["scientific_confidence"])
        return np.array(plaus), np.array(conf)

    # ---- Test 1 (grounding/specificity): grounded+directional vs vague+ungrounded ----
    dverbs = ["activates", "inhibits", "upregulates", "suppresses", "phosphorylates"]
    grounded, vague = [], []
    genes_by_pw = {k: list(dict.fromkeys(v)) for k, v in big}
    for pname, genes in big:
        for _ in range(3):
            g = rng.choice(genes, size=2, replace=False)
            grounded.append(f"{g[0]} {rng.choice(dverbs)} {pname} signalling, driving {g[1]}-dependent "
                            f"pathology in {disease}")
    vague_templates = [
        "Certain cellular factors may be associated with disease processes in {d}.",
        "Some molecular changes could contribute to the progression of {d}.",
        "An unspecified pathway might play a role in {d}.",
        "Various biological mechanisms are possibly involved in {d}.",
        "It is conceivable that some process influences outcomes in {d}.",
    ]
    for _ in range(len(grounded)):
        vague.append(rng.choice(vague_templates).format(d=disease))
    gp, gc = score_set(grounded); vp, vc = score_set(vague)
    y1 = np.r_[np.ones(len(gp)), np.zeros(len(vp))]
    auc_ground = roc_auc_score(y1, np.r_[gp, vp])
    _, p_ground = sps.mannwhitneyu(gp, vp, alternative="greater")

    # ---- Test 2 (fine coherence): same-pathway vs cross-pathway gene triples ----
    true_h, decoy_h = [], []
    for pname, genes in big:
        gl = list(dict.fromkeys(genes))
        for _ in range(3):
            g = rng.choice(gl, size=3, replace=False)
            true_h.append(f"{g[0]}, {g[1]} and {g[2]} {rng.choice(procs)} {pname} signalling in {disease}")
    pwnames = list(genes_by_pw)
    for _ in range(len(true_h)):
        p3 = rng.choice(pwnames, size=3, replace=False)
        g = [rng.choice(genes_by_pw[p]) for p in p3]
        decoy_h.append(f"{g[0]}, {g[1]} and {g[2]} {rng.choice(procs)} multiple distinct pathways in {disease}")
    tp, tc = score_set(true_h); dp, dc = score_set(decoy_h)
    y2 = np.r_[np.ones(len(tp)), np.zeros(len(dp))]
    auc_coh = roc_auc_score(y2, np.r_[tp, dp])

    d1 = evaluate_hypothesis(grounded[0], disease=disease, seed=seed)["scores"]
    d2 = evaluate_hypothesis(grounded[0], disease=disease, seed=seed)["scores"]
    det = all(abs(d1[k] - d2[k]) < 1e-12 for k in ("plausibility", "novelty", "evidence_support",
                                                   "translational_relevance", "scientific_confidence"))
    return dict(
        grounding_test=dict(n_per_group=len(gp), auc=float(auc_ground),
                            grounded_mean=float(gp.mean()), grounded_sd=float(gp.std(ddof=1)),
                            vague_mean=float(vp.mean()), vague_sd=float(vp.std(ddof=1)),
                            cliffs_delta=float(cliffs(gp, vp)), mannwhitney_p=float(p_ground),
                            conf_grounded=float(gc.mean()), conf_vague=float(vc.mean()),
                            grounded_scores=[float(x) for x in gp], vague_scores=[float(x) for x in vp]),
        coherence_test=dict(n_per_group=len(tp), auc=float(auc_coh),
                            same_pathway_mean=float(tp.mean()), cross_pathway_mean=float(dp.mean()),
                            same_scores=[float(x) for x in tp], cross_scores=[float(x) for x in dp]),
        deterministic=bool(det),
    )

# ----------------- B. Run Analysis rank-aggregation robustness ----------------- #
def _mech_scores(mechs):
    return {m.id: {c: float(getattr(m, c)) for c in CRIT} for m in mechs}

def run_analysis_robustness(diseases, seed=7):
    coverage = []
    agreement = None
    det = None
    for i, dis in enumerate(diseases):
        res = BioDiscPipeline(seed=seed, progress=lambda m: None).run(
            ProjectConfig(disease=DiseaseProfile(name=dis)))
        mechs = res.mechanisms
        coverage.append(dict(disease=dis, n_mechanisms=len(mechs),
                             n_candidates=len(res.therapeutic_candidates or []),
                             n_biomarkers=len(res.biomarkers or []),
                             n_hypotheses=len(res.hypotheses or []),
                             mean_composite=float(np.mean([m.composite_score() for m in mechs])) if mechs else 0.0))
        if i == 0 and len(mechs) >= 4:
            sc = _mech_scores(mechs); ids = list(sc)
            # aggregation methods -> ranking (dict id->rank position)
            rankings = {}
            comp = {m.id: m.composite_score() for m in mechs}
            rankings["composite"] = comp
            rankers = {c: {mid: sc[mid][c] for mid in ids} for c in CRIT}
            rankings["ensemble_mean"] = {r.item: r.score for r in ensemble_ranking(rankers, CRIT_W, mode="mean_score")}
            rankings["borda"] = {r.item: r.score for r in ensemble_ranking(rankers, CRIT_W, mode="borda")}
            rankings["topsis"] = dict(topsis_ranking(sc, CRIT_W, {c: True for c in CRIT}))
            obs = {mid: [sc[mid][c] for c in CRIT] for mid in ids}
            rankings["bayesian"] = {k: v["mean"] for k, v in bayesian_ranking(obs).items()}
            # pairwise Spearman on the induced rankings
            names = list(rankings); mat = np.zeros((len(names), len(names)))
            order_ref = ids
            def rankvec(d):
                return np.array([sorted(d, key=lambda k: -d[k]).index(mid) for mid in order_ref])
            for a in range(len(names)):
                for b in range(len(names)):
                    rho = sps.spearmanr(rankvec(rankings[names[a]]), rankvec(rankings[names[b]])).correlation
                    mat[a, b] = 1.0 if np.isnan(rho) else rho
            off = mat[np.triu_indices(len(names), 1)]
            agreement = dict(methods=names, matrix=mat.tolist(),
                             mean_offdiag=float(np.mean(off)), min_offdiag=float(np.min(off)),
                             top1_consensus=len(set(sorted(rankings[n], key=lambda k: -rankings[n][k])[0] for n in names)) == 1)
        if i == 0:
            res2 = BioDiscPipeline(seed=seed, progress=lambda m: None).run(
                ProjectConfig(disease=DiseaseProfile(name=dis)))
            a = [m.composite_score() for m in mechs]; b = [m.composite_score() for m in res2.mechanisms]
            det = bool(len(a) == len(b) and max(abs(x - y) for x, y in zip(sorted(a), sorted(b))) < 1e-12)
    return dict(coverage=coverage, aggregation_agreement=agreement, deterministic=det)

if __name__ == "__main__":
    print("A. Hypothesis Evaluation discrimination ...")
    hyp = hypothesis_discrimination()
    g = hyp["grounding_test"]; c = hyp["coherence_test"]
    print(f"   grounding AUC (grounded vs vague) = {g['auc']:.3f} "
          f"(grounded {g['grounded_mean']:.3f} vs vague {g['vague_mean']:.3f}, MW p={g['mannwhitney_p']:.2e})")
    print(f"   fine-coherence AUC (same vs cross pathway) = {c['auc']:.3f} (honest limitation if ~0.5)")
    print(f"   deterministic = {hyp['deterministic']}")
    print("B. Run Analysis robustness + coverage ...")
    diseases = ["Alzheimer's disease", "Parkinson's disease", "Amyotrophic lateral sclerosis",
                "Multiple sclerosis", "Huntington's disease"]
    run = run_analysis_robustness(diseases)
    ag = run["aggregation_agreement"]
    print(f"   rank-aggregation mean Spearman = {ag['mean_offdiag']:.3f} (min {ag['min_offdiag']:.3f}); "
          f"top-1 consensus={ag['top1_consensus']}; deterministic={run['deterministic']}")
    for cov in run["coverage"]:
        print(f"   {cov['disease']:<34} mech={cov['n_mechanisms']} cand={cov['n_candidates']} "
              f"bmk={cov['n_biomarkers']} hyp={cov['n_hypotheses']} meanS={cov['mean_composite']:.3f}")
    json.dump(dict(hypothesis_eval=hyp, run_analysis=run,
                   config=dict(diseases=diseases, seed=7)),
              open("/mnt/user-data/outputs/biodisc_evaluation/modes_data.json", "w"), indent=2)
    print("wrote modes_data.json")
