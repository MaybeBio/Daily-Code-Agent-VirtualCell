"""Proper evaluation of each evidence source, with the metric the task actually uses.

The task is top-k retrieval: does the top of the ranking contain established IBD targets? So the metric is
precision@k and enrichment over the base rate, with bootstrap confidence intervals - NOT a global AUC, which
weights every pairwise comparison in the list equally including the thousands of genes we never look at.

Positives: the independently compiled catalogue of established IBD targets (partC rows of the literature file).
These were collected regardless of our ranking, so the data and model pillars - which never see the literature -
can be scored against them honestly. The literature pillar cannot (it would be circular) and is excluded.

Usage: 19_evaluate.py <results_dir>
"""
import sys, numpy as np, pandas as pd, warnings
warnings.filterwarnings('ignore')
res = sys.argv[1]
rng = np.random.default_rng(0)
lit = pd.read_csv(f'{res}/literature_evidence_merged.csv')
POS = set(lit[lit.note.fillna('').str.contains('partC')].gene)
comp = pd.read_csv(f'{res}/components.csv')
ko = pd.read_csv(f'{res}/ko_scores_gf38M.csv'); ko = ko[ko.kind == 'candidate']
oe = pd.read_csv(f'{res}/oe_scores_gf38M.csv'); oe = oe[oe.kind == 'candidate']
L = pd.read_csv(f'{res}/lr_gene_scores.csv')
R = pd.concat([pd.read_csv(f'{res}/replication_{ct}.csv') for ct in ['Fibroblast', 'Macrophage', 'Monocyte']])

def prec_at_k(order, pos, ks):
    """order: gene names best-first. returns precision@k for each k"""
    hit = np.array([g in pos for g in order])
    return {k: hit[:k].sum() / k for k in ks}

def boot_ci(order, pos, k, n=2000):
    """resample the positive set to get a CI on precision@k"""
    hit = np.array([g in pos for g in order[:k]])
    idx = np.array(sorted(pos))
    vals = []
    for _ in range(n):
        s = set(rng.choice(idx, size=len(idx), replace=True))
        vals.append(np.array([g in s for g in order[:k]]).sum() / k)
    return np.percentile(vals, [2.5, 97.5])

KS = [50, 100, 200]
for ct in ['Fibroblast', 'Macrophage']:
    d = comp[(comp.cell_type == ct) & comp.eligible & comp.stat_inflamed.notna() & (comp.det_frac >= 0.005)].copy()
    if 'core_essential' in d.columns: d = d[~d.core_essential.fillna(False).astype(bool)]
    d = d.merge(L[L.cell_type == ct][['gene', 'lr_score']], on='gene', how='left')
    d = d.merge(R[R.cell_type == ct][['gene', 'repl_stat', 'trend_rho']], on='gene', how='left')
    d = d.merge(ko[ko.cell_type == ct][['gene', 'ko_final_z']], on='gene', how='left')
    d = d.merge(oe[oe.cell_type == ct][['gene', 'oe_final_z']], on='gene', how='left')
    pos = POS & set(d.gene); base = len(pos) / len(d)
    pct = lambda s: s.rank(pct=True)
    d['robust'] = 0.6 * pct(d.repl_stat).fillna(0.3) + 0.4 * pct(d.trend_rho).fillna(0.3)
    d['D'] = (0.35 * pct(d.stat_inflamed) + 0.20 * d.robust + 0.30 * pct(d.specificity_log2) + 0.15 * d.lr_score.fillna(0))
    print(f'\n=== {ct}: universe {len(d)} genes, established targets in it {len(pos)}, base rate {100*base:.2f}%')
    print(f'{"score":34s}{"prec@50":>10s}{"prec@100":>11s}{"prec@200":>11s}{"enrich@100":>12s}   95% CI on prec@100')
    rows = [('differential expression (baseline)', 'stat_inflamed'), ('replication + severity gradient', 'robust'),
            ('specificity to this cell type', 'specificity_log2'), ('ligand-receptor crosstalk', 'lr_score'),
            ('DATA pillar (all four combined)', 'D')]
    for lab, col in rows:
        o = d.sort_values(col, ascending=False).gene.tolist()
        p = prec_at_k(o, pos, KS); lo, hi = boot_ci(o, pos, 100)
        print(f'{lab:34s}{100*p[50]:9.1f}%{100*p[100]:10.1f}%{100*p[200]:10.1f}%{p[100]/base:11.1f}x   [{100*lo:.0f}%, {100*hi:.0f}%]')
    # random baseline
    r = [prec_at_k(list(rng.permutation(d.gene.values)), pos, [100])[100] for _ in range(500)]
    print(f'{"random ordering (500 draws)":34s}{"":9s}{100*np.mean(r):10.1f}%{"":10s}{1.0:11.1f}x   [{100*np.percentile(r,2.5):.0f}%, {100*np.percentile(r,97.5):.0f}%]')
    # model pillar: only over the genes that were actually screened
    s = d[d.ko_final_z.notna()]; spos = pos & set(s.gene)
    print(f'  model pillar coverage: {len(s)} of {len(d)} genes screened; established targets among them: {len(spos)} of {len(pos)}')
    if len(spos) >= 10:
        sb = len(spos) / len(s)
        for lab, col in [('  knockout score (screened only)', 'ko_final_z'), ('  overexpression score', 'oe_final_z'), ('  DE within screened set', 'stat_inflamed')]:
            x = s[s[col].notna()]
            o = x.sort_values(col, ascending=False).gene.tolist()
            p = prec_at_k(o, spos, [50, 100]); print(f'{lab:34s}{100*p[50]:9.1f}%{100*p[100]:10.1f}%{"":10s}{p[100]/sb:11.1f}x')
    else:
        print(f'  -> too few established targets inside the screened set ({len(spos)}) to evaluate the model pillar at all.')
