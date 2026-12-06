"""Steps 4-7: combine scores, filter junk, diversify mechanisms, sanity-check, write top 100.
Usage: 08_rank.py <results_dir> <out_tag> [isp_scores_csv ...]"""
import sys, os, numpy as np, pandas as pd
res, tag, isp_files = sys.argv[1], sys.argv[2], sys.argv[3:]
W = dict(isp=0.25, cause=0.20, drug=0.15, spec=0.15, de=0.10, robust=0.05, lr=0.05, module=0.05)
# the 'Monocyte' labels are scarce in healthy tissue and look neutrophil-like (CSF3R, FCGR3B, CXCR2; ~600 genes per cell): supporting arm only
CT_W = {'Fibroblast': 1.0, 'Macrophage': 1.0, 'Monocyte': 0.9}
comp = pd.read_csv(f'{res}/components.csv')
c = comp[comp.eligible & (comp.det_frac >= 0.03) & comp.stat_inflamed.notna()].copy()
pct = lambda s: s.rank(pct=True)
c['de_pct'] = c.groupby('cell_type').stat_inflamed.transform(pct)
c['spec_pct'] = c.groupby('cell_type').specificity_log2.transform(pct)
c['drug'] = c.drug_weight
# step 3 of the review: drop core-essential genes (CEGv2, Hart et al.) - every cell needs them, so they are poor, toxic targets
if 'core_essential' in c.columns: c = c[~c.core_essential.fillna(False).astype(bool)].copy()
# cause vs response. (a) data: genes already raised in UNINFLAMED Crohn's tissue are less likely to be a mere consequence of
# active inflammation; (b) literature: genetic / clinical / experimental evidence that the gene drives IBD
c['uninfl_pct'] = c.groupby('cell_type').stat_uninflamed.transform(pct).fillna(0.5)
LIT = {'driver': {'genetic': 1.0, 'clinical': 1.0, 'experimental': 0.75, 'none': 0.5}, 'unclear': 0.35, 'response': 0.0}
if os.path.exists(f'{res}/literature_evidence.csv'):
    lit = pd.read_csv(f'{res}/literature_evidence.csv').drop_duplicates('gene').set_index('gene')
    def lit_score(g):
        if g not in lit.index: return 0.35
        r = lit.loc[g]; v = LIT.get(r.role, 0.35)
        return v.get(str(r.evidence_type), 0.5) if isinstance(v, dict) else v
    c['lit'] = c.gene.map(lit_score); c['lit_role'] = c.gene.map(lit.role).fillna('not assessed'); c['lit_evidence'] = c.gene.map(lit.evidence_type).fillna(''); c['lit_detail'] = c.gene.map(lit.detail).fillna('')
    prot = lit.detail.fillna('').str.contains(r'protective|not an inhibition target|loss-of-function is pathogenic|agonism', case=False)
    c['lit_direction'] = c.gene.map(prot).map({True: 'protective or loss-of-function: modulate/restore, not inhibit', False: ''}).fillna('')
    c['lit_confidence'] = c.gene.map(lit.confidence).fillna(''); c['lit_source'] = c.gene.map(lit.source).fillna('')
    c['cause'] = 0.65 * c.lit + 0.35 * c.uninfl_pct
else:
    c['lit_role'] = 'not assessed'; c['lit_evidence'] = ''; c['lit_detail'] = ''; c['lit_direction'] = ''; c['lit_confidence'] = ''; c['lit_source'] = ''; c['cause'] = c.uninfl_pct
# ligand-receptor crosstalk: is the gene part of a signalling pair that is switched on between the focus cell types?
if os.path.exists(f'{res}/lr_gene_scores.csv'):
    L = pd.read_csv(f'{res}/lr_gene_scores.csv'); c = c.merge(L, on=['cell_type', 'gene'], how='left')
    c['lr'] = c.lr_score.fillna(0); c['lr_best_pair'] = c.lr_best_pair.fillna('')
else: c['lr'] = 0.0; c['lr_best_pair'] = ''
# robustness: up-regulation replicated in both donor cohorts, and a Healthy < uninflamed < inflamed gradient
rp = [f'{res}/replication_{ct}.csv' for ct in CT_W]
if all(os.path.exists(f) for f in rp):
    R = pd.concat([pd.read_csv(f) for f in rp])[['cell_type', 'gene', 'stat_disc', 'stat_repl', 'repl_stat', 'replicated_up', 'trend_rho', 'rho_within_CD']]
    c = c.merge(R, on=['cell_type', 'gene'], how='left')
    c['robust'] = 0.6 * c.groupby('cell_type').repl_stat.transform(pct).fillna(0.3) + 0.4 * c.groupby('cell_type').trend_rho.transform(pct).fillna(0.3)
    c['replicated_up'] = c.replicated_up.fillna(False).astype(bool)
else: c['robust'] = c.de_pct; c['replicated_up'] = False; c['trend_rho'] = np.nan
have_isp = bool(isp_files)
if have_isp:
    isp = pd.concat([pd.read_csv(f).assign(model=f) for f in isp_files])
    isp = isp[isp.kind == 'candidate']
    # model score: movement along the disease->healthy axis (primary) + relative shift toward the healthy centroid
    isp['z'] = 0.7 * isp.proj_expr_z.clip(-6, 6) + 0.3 * isp.shift_expr_z.clip(-6, 6)
    g = isp.groupby(['cell_type', 'gene']).agg(isp_z=('z', 'mean'), isp_models_pos=('z', lambda z: int((z > 1).sum())), identity_kept=('identity_kept', 'min'), n_ko_cells=('n_cells', 'first')).reset_index()
    g['isp_pct'] = g.groupby('cell_type').isp_z.transform(pct)
    c = c.merge(g, on=['cell_type', 'gene'], how='left')
    c['screened'] = c.isp_pct.notna()
    # unscreened genes get a below-median model score: they were not prioritised into the screen
    c['isp_use'] = c.isp_pct.fillna(0.25)
    # knockout evidence from the neutrophil-like 'monocyte' arm counts half (scarce, low-RNA healthy reference)
    mm = c.cell_type == 'Monocyte'; c.loc[mm, 'isp_use'] = 0.5 + 0.5 * (c.loc[mm, 'isp_use'] - 0.5)
    # pathway-level model evidence: how strongly the knockouts of a mechanism's screened members move cells toward healthy
    mod = c[c.screened].groupby(['cell_type', 'mechanism']).isp_z.apply(lambda z: z.nlargest(max(3, len(z) // 4)).mean()).rename('module_z').reset_index()
    mod['module'] = mod.groupby('cell_type').module_z.transform(lambda z: (z - z.min()) / (z.max() - z.min()))
    c = c.merge(mod, on=['cell_type', 'mechanism'], how='left'); c['module'] = c.module.fillna(0)
    print(mod.pivot(index='mechanism', columns='cell_type', values='module').round(2).to_string())
    c['score_ct'] = W['isp'] * c.isp_use + W['de'] * c.de_pct + W['spec'] * c.spec_pct + W['drug'] * c.drug + W['module'] * c.module + W['cause'] * c.cause + W['robust'] * c.robust + W['lr'] * c.lr
else:
    c['module'] = 0.0
    s = W['de'] + W['spec'] + W['drug'] + W['cause'] + W['robust'] + W['lr']
    c['score_ct'] = (W['de'] * c.de_pct + W['spec'] * c.spec_pct + W['drug'] * c.drug + W['cause'] * c.cause + W['robust'] * c.robust + W['lr'] * c.lr) / s
c['score_ct_w'] = c.score_ct * c.cell_type.map(CT_W)
best = c.sort_values('score_ct_w', ascending=False).groupby('gene').head(1).set_index('gene')
agg = c.groupby('gene').agg(score_max=('score_ct_w', 'max'), score_mean=('score_ct_w', 'mean'), n_ct=('cell_type', 'size'))
tab = best.join(agg)
tab['score'] = 0.85 * tab.score_max + 0.15 * tab.score_mean
# direction: an inhibition target should not be clearly DOWN in disease in its best cell type
tab = tab[~((tab.stat_inflamed < -2) & (tab.padj_inflamed < 0.05))]
tab = tab.sort_values('score', ascending=False)
tab['rank_raw'] = np.arange(1, len(tab) + 1)
# step 6: greedy selection with a soft cap per mechanism
# caps reflect the mechanisms most central to IBD in these cell types; interferon-response genes are mostly
# downstream markers rather than drivers, so they are capped lower
CAP = {'Cytokine / chemokine signalling': 22, 'Innate immune sensing / inflammasome': 18, 'JAK-STAT signalling': 16, 'Fibrosis / ECM remodelling': 14,
       'Interferon / antigen presentation': 8, 'Metabolism / hypoxia / oxidative stress': 10, 'Growth factor / RTK / other signalling': 10,
       'NF-kB / MAPK signalling': 10, 'Leukocyte trafficking / adhesion': 10, 'Cell death / stress / autophagy': 8, 'Other': 8}
DEFAULT_CAP = 10; FAMILY_CAP = 4
ann = pd.read_csv(f'{res}/gene_annotation.csv', index_col=0)
generic = ('domain containing', 'CD molecules', 'Receptor ligands', 'Endogenous ligands', 'MicroRNA protein coding host genes', 'Interleukins')
def family(g):
    gs = [x for x in str(ann.gene_group.get(g, '')).split('|') if x and x != 'nan' and not any(k in x for k in generic)]
    return gs[0] if gs else None
picked, counts, fam = [], {}, {}
for g, r in tab.iterrows():
    m = r.mechanism; f = family(g)
    strong = r.get('lit_role', '') == 'driver' and r.get('lit_evidence', '') in ('genetic', 'clinical')   # well-evidenced drivers: no family cap, +6 on the mechanism cap
    if counts.get(m, 0) >= CAP.get(m, DEFAULT_CAP) + (6 if strong else 0): continue
    if f and fam.get(f, 0) >= FAMILY_CAP and not strong: continue
    picked.append(g); counts[m] = counts.get(m, 0) + 1
    if f: fam[f] = fam.get(f, 0) + 1
    if len(picked) == 100: break
top = tab.loc[picked].copy(); top['rank'] = np.arange(1, 101)
# specificity reported separately for the two focus cell types: log2(mean expression in the cell type / mean over the 50 non-focus
# cell types) and the share of cells of that type expressing the gene
for ct, k in [('Fibroblast', 'fibroblast'), ('Macrophage', 'macrophage')]:
    x = comp[comp.cell_type == ct].set_index('gene')
    top[f'specificity_{k}_log2'] = x.specificity_log2.reindex(top.index).round(2).values
    top[f'pct_cells_{k}'] = (100 * x.det_frac.reindex(top.index)).round(1).values
top['specific_to'] = np.select([(top.specificity_fibroblast_log2 >= 1) & (top.specificity_macrophage_log2 >= 1), top.specificity_fibroblast_log2 >= 1, top.specificity_macrophage_log2 >= 1], ['both', 'fibroblast', 'macrophage'], 'neither (broad)')
print('specificity of the top 100:', top.specific_to.value_counts().to_dict())
cols = ['rank', 'ensembl', 'cell_type', 'score', 'mechanism', 'drug_class', 'log2FoldChange_inflamed', 'padj_inflamed', 'de_pct', 'spec_pct', 'drug', 'module', 'cause', 'uninfl_pct', 'robust', 'replicated_up', 'trend_rho', 'lr', 'lr_best_pair', 'lit_role', 'lit_evidence', 'lit_confidence', 'lit_direction', 'lit_detail', 'lit_source', 'specific_to', 'specificity_fibroblast_log2', 'pct_cells_fibroblast', 'specificity_macrophage_log2', 'pct_cells_macrophage'] + (['isp_z', 'isp_pct', 'screened', 'identity_kept', 'n_ko_cells'] if have_isp else []) + ['rank_raw', 'gene_name']
top.reset_index()[['gene'] + cols].to_csv(f'{res}/top100_{tag}_detailed.csv', index=False)
top.reset_index()[['rank', 'gene']].to_csv(f'{res}/top100_{tag}.csv', index=False)
tab.reset_index().to_csv(f'{res}/all_ranked_{tag}.csv', index=False)
print('mechanism mix:', top.mechanism.value_counts().to_dict())
print('best cell type mix:', top.cell_type.value_counts().to_dict())
if 'hallmarks' in top.columns:
    hm = top.hallmarks.fillna('').str.split(';').explode(); hm = hm[hm != ''].value_counts()
    print('hallmark coverage (sets with >=3 genes):', {k: int(v) for k, v in hm.items() if v >= 3}, '| genes in any hallmark:', int((top.hallmarks.fillna('') != '').sum()))
print('replicated in both cohorts:', int(top.replicated_up.sum()), '| in an active ligand-receptor pair:', int((top.lr > 0).sum()))
print('literature role mix:', top.lit_role.value_counts().to_dict(), '| evidence:', top.lit_evidence.replace('', 'n/a').value_counts().to_dict(), '| protective-direction genes:', list(top.index[top.lit_direction != '']))
print('drug class mix:', top.drug_class.fillna('none').value_counts().to_dict())
print('TOP 100:', ', '.join(top.index))
# baseline for comparison: pure DE (best signed stat across fibroblast/macrophage)
b = comp[comp.cell_type.isin(['Fibroblast', 'Macrophage'])].groupby('gene').stat_inflamed.max().sort_values(ascending=False)
base = list(b.index[:100]); print('overlap with pure-DE top100:', len(set(base) & set(top.index)))
pd.DataFrame({'rank': range(1, 101), 'gene': base}).to_csv(f'{res}/baseline_de_top100.csv', index=False)
known = 'TNF IL23A IL12B JAK1 JAK2 TYK2 OSM OSMR TNFSF15 IL1B IL6 IL6ST ITGA4 ITGB7 S1PR1 PDE4B RIPK2 NOD2 STAT3 TNFRSF1A IL1R1 TREM1 CSF2RB IL10RA IL23R IL18 PTGS2 CARD9 LRRK2 PTPN22 ATG16L1 SMAD7 IRF5 NFKB1 CCL2 CXCL8 MMP3 IL11 IL13RA2 TLR4 NLRP3'.split()
rk = pd.Series(np.arange(1, len(tab) + 1), index=tab.index); fin = top['rank']
print('SANITY (final rank / raw rank of', len(tab), '):')
print('  ' + ', '.join(f'{k}:{int(fin[k]) if k in fin.index else "-"}/{int(rk[k]) if k in rk.index else "n.a."}' for k in known))
