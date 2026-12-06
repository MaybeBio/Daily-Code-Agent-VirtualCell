"""Final ranking, organised as four pillars per gene and cell type:
  M  model evidence      in-silico knockout (necessity) [+ overexpression (sufficiency) when available], pathway-level support
  C  causal evidence     literature evidence by type (genetic / clinical / experimental) + signal already present in uninflamed CD
  D  data evidence       disease up-regulation, replication across cohorts and gradient, specificity to the focus cell type,
                         ligand-receptor crosstalk
  T  tractability        druggable class
Then: junk / essential filters, an evidence-or-model-support gate, mechanism + gene-family diversity, IBD-biology coverage quotas,
and a weight-sensitivity analysis.
Usage: 15_rank_pillars.py <results_dir> <out_tag> --ko f1.csv [f2.csv ...] [--oe g1.csv ...] [--nsens 200]"""
import sys, os, numpy as np, pandas as pd, warnings
warnings.filterwarnings('ignore')
res, tag = sys.argv[1], sys.argv[2]
args = sys.argv[3:]
def grab(flag):
    if flag not in args: return []
    i = args.index(flag) + 1; out = []
    while i < len(args) and not args[i].startswith('--'): out.append(args[i]); i += 1
    return out
ko_files, oe_files = grab('--ko'), grab('--oe')
NSENS = int(grab('--nsens')[0]) if grab('--nsens') else 200
W = dict(M=0.30, C=0.30, D=0.25, T=0.15)
CT_W = {'Fibroblast': 1.0, 'Macrophage': 1.0, 'Monocyte': 0.9}   # 'Monocyte' = scarce, neutrophil-like supporting arm
pct = lambda s: s.rank(pct=True)

# ---------------------------------------------------------------- literature evidence
lit = pd.read_csv(f'{res}/literature_evidence.csv')
if os.path.exists(f'{res}/literature_evidence_2.csv'):
    l2 = pd.read_csv(f'{res}/literature_evidence_2.csv')
    lit = pd.concat([l2, lit[~lit.gene.isin(l2.gene)]])          # re-checked rows replace earlier ones
lit = lit.drop_duplicates('gene').set_index('gene'); lit['note'] = lit.note.fillna(''); lit['detail'] = lit.detail.fillna('')
def lit_score(g):
    if g not in lit.index: return 0.25
    r = lit.loc[g]; ev = str(r.evidence_type); both = 'also_clinical' in r.note
    base = {('driver', 'genetic'): 0.90, ('driver', 'clinical'): 0.95, ('driver', 'experimental'): 0.70,
            ('unclear', 'genetic'): 0.70, ('unclear', 'clinical'): 0.75, ('unclear', 'experimental'): 0.55,
            ('response', 'genetic'): 0.5, ('response', 'clinical'): 0.5, ('response', 'experimental'): 0.3}.get((r.role, ev))
    if base is None: base = {'driver': 0.5, 'unclear': 0.25, 'response': 0.0}.get(r.role, 0.25)
    if both: base = 1.0
    return base * (0.85 if r.confidence == 'low' else 1.0)
PROTECT = set('IL10 IL10RA IL10RB TNFAIP3 PTGER4 HCAR2 GPBAR1 VDR NCF1 NCF2 NCF4 CYBB CYBA NOD2 ATG16L1 IRGM XIAP PTPN2 FOXP3 CTLA4 CSF2 TTC7A IKBKG HNF4A FUT2 LACC1 IL2RA'.split())
CONTEXT = set('TGFB1 STAT3 IL27 NLRP3 RIPK1 PTPN22 MST1 GPR35 IL22 CASP1'.split())
for g, d in lit.detail.items():
    if d.startswith('PROTECTIVE:'): PROTECT.add(g)
    elif d.startswith('CONTEXT:'): CONTEXT.add(g)
modality = lambda g: 'restore / agonise (protective gene)' if g in PROTECT else 'context-dependent' if g in CONTEXT else 'inhibit'
EVID = lambda g: str(lit.evidence_type.get(g, 'not assessed')) if g in lit.index else 'not assessed'
STRONG = lambda g: g in lit.index and lit.evidence_type[g] in ('genetic', 'clinical') and lit.role[g] != 'response'

# ---------------------------------------------------------------- data pillar inputs
comp = pd.read_csv(f'{res}/components.csv')
c = comp[comp.eligible & comp.stat_inflamed.notna() & (comp.det_frac >= 0.005)].copy()
if 'core_essential' in c.columns: c = c[~c.core_essential.fillna(False).astype(bool)]
c['de_pct'] = c.groupby('cell_type').stat_inflamed.transform(pct)
c['spec_pct'] = c.groupby('cell_type').specificity_log2.transform(pct)
c['uninfl_pct'] = c.groupby('cell_type').stat_uninflamed.transform(pct).fillna(0.5)
L = pd.read_csv(f'{res}/lr_gene_scores.csv'); c = c.merge(L, on=['cell_type', 'gene'], how='left'); c['lr'] = c.lr_score.fillna(0); c['lr_best_pair'] = c.lr_best_pair.fillna('')
R = pd.concat([pd.read_csv(f'{res}/replication_{ct}.csv') for ct in CT_W])[['cell_type', 'gene', 'repl_stat', 'replicated_up', 'trend_rho']]
c = c.merge(R, on=['cell_type', 'gene'], how='left'); c['replicated_up'] = c.replicated_up.fillna(False).astype(bool)
c['robust'] = 0.6 * c.groupby('cell_type').repl_stat.transform(pct).fillna(0.3) + 0.4 * c.groupby('cell_type').trend_rho.transform(pct).fillna(0.3)
c['D'] = 0.35 * c.de_pct + 0.20 * c.robust + 0.30 * c.spec_pct + 0.15 * c.lr

# ---------------------------------------------------------------- model pillar
def load_scores(files, zcols):
    x = pd.concat([pd.read_csv(f).assign(model=os.path.basename(f)) for f in files]); x['kind'] = x.kind.fillna('null'); x = x[x.kind == 'candidate'].copy()
    x['z'] = sum(w * x[k].clip(-6, 6) for k, w in zcols.items())
    return x
ko = load_scores(ko_files, {'proj_expr_z': 0.7, 'shift_expr_z': 0.3})
n_models = ko.model.nunique()
g = ko.groupby(['cell_type', 'gene']).agg(ko_z=('z', 'mean'), ko_models_pos=('z', lambda z: int((z > 1).sum())), ko_z_min=('z', 'min'), identity_kept=('identity_kept', 'min'), n_ko_cells=('n_cells', 'first')).reset_index()
if n_models > 1: g['ko_z'] = np.where(g.ko_models_pos >= 2, g.ko_z, 0.5 * g.ko_z + 0.5 * np.minimum(g.ko_z_min, g.ko_z))   # shrink where models disagree
g['ko_pct'] = g.groupby('cell_type').ko_z.transform(pct)
c = c.merge(g, on=['cell_type', 'gene'], how='left'); c['screened'] = c.ko_pct.notna()
mod = c[c.screened].groupby(['cell_type', 'mechanism']).ko_z.apply(lambda z: z.nlargest(max(3, len(z) // 4)).mean()).rename('module_z').reset_index()
mod['module'] = mod.groupby('cell_type').module_z.transform(lambda z: (z - z.min()) / (z.max() - z.min()))
c = c.merge(mod[['cell_type', 'mechanism', 'module']], on=['cell_type', 'mechanism'], how='left'); c['module'] = c.module.fillna(0)
c['ko_use'] = c.ko_pct.fillna(0.25)
mm = c.cell_type == 'Monocyte'; c.loc[mm, 'ko_use'] = 0.5 + 0.5 * (c.loc[mm, 'ko_use'] - 0.5)
c['modality'] = c.gene.map(modality)
c.loc[c.modality != 'inhibit', 'ko_use'] = 0.5          # a knockout that "helps" is not the right test for a protective gene
have_oe = bool(oe_files)
if have_oe:
    oe = load_scores(oe_files, {'proj_z': 1.0}); h = oe.groupby(['cell_type', 'gene']).agg(oe_z=('z', 'mean')).reset_index(); h['oe_pct'] = h.groupby('cell_type').oe_z.transform(pct)
    c = c.merge(h, on=['cell_type', 'gene'], how='left')
    prot = c.modality == 'restore / agonise (protective gene)'
    c['oe_use'] = np.where(prot, 1 - c.oe_pct, c.oe_pct)      # raising a driver should push healthy cells toward disease; a protective gene should not
    c['M'] = np.where(c.oe_use.notna(), 0.50 * c.ko_use + 0.35 * c.oe_use.fillna(0) + 0.15 * c.module, 0.85 * c.ko_use + 0.15 * c.module)
else:
    c['oe_z'] = np.nan; c['M'] = 0.85 * c.ko_use + 0.15 * c.module

# ---------------------------------------------------------------- causal + tractability pillars, score
c['lit'] = c.gene.map(lit_score); c['C'] = 0.7 * c.lit + 0.3 * c.uninfl_pct; c['T'] = c.drug_weight
ann = pd.read_csv(f'{res}/gene_annotation.csv', index_col=0)
# established targets with genetic/clinical evidence that are not measurable in the focus cells: evidence-only rows (no data, no model)
have = set(c.gene)
ev_only = [g for g in lit.index if STRONG(g) and g not in have and g in ann.index and bool(ann.eligible[g])]
E = pd.DataFrame({'gene': ev_only, 'cell_type': 'none (evidence only)', 'D': 0.0, 'M': 0.0, 'screened': False, 'replicated_up': False, 'lr': 0.0, 'lr_best_pair': ''})
E['lit'] = E.gene.map(lit_score); E['C'] = 0.7 * E.lit; E['T'] = E.gene.map(ann.drug_weight); E['mechanism'] = E.gene.map(ann.mechanism); E['drug_class'] = E.gene.map(ann.drug_class)
E['ensembl'] = E.gene.map(ann.ensembl); E['gene_name'] = E.gene.map(ann.gene_name); E['modality'] = E.gene.map(modality); E['hallmarks'] = E.gene.map(ann.hallmarks) if 'hallmarks' in ann.columns else ''
c = pd.concat([c, E], ignore_index=True)
c['evidence'] = c.gene.map(EVID); c['lit_role'] = c.gene.map(lambda g: lit.role.get(g, 'not assessed')); c['lit_detail'] = c.gene.map(lambda g: lit.detail.get(g, ''))
c['lit_confidence'] = c.gene.map(lambda g: lit.confidence.get(g, '')); c['lit_source'] = c.gene.map(lambda g: lit.source.get(g, '')); c['strong'] = c.gene.map(STRONG)

# IBD-biology modules used for coverage quotas and reporting
BIO = {
 'TNF axis': 'TNF TNFRSF1A TNFRSF1B TNFAIP3 TNFSF15 TNFRSF25',
 'IL-23 / IL-12 axis': 'IL23A IL12B IL23R IL12RB1 IL12RB2 JAK2 TYK2 STAT3 STAT4 RORC IL21 IL22 CCR6',
 'JAK-STAT / IL-6 family': 'JAK1 JAK2 JAK3 TYK2 STAT1 STAT3 IL6 IL6R IL6ST OSM OSMR SOCS1 SOCS3 IL2RG IL7R IL7',
 'IL-1 / inflammasome': 'IL1B IL1A IL1R1 IL1R2 IL1RN IL18 IL18R1 IL18RAP NLRP3 CASP1 PYCARD IL1RL1 IL1RL2',
 'Bacterial sensing / autophagy': 'NOD2 RIPK2 ATG16L1 IRGM LRRK2 CARD9 XIAP LACC1 TLR2 TLR4 MYD88 IRF5 TREM1',
 'IL-10 / regulatory': 'IL10 IL10RA IL10RB IL2RA FOXP3 CTLA4 IL27 CD274 PTPN2 PTPN22',
 'Leukocyte trafficking': 'ITGA4 ITGB7 MADCAM1 ICAM1 VCAM1 S1PR1 S1PR4 SPHK1 CCR2 CCL2 CCR9 CXCR2 CXCR1 CXCL8 CXCL1 CCL20 SELL ITGAL ITGB2 GPR183',
 'Fibrosis / stromal remodelling': 'TGFB1 SMAD3 SMAD7 IL11 IL13RA2 MMP1 MMP3 MMP9 TIMP1 PDPN FAP THY1 PDGFRA PDGFRB INHBA PLAU PLAUR CDH11 TWIST1 ITGAV',
 'ROS / NADPH oxidase': 'CYBB NCF1 NCF2 NCF4 CYBA NOS2 DUOX2',
 'Lipid mediators / PDE4': 'PTGS2 PTGES PTGER4 PTGS1 PDE4B PDE4A PDE4D ALOX5 PLA2G7 HCAR2 GPBAR1',
 'Co-stimulation / Fc receptors': 'CD40 CD80 CD86 ICOSLG TNFSF13B FCGR2A FCGR3A FCGR1A CD226 TNFSF8 TNFRSF9',
 'NF-kB signalling': 'NFKB1 RELA REL IKBKG NFKBIA MAP3K8 TRAF3IP2 IKBKE TNIP1 RIPK1',
}
BIO = {k: set(v.split()) for k, v in BIO.items()}
bio_of = lambda g: [k for k, v in BIO.items() if g in v]
CAP = {'Cytokine / chemokine signalling': 22, 'Innate immune sensing / inflammasome': 18, 'JAK-STAT signalling': 16, 'Fibrosis / ECM remodelling': 14,
       'Interferon / antigen presentation': 8, 'Metabolism / hypoxia / oxidative stress': 10, 'Growth factor / RTK / other signalling': 10,
       'NF-kB / MAPK signalling': 10, 'Leukocyte trafficking / adhesion': 10, 'Cell death / stress / autophagy': 8, 'Other': 8}
FAMILY_CAP, NOVEL_CAP, NOVEL_MIN, QUOTA = 4, 15, 10, 3
generic = ('domain containing', 'CD molecules', 'Receptor ligands', 'Endogenous ligands', 'MicroRNA protein coding host genes', 'Interleukins')
def family(g):
    gs = [x for x in str(ann.gene_group.get(g, '')).split('|') if x and x != 'nan' and not any(k in x for k in generic)]
    return gs[0] if gs else None
FAM = {g: family(g) for g in c.gene.unique()}

def rank(w, verbose=False):
    x = c.copy()
    x['score_ct'] = (w['M'] * x.M + w['C'] * x.C + w['D'] * x.D + w['T'] * x['T']) * x.cell_type.map(CT_W).fillna(1.0)
    best = x.sort_values('score_ct', ascending=False).groupby('gene').head(1).set_index('gene')
    agg = x.groupby('gene').score_ct.agg(['max', 'mean'])
    best['score'] = 0.85 * agg['max'] + 0.15 * agg['mean']
    t = best.sort_values('score', ascending=False)
    ev = t.evidence.isin(['genetic', 'clinical', 'experimental'])
    down = (t.stat_inflamed < -2) & (t.padj_inflamed < 0.05)
    # gates
    model_ok = (t.ko_z >= 1.0) & t.replicated_up & (t['T'] >= 0.5) & (t.lit_role != 'response')   # novel genes: model + replicated data + druggable
    fib_ok = (t.cell_type != 'Fibroblast') | t.strong | t.replicated_up | (t.ko_z >= 1)
    elig = (ev | model_ok) & fib_ok & ~(down & ~t.strong & (t.modality == 'inhibit'))
    t = t[elig]; novel = ~t.evidence.isin(['genetic', 'clinical', 'experimental'])
    picked, counts, fam, nnov = [], {}, {}, 0
    def ok(gname, r, relax=False):
        m = r.mechanism; f = FAM.get(gname); s = bool(r.strong)
        if not relax and counts.get(m, 0) >= CAP.get(m, 10) + (6 if s else 0): return False
        if not relax and f and fam.get(f, 0) >= FAMILY_CAP and not s: return False
        return True
    def take(gname, r):
        picked.append(gname); counts[r.mechanism] = counts.get(r.mechanism, 0) + 1
        f = FAM.get(gname)
        if f: fam[f] = fam.get(f, 0) + 1
    for gname, r in t.iterrows():
        if len(picked) >= 100: break
        if novel[gname]:
            if nnov >= NOVEL_CAP: continue
        if not ok(gname, r): continue
        take(gname, r); nnov += int(novel[gname])
    # reserve NOVEL_MIN places for genes with no literature evidence but model + replicated data + druggable support:
    # these are the method's own predictions; they replace the weakest picks that have only experimental/unclear evidence
    nov_c = [gname for gname in t.index if novel[gname] and gname not in picked]
    while sum(novel[p] for p in picked) < NOVEL_MIN and nov_c:
        add = nov_c.pop(0)
        if FAM.get(add) and sum(FAM.get(p) == FAM.get(add) for p in picked) >= FAMILY_CAP: continue
        weak = [p for p in reversed(picked) if not novel[p] and not t.strong[p]]
        if not weak: break
        picked.remove(weak[0]); picked.append(add)
    # coverage quotas: each IBD-biology module should have at least QUOTA genes when eligible candidates exist
    for k, members in BIO.items():
        inn = [p for p in picked if p in members]
        cand = [gname for gname in t.index if gname in members and gname not in picked and t.evidence[gname] in ('genetic', 'clinical', 'experimental')]
        while len(inn) < QUOTA and cand:
            add = cand.pop(0)
            # replace the lowest-ranked pick that is not itself needed for a quota and has no strong evidence
            for drop in reversed(picked):
                if not t.strong[drop] and not novel[drop] and all(sum(p in BIO[b] for p in picked) > QUOTA for b in bio_of(drop)):
                    picked.remove(drop); break
            else: break
            picked.append(add); inn.append(add)
    top = t.loc[sorted(picked, key=lambda p: -t.score[p])].copy(); top['rank'] = np.arange(1, len(top) + 1)
    return top, t

top, t = rank(W, True)
# ---------------------------------------------------------------- weight sensitivity
rng = np.random.default_rng(1); keys = list(W); inc = pd.Series(0, index=top.index); overlaps = []
for _ in range(NSENS):
    w = dict(zip(keys, rng.dirichlet(np.array([W[k] for k in keys]) * 25)))
    s, _t = rank(w); overlaps.append(len(set(s.index) & set(top.index))); inc = inc.add(pd.Series(1, index=[i for i in s.index if i in inc.index]), fill_value=0)
top['stability'] = (inc / max(NSENS, 1)).reindex(top.index).round(2).values if NSENS else np.nan

# ---------------------------------------------------------------- outputs
for ct, k in [('Fibroblast', 'fibroblast'), ('Macrophage', 'macrophage')]:
    x = comp[comp.cell_type == ct].set_index('gene')
    top[f'specificity_{k}_log2'] = x.specificity_log2.reindex(top.index).round(2).values; top[f'pct_cells_{k}'] = (100 * x.det_frac.reindex(top.index)).round(1).values
top['specific_to'] = np.select([(top.specificity_fibroblast_log2 >= 1) & (top.specificity_macrophage_log2 >= 1), top.specificity_fibroblast_log2 >= 1, top.specificity_macrophage_log2 >= 1], ['both', 'fibroblast', 'macrophage'], 'neither (broad)')
top['ibd_biology'] = [';'.join(bio_of(g)) for g in top.index]
top['basis'] = np.where(top.cell_type == 'none (evidence only)', 'literature evidence only (not measurable in focus cells)', np.where(top.evidence.isin(['genetic', 'clinical', 'experimental']), 'evidence + data/model', 'novel: model + data support'))
cols = ['rank', 'ensembl', 'cell_type', 'score', 'basis', 'modality', 'M', 'C', 'D', 'T', 'stability', 'evidence', 'lit_role', 'lit_confidence', 'lit_detail', 'lit_source', 'ibd_biology', 'mechanism', 'drug_class',
        'log2FoldChange_inflamed', 'padj_inflamed', 'replicated_up', 'trend_rho', 'ko_z', 'ko_models_pos', 'n_ko_cells', 'identity_kept', 'oe_z', 'screened', 'lr_best_pair',
        'specific_to', 'specificity_fibroblast_log2', 'pct_cells_fibroblast', 'specificity_macrophage_log2', 'pct_cells_macrophage', 'gene_name']
out = top.reset_index()[['gene'] + [k for k in cols if k in top.columns]]
num = out.select_dtypes('number').columns; out[num] = out[num].round(3)
out.to_csv(f'{res}/top100_{tag}_detailed.csv', index=False); out[['rank', 'gene']].to_csv(f'{res}/top100_{tag}.csv', index=False)
t.reset_index().assign(rank_raw=np.arange(1, len(t) + 1)).to_csv(f'{res}/all_ranked_{tag}.csv', index=False)
print(f'models in knockout pillar: {n_models}; overexpression: {have_oe}; candidates after gates: {len(t)}; top list size: {len(top)}')
print('basis:', top.basis.value_counts().to_dict())
print('evidence:', top.evidence.value_counts().to_dict(), '| roles:', top.lit_role.value_counts().to_dict())
print('modality:', top.modality.value_counts().to_dict())
print('best cell type:', top.cell_type.value_counts().to_dict(), '| specificity:', top.specific_to.value_counts().to_dict())
print('mechanism mix:', top.mechanism.value_counts().to_dict())
print('IBD-biology coverage:', {k: sum(g in v for g in top.index) for k, v in BIO.items()})
if 'hallmarks' in top.columns:
    hm = top.hallmarks.fillna('').astype(str).str.split(';').explode(); hm = hm[(hm != '') & (hm != 'nan')].value_counts(); print('hallmark coverage (>=4):', {k: int(v) for k, v in hm.items() if v >= 4})
print('replicated in both cohorts:', int(top.replicated_up.sum()), '| in an active ligand-receptor pair:', int((top.lr > 0).sum()), '| knockout z>1:', int((top.ko_z > 1).sum()))
for lo, hi in [(1, 10), (11, 25), (26, 50), (51, 100)]:
    e = top[(top['rank'] >= lo) & (top['rank'] <= hi)].evidence
    print(f'  ranks {lo}-{hi}: genetic/clinical {int(e.isin(["genetic", "clinical"]).sum())}, experimental {int((e == "experimental").sum())}, none {int((~e.isin(["genetic", "clinical", "experimental"])).sum())}')
if NSENS: print(f'weight sensitivity ({NSENS} random re-weightings): median overlap with this top 100 = {int(np.median(overlaps))}, min {min(overlaps)}; genes kept in >=90% of runs: {int((top.stability >= 0.9).sum())}')
print('TOP 100:', ', '.join(top.index))
b = comp[comp.cell_type.isin(['Fibroblast', 'Macrophage'])].groupby('gene').stat_inflamed.max().sort_values(ascending=False)
print('overlap with pure-DE top 100:', len(set(b.index[:100]) & set(top.index)))
known = 'TNF IL23A IL12B JAK1 JAK2 TYK2 OSM OSMR TNFSF15 IL1B IL6 IL6ST ITGA4 ITGB7 S1PR1 PDE4B RIPK2 NOD2 STAT3 TNFRSF1A IL1R1 TREM1 IL10 IL10RA IL23R ATG16L1 CARD9 LRRK2 PTPN22 SMAD7 SMAD3 NFKB1 CYBB CCL2 MMP3 IL11 IL13RA2 NLRP3 IL1A'.split()
rk = pd.Series(np.arange(1, len(t) + 1), index=t.index)
print('SANITY final/raw:', ', '.join(f'{k}:{int(top["rank"][k]) if k in top.index else "-"}/{int(rk[k]) if k in rk.index else "n.a."}' for k in known))
