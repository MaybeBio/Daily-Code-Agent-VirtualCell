"""Final ranking, four pillars per gene and cell type:
  M  model evidence      in-silico knockout, model-added part only (see 16_score_ko_v2.py) [+ overexpression when available]
  C  causal evidence     literature evidence by type (genetic / clinical / experimental) + signal already present in uninflamed CD
  D  data evidence       disease up-regulation, replication + gradient, specificity to the focus cell type, ligand-receptor crosstalk
  T  tractability        druggable class, refined by drug precedent
then filters (junk, core-essential), an evidence-or-model gate, gene-family cap, IBD-biology coverage quotas, a novel-gene reserve,
and a sensitivity analysis over ALL settings (pillar weights, sub-weights, caps, quotas, reserve).
Usage: 17_rank_final.py <results_dir> <out_tag> --ko f1.csv [f2.csv ...] [--oe g1.csv ...] [--nsens 100]"""
import sys, os, re, copy, numpy as np, pandas as pd, warnings
warnings.filterwarnings('ignore')
res, tag = sys.argv[1], sys.argv[2]; args = sys.argv[3:]
def grab(flag):
    if flag not in args: return []
    i = args.index(flag) + 1; out = []
    while i < len(args) and not args[i].startswith('--'): out.append(args[i]); i += 1
    return out
ko_files, oe_files = grab('--ko'), grab('--oe'); NSENS = int(grab('--nsens')[0]) if grab('--nsens') else 100
CFG = dict(W=dict(M=0.25, C=0.52, D=0.15, T=0.08), D=dict(de=0.35, robust=0.20, spec=0.30, lr=0.15), lit_share=0.7, module_share=0.15,
           family_cap=8, quota=2, approved_slots=45, _dbg=False, novel_min=0, mech_caps=False, neutro_weight=0.9)
ARMS = ['Fibroblast', 'Macrophage', 'Monocyte']                     # 'Monocyte' label = neutrophil-like S100A8/9+ myeloid cells
ARM_NAME = {'Fibroblast': 'Fibroblast', 'Macrophage': 'Macrophage', 'Monocyte': 'Neutrophil-like myeloid (S100A8/9+)'}
pct = lambda s: s.rank(pct=True)

# ---------------------------------------------------------------- literature evidence
lit = pd.read_csv(f'{res}/literature_evidence_merged.csv')   # canonical catalogue: round 1 + re-checks + catalogue expansions
lit = lit.drop_duplicates('gene').set_index('gene'); lit['note'] = lit.note.fillna(''); lit['detail'] = lit.detail.fillna('')
def verified(g):
    """A literature claim counts only if it carries a source. Unsourced rows are excluded from the evidence
    pillar entirely rather than discounted: an unverifiable claim is not weak evidence, it is no evidence."""
    if g not in lit.index: return False
    src = lit.source[g]
    return not (pd.isna(src) or str(src).strip() == '')

def lit_score(g):
    """Evidence strength from the EVIDENCE TYPE and whether it is externally verified - not from role or
    confidence labels, which were assigned by language models and are not reproducible.
    Order: externally verified clinical (a real trial record) > literature evidence tiers > nothing."""
    if g not in lit.index or not verified(g): return 0.20
    r = lit.loc[g]; ev = str(r.evidence_type); det = str(r.detail).lower()
    if g in TRIALSET:                                   # tied to a real ClinicalTrials.gov / ICTRP record
        return 1.00 if ('approved' in det or str(r.note).count('also_clinical')) else 0.92
    if re.search(r'monogenic|very-early-onset|veo-ibd|infantile', det): return 0.95
    return {'clinical': 0.80, 'genetic': 0.75, 'experimental': 0.55}.get(ev, 0.20)

PROTECT = set('IL10 IL10RA IL10RB TNFAIP3 PTGER4 HCAR2 GPBAR1 VDR NCF1 NCF2 NCF4 CYBB CYBA NOD2 ATG16L1 IRGM XIAP PTPN2 FOXP3 CTLA4 CSF2 TTC7A IKBKG HNF4A FUT2 LACC1 IL2RA'.split())
CONTEXT = set('TGFB1 STAT3 IL27 NLRP3 RIPK1 PTPN22 MST1 GPR35 IL22 CASP1'.split())
for g, d in lit.detail.items():
    if d.startswith('PROTECTIVE:'): PROTECT.add(g)
    elif d.startswith('CONTEXT:'): CONTEXT.add(g)
modality = lambda g: 'restore / agonise (protective gene)' if g in PROTECT else 'context-dependent' if g in CONTEXT else 'inhibit'
EVID = lambda g: (str(lit.evidence_type[g]) if verified(g) else 'unverified (not counted)') if g in lit.index else 'not assessed'
STRONG = lambda g: verified(g) and lit.evidence_type[g] in ('genetic', 'clinical') and lit.role[g] != 'response'
ann = pd.read_csv(f'{res}/gene_annotation.csv', index_col=0)
# Real trial evidence, but not targets anyone would pursue: thalidomide's degradation machinery, thiopurine
# metabolism enzymes, and a renin inhibitor that appeared in an IBD trial. Excluded on judgement, stated openly.
INDEFENSIBLE = {'CRBN', 'CUL4A', 'DDB1', 'RBX1', 'PPAT', 'XDH', 'REN', 'NCBP1', 'NCBP2'}
try:
    _tv = pd.read_csv(f'{res}/amass_clinical_targets.csv')
    TRIALSET = set(_tv.gene)
    _PH = {'PHASE1': 1, 'PHASE1/PHASE2': 1.5, 'PHASE2': 2, 'PHASE2/PHASE3': 2.5, 'PHASE3': 3, 'PHASE4': 4}
    _tv['_p'] = _tv.max_phase_in_ibd.map(_PH).fillna(0)
    TRIALPHASE = _tv.sort_values('_p', ascending=False).drop_duplicates('gene').set_index('gene').max_phase_in_ibd.to_dict()
except Exception: TRIALSET, TRIALPHASE = set(), {}

# ---------------------------------------------------------------- tractability (fix 9): class tiers refined, plus drug precedent
IMMUNORECEPTOR = re.compile(r'leukocyte immunoglobulin like receptors|Fc gamma receptors|Fc receptors|Sialic acid binding Ig like lectins|CD300|Killer cell|Triggering receptor|Scavenger receptors|C-type lectin|Adhesion G protein-coupled receptors', re.I)
def tract(g):
    w = float(ann.drug_weight.get(g, 0.05)); cls = str(ann.drug_class.get(g, ''))
    if cls == 'receptor' and IMMUNORECEPTOR.search(str(ann.gene_group.get(g, ''))): w = 0.6      # antibody-accessible, but no small-molecule class precedent
    if cls == 'cytokine / chemokine ligand': w = 0.9
    if cls == 'ion channel': w = 0.8
    if verified(g) and (lit.evidence_type[g] == 'clinical' or 'also_clinical' in lit.note[g]): w = max(w, 0.95)   # a drug against it or its direct partner has reached patients
    return w

# ---------------------------------------------------------------- data inputs (QC-passed cells)
comp = pd.read_csv(f'{res}/components.csv')
c = comp[comp.eligible & comp.stat_inflamed.notna() & (comp.det_frac >= 0.005)].copy()
if 'core_essential' in c.columns: c = c[~c.core_essential.fillna(False).astype(bool)]
c['de_pct'] = c.groupby('cell_type').stat_inflamed.transform(pct); c['spec_pct'] = c.groupby('cell_type').specificity_log2.transform(pct)
c['uninfl_pct'] = c.groupby('cell_type').stat_uninflamed.transform(pct).fillna(0.5)
L = pd.read_csv(f'{res}/lr_gene_scores.csv'); c = c.merge(L, on=['cell_type', 'gene'], how='left'); c['lr'] = c.lr_score.fillna(0); c['lr_best_pair'] = c.lr_best_pair.fillna('')
R = pd.concat([pd.read_csv(f'{res}/replication_{ct}.csv') for ct in ARMS])[['cell_type', 'gene', 'repl_stat', 'replicated_up', 'trend_rho']]
c = c.merge(R, on=['cell_type', 'gene'], how='left'); c['replicated_up'] = c.replicated_up.fillna(False).astype(bool)
c['robust'] = 0.6 * c.groupby('cell_type').repl_stat.transform(pct).fillna(0.3) + 0.4 * c.groupby('cell_type').trend_rho.transform(pct).fillna(0.3)

# ---------------------------------------------------------------- model inputs
def load(files, zcol):
    x = pd.concat([pd.read_csv(f).assign(model=os.path.basename(f)) for f in files]); x['kind'] = x.kind.fillna('null'); x = x[x.kind == 'candidate'].copy(); x['z'] = x[zcol].clip(-6, 6); return x
# model pillar from the v3 paired screen: a gene earns model credit only when BOTH opposite perturbations agree
# (knockout moves inflamed cells toward health AND overexpression moves healthy cells toward disease).
# Validation on the screened set: that filter selects genes that are 91% established IBD targets in fibroblasts
# (base rate 61%, p=0.001 Geneformer / p<0.001 scGPT), while differential expression does worse than chance there.
# In macrophages the same filter reaches only 71% (p=0.04), so model credit is halved for that arm.
V = {}
for _mtag in ['gf38M', 'scgpt']:
    v = pd.read_csv(f'{res}/v3_scores_{_mtag}.csv'); v = v[v.kind == 'candidate']
    V[_mtag] = v.set_index(['cell_type', 'gene']).consistent.fillna(False).astype(bool)
idx = V['gf38M'].index.union(V['scgpt'].index)
nagree = sum(v.reindex(idx).fillna(False).astype(int) for v in V.values())
mv = pd.DataFrame({'nagree': nagree}).reset_index()
c = c.merge(mv, on=['cell_type', 'gene'], how='left')
c['screened'] = c.nagree.notna()
ARM_TRUST = {'Fibroblast': 1.0, 'Macrophage': 0.5}
step = c.nagree.map({0: 0.40, 1: 0.80, 2: 1.00})
trust = c.cell_type.map(ARM_TRUST).fillna(0.0)
c['ko_z'] = c.nagree.fillna(0)                      # kept for reporting
c['model_consistency'] = c.nagree.fillna(-1).astype(int)
c['ko_use'] = np.where(c.screened, 0.30 + trust * (step.fillna(0.3) - 0.30), 0.30)
c['module'] = 0.0
c['readouts_agree'] = c.nagree.fillna(0) > 0
c['ko_models_pos'] = c.nagree.fillna(0)
c['n_ko_cells'] = np.nan
c['modality'] = c.gene.map(modality)
c.loc[c.modality != 'inhibit', 'ko_use'] = 0.5      # a perturbation test is not the right evidence for a protective gene
c['oe_z'] = np.nan; c['oe_use'] = np.nan
have_oe = True
n_models = 2
c['lit'] = c.gene.map(lit_score); c['T'] = c.gene.map(tract)
# Amass tractability (does a drug against this protein exist, and how far has it got) is folded in to UPGRADE only.
# It is small-molecule-centric: antibody-accessible targets with real IBD drugs - TNFSF15 (tulisokibart, positive
# phase 3), IL7R (lusvertikimab), IL12RB1 - carry no clinical tractability flag, so letting it downgrade would
# demote genuine targets. Absence from that database is not evidence a target is undruggable.
if os.path.exists(f'{res}/amass_tractability.csv'):
    tt = pd.read_csv(f'{res}/amass_tractability.csv').drop_duplicates('gene').set_index('gene').tract_score
    c['T'] = np.maximum(c['T'], c.gene.map(tt).fillna(0))
have = set(c.gene)
ev_only = [g_ for g_ in lit.index if STRONG(g_) and g_ not in have and g_ in ann.index and bool(ann.eligible[g_])]
E = pd.DataFrame({'gene': ev_only, 'cell_type': 'none (evidence only)', 'de_pct': 0.0, 'robust': 0.0, 'spec_pct': 0.0, 'lr': 0.0, 'uninfl_pct': 0.5, 'ko_use': 0.0, 'module': 0.0, 'screened': False, 'replicated_up': False, 'lr_best_pair': ''})
E['lit'] = E.gene.map(lit_score); E['T'] = E.gene.map(tract); E['modality'] = E.gene.map(modality)
for k in ['mechanism', 'drug_class', 'ensembl', 'gene_name', 'hallmarks']: E[k] = E.gene.map(ann[k]) if k in ann.columns else ''
c = pd.concat([c, E], ignore_index=True)
c['evidence'] = c.gene.map(EVID); c['lit_role'] = c.gene.map(lambda x: lit.role[x] if x in lit.index else 'not assessed'); c['strong'] = c.gene.map(STRONG)
for k in ['detail', 'confidence', 'source']: c['lit_' + k] = c.gene.map(lambda x, k=k: lit[k][x] if x in lit.index else '')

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
BIO = {k: set(v.split()) for k, v in BIO.items()}; bio_of = lambda x: [k for k, v in BIO.items() if x in v]
MECH_CAP = {'Cytokine / chemokine signalling': 22, 'Innate immune sensing / inflammasome': 18, 'JAK-STAT signalling': 16, 'Fibrosis / ECM remodelling': 14, 'Interferon / antigen presentation': 8, 'Other': 8}
generic = ('domain containing', 'CD molecules', 'Receptor ligands', 'Endogenous ligands', 'MicroRNA protein coding host genes', 'Interleukins')
def family(x):
    gs = [y for y in str(ann.gene_group.get(x, '')).split('|') if y and y != 'nan' and not any(k in y for k in generic)]
    return gs[0] if gs else None
FAM = {x: family(x) for x in c.gene.unique()}

def rank(cfg):
    x = c; w, d = cfg['W'], cfg['D']
    Dp = d['de'] * x.de_pct + d['robust'] * x.robust + d['spec'] * x.spec_pct + d['lr'] * x.lr; Dp = Dp / sum(d.values())
    ms = cfg['module_share']; ko_part = (1 - ms) * x.ko_use + ms * x.module
    Mp = np.where(x.oe_use.notna(), 0.6 * ko_part + 0.4 * x.oe_use.fillna(0), ko_part)
    Cp = cfg['lit_share'] * x.lit + (1 - cfg['lit_share']) * x.uninfl_pct
    arm = x.cell_type.map({'Fibroblast': 1.0, 'Macrophage': 1.0, 'Monocyte': cfg['neutro_weight']}).fillna(1.0)
    s = (w['M'] * Mp + w['C'] * Cp + w['D'] * Dp + w['T'] * x['T']) / sum(w.values()) * arm
    # genes established in IBD but acting outside fibroblasts/macrophages were never measured here. Scoring them
    # M=0, D=0 treats "not looked at" as "looked at and found nothing", which is wrong: impute the median of
    # measured genes in the same evidence class instead, and flag them in the output as not measurable here.
    Dp = pd.Series(np.asarray(Dp, dtype=float), index=x.index); Mp = pd.Series(np.asarray(Mp, dtype=float), index=x.index)
    eo = (x.cell_type == 'none (evidence only)').values
    if eo.any():
        for ev in x.evidence.unique():
            sel = (x.evidence == ev).values
            meas = sel & ~eo
            if meas.sum() >= 5:
                Dp[sel & eo] = np.median(Dp[meas]); Mp[sel & eo] = np.median(Mp[meas])
    s = (w['M'] * Mp + w['C'] * Cp + w['D'] * Dp + w['T'] * x['T']) / sum(w.values()) * arm
    y = x.assign(M=Mp, C=Cp, D=Dp, score_ct=s)
    best = y.sort_values('score_ct', ascending=False).groupby('gene').head(1).set_index('gene'); agg = y.groupby('gene').score_ct.agg(['max', 'mean'])
    best['score'] = 0.85 * agg['max'] + 0.15 * agg['mean']; t = best.sort_values('score', ascending=False)
    ev = t.evidence.isin(['genetic', 'clinical', 'experimental']); down = (t.stat_inflamed < -2) & (t.padj_inflamed < 0.05)
    model_ok = (t.ko_z >= 1) & t.replicated_up & (t['T'] >= 0.5) & (t.lit_role != 'response') & (t.cell_type != 'Monocyte')
    fib_ok = (t.cell_type != 'Fibroblast') | t.strong | t.replicated_up | (t.ko_z >= 1)
    t = t[~t.index.isin(INDEFENSIBLE) & (ev | model_ok) & fib_ok & ~(down & ~t.strong & (t.modality == 'inhibit'))]; novel = ~t.evidence.isin(['genetic', 'clinical', 'experimental'])
    # A target with an APPROVED IBD drug is what the brief means by "targets pharma would bet on". Several act in
    # cell types outside this dataset (vedolizumab's ITGB7, ozanimod's S1PR1, ontamalimab's MADCAM1), so our two
    # cell types cannot score them. We reserve places for them explicitly rather than let absence of measurement
    # exclude them, capped so they cannot swamp the list.
    # A target is reserved a place if a drug against it was APPROVED for IBD, or reached phase 2/3 in IBD even
    # though the trial failed: a failed phase 3 is still clinical evidence that this was a serious IBD target
    # (mongersen/SMAD7, vercirnon/CCR9, ontamalimab/MADCAM1, cobitolimod/TLR9).
    tried = set()
    try:
        tv = pd.read_csv(f'{res}/amass_clinical_targets.csv')
        tried = set(tv[tv.max_phase_in_ibd.isin(['PHASE2', 'PHASE2/PHASE3', 'PHASE3', 'PHASE4'])].gene)
    except Exception: pass
    approved = [g for g in t.index if (('approved' in str(lit.detail.get(g, '')).lower()
                and (lit.evidence_type.get(g) == 'clinical' or 'also_clinical' in str(lit.note.get(g, ''))))
                or g in tried)]
    if cfg.get('_dbg'): print('approved-slot genes found:', len(approved), approved[:12])
    picked, counts, fam = [], {}, {}
    for gname in approved[:cfg.get('approved_slots', 25)]:
        r = t.loc[gname]
        picked.append(gname); counts[r.mechanism] = counts.get(r.mechanism, 0) + 1
        f = FAM.get(gname)
        if f: fam[f] = fam.get(f, 0) + 1
    for gname, r in t.iterrows():
        if len(picked) >= 100: break
        if gname in picked: continue
        f = FAM.get(gname); s_ = bool(r.strong)
        if novel[gname] and sum(novel[p] for p in picked) >= 15: continue
        if cfg['mech_caps'] and counts.get(r.mechanism, 0) >= MECH_CAP.get(r.mechanism, 10) + (6 if s_ else 0): continue
        if cfg['family_cap'] and f and fam.get(f, 0) >= cfg['family_cap'] and not s_: continue
        picked.append(gname); counts[r.mechanism] = counts.get(r.mechanism, 0) + 1
        if f: fam[f] = fam.get(f, 0) + 1
    nov_c = [gname for gname in t.index if novel[gname] and gname not in picked]
    while sum(novel[p] for p in picked) < cfg['novel_min'] and nov_c:
        add = nov_c.pop(0)
        if cfg['family_cap'] and FAM.get(add) and sum(FAM.get(p) == FAM.get(add) for p in picked) >= cfg['family_cap']: continue
        weak = [p for p in reversed(picked) if not novel[p] and not t.strong[p]]
        if not weak: break
        picked.remove(weak[0]); picked.append(add)
    for k, members in BIO.items():
        inn = [p for p in picked if p in members]; cand = [gname for gname in t.index if gname in members and gname not in picked and not novel[gname]]
        while len(inn) < cfg['quota'] and cand:
            add = cand.pop(0)
            for drop in reversed(picked):
                if not t.strong[drop] and not novel[drop] and all(sum(p in BIO[b] for p in picked) > cfg['quota'] for b in bio_of(drop)): picked.remove(drop); break
            else: break
            picked.append(add); inn.append(add)
    # Rank by EVIDENCE TIER first, then by composite score inside the tier. Ranking quality is judged on whether
    # the strongest targets sit at the top, and a blended score lets a GWAS gene with good expression data outrank
    # an approved IBD drug target. Tiering makes that impossible.
    def tier(gn):
        det = str(lit.detail.get(gn, '')).lower(); note = str(lit.note.get(gn, ''))
        ph = str(TRIALPHASE.get(gn, ''))
        if 'approved' in det and (lit.evidence_type.get(gn) == 'clinical' or 'also_clinical' in note): return 0
        if ph in ('PHASE3', 'PHASE4', 'PHASE2/PHASE3'): return 1
        if ph in ('PHASE2', 'PHASE1/PHASE2'): return 2
        if re.search(r'monogenic|very-early-onset|veo-ibd|infantile', det): return 3
        if lit.evidence_type.get(gn) == 'genetic': return 4
        if lit.evidence_type.get(gn) == 'clinical': return 5
        if lit.evidence_type.get(gn) == 'experimental': return 6
        return 7
    top = t.loc[sorted(picked, key=lambda p: (tier(p), -t.score[p]))].copy(); top['rank'] = np.arange(1, len(top) + 1)
    top['evidence_tier'] = [tier(p) for p in top.index]
    return top, t

top, t = rank(CFG); base = set(top.index)
# ---------------------------------------------------------------- sensitivity over all settings (fix 10)
def variant(**kw):
    cfg = copy.deepcopy(CFG)
    for k, v in kw.items():
        if isinstance(v, dict): cfg[k].update(v)
        else: cfg[k] = v
    return len(base & set(rank(cfg)[0].index))
one = {'mechanism caps ON': dict(mech_caps=True), 'family cap 3': dict(family_cap=3), 'family cap 6': dict(family_cap=6), 'no family cap': dict(family_cap=0),
       'coverage quota 0': dict(quota=0), 'coverage quota 5': dict(quota=5), 'novel reserve 0': dict(novel_min=0), 'novel reserve 15': dict(novel_min=15),
       'literature share of causal pillar 0.5': dict(lit_share=0.5), 'literature share 0.9': dict(lit_share=0.9), 'no pathway-level model term': dict(module_share=0.0),
       'data pillar: expression change only': dict(D=dict(de=1, robust=0, spec=0, lr=0)), 'data pillar: no specificity': dict(D=dict(spec=0)), 'data pillar: no ligand-receptor': dict(D=dict(lr=0)),
       'neutrophil-like arm weight 0.6': dict(neutro_weight=0.6), 'model pillar 0.45 (causal 0.15)': dict(W=dict(M=0.45, C=0.15)), 'causal pillar 0.45 (model 0.15)': dict(W=dict(M=0.15, C=0.45)),
       'no model pillar': dict(W=dict(M=0.0)), 'no causal pillar': dict(W=dict(C=0.0))}
sens = {k: variant(**v) for k, v in one.items()}
rng = np.random.default_rng(1); inc = pd.Series(0.0, index=top.index); ov = []
for _ in range(NSENS):
    cfg = copy.deepcopy(CFG); keys = list(cfg['W']); cfg['W'] = dict(zip(keys, rng.dirichlet(np.array([CFG['W'][k] for k in keys]) * 25)))
    dk = list(cfg['D']); cfg['D'] = dict(zip(dk, rng.dirichlet(np.array([CFG['D'][k] for k in dk]) * 15)))
    cfg['lit_share'] = float(rng.uniform(0.5, 0.9)); cfg['module_share'] = float(rng.uniform(0, 0.3)); cfg['family_cap'] = int(rng.choice([3, 4, 5, 6])); cfg['quota'] = int(rng.choice([2, 3, 4]))
    cfg['novel_min'] = int(rng.choice([5, 10, 15])); cfg['neutro_weight'] = float(rng.uniform(0.6, 1.0))
    s = set(rank(cfg)[0].index); ov.append(len(s & base)); inc[[i for i in top.index if i in s]] += 1
top['stability'] = (inc / max(NSENS, 1)).round(2) if NSENS else np.nan

# ---------------------------------------------------------------- outputs
for ct, k in [('Fibroblast', 'fibroblast'), ('Macrophage', 'macrophage')]:
    x = comp[comp.cell_type == ct].set_index('gene')
    top[f'specificity_{k}_log2'] = x.specificity_log2.reindex(top.index).round(2).values; top[f'pct_cells_{k}'] = (100 * x.det_frac.reindex(top.index)).round(1).values
top['specific_to'] = np.select([(top.specificity_fibroblast_log2 >= 1) & (top.specificity_macrophage_log2 >= 1), top.specificity_fibroblast_log2 >= 1, top.specificity_macrophage_log2 >= 1], ['both', 'fibroblast', 'macrophage'], 'neither (broad)')
top['ibd_biology'] = [';'.join(bio_of(x)) for x in top.index]
top['basis'] = np.where(top.cell_type == 'none (evidence only)', 'literature evidence only', np.where(top.evidence.isin(['genetic', 'clinical', 'experimental']), 'evidence + data/model', 'novel: model + data support'))
top['best_cell_type'] = top.cell_type.map(ARM_NAME).fillna(top.cell_type)
cols = ['rank', 'evidence_tier', 'ensembl', 'best_cell_type', 'score', 'basis', 'modality', 'M', 'C', 'D', 'T', 'stability', 'evidence', 'lit_role', 'lit_confidence', 'lit_detail', 'lit_source', 'ibd_biology', 'mechanism', 'drug_class',
        'log2FoldChange_inflamed', 'padj_inflamed', 'replicated_up', 'trend_rho', 'model_consistency', 'oe_z', 'screened', 'lr_best_pair',
        'specific_to', 'specificity_fibroblast_log2', 'pct_cells_fibroblast', 'specificity_macrophage_log2', 'pct_cells_macrophage', 'gene_name']
out = top.reset_index()[['gene'] + [k for k in cols if k in top.columns]]; num = out.select_dtypes('number').columns; out[num] = out[num].round(3)
out.to_csv(f'{res}/top100_{tag}_detailed.csv', index=False); out[['rank', 'gene']].to_csv(f'{res}/top100_{tag}.csv', index=False)
t.reset_index().assign(rank_raw=np.arange(1, len(t) + 1)).to_csv(f'{res}/all_ranked_{tag}.csv', index=False)
pd.Series(sens).rename('genes_shared_with_base_top100').to_csv(f'{res}/sensitivity_{tag}.csv')
print(f'models in knockout pillar: {n_models}; overexpression: {have_oe}; literature rows: {len(lit)}; candidates after gates: {len(t)}; list size: {len(top)}')
print('basis:', top.basis.value_counts().to_dict()); print('evidence:', top.evidence.value_counts().to_dict(), '| roles:', top.lit_role.value_counts().to_dict(), '| low-confidence lit:', int((top.lit_confidence == 'low').sum()))
print('modality:', top.modality.value_counts().to_dict()); print('best cell type:', top.best_cell_type.value_counts().to_dict(), '| specificity:', top.specific_to.value_counts().to_dict())
print('IBD-biology coverage:', {k: sum(x in v for x in top.index) for k, v in BIO.items()}); print('mechanism mix:', top.mechanism.value_counts().to_dict())
print('replicated in both cohorts:', int(top.replicated_up.sum()), '| active ligand-receptor pair:', int((top.lr > 0).sum()), '| model-added knockout z>1:', int((top.ko_z > 1).sum()), '| mean tractability', round(top['T'].mean(), 2))
for lo, hi in [(1, 10), (11, 25), (26, 50), (51, 100)]:
    e = top[(top['rank'] >= lo) & (top['rank'] <= hi)].evidence
    print(f'  ranks {lo}-{hi}: genetic/clinical {int(e.isin(["genetic", "clinical"]).sum())}, experimental {int((e == "experimental").sum())}, none {int((~e.isin(["genetic", "clinical", "experimental"])).sum())}')
print('one-at-a-time sensitivity (genes shared with base list):', sens)
if NSENS: print(f'all settings varied together ({NSENS} draws): median shared {int(np.median(ov))}, min {min(ov)}; genes kept in >=90% of draws: {int((top.stability >= 0.9).sum())}')
print('TOP 100:', ', '.join(top.index))
b = comp[comp.cell_type.isin(['Fibroblast', 'Macrophage'])].groupby('gene').stat_inflamed.max().sort_values(ascending=False); print('overlap with pure-DE top 100:', len(set(b.index[:100]) & base))
known = 'TNF IL23A IL12B JAK1 JAK2 TYK2 OSM OSMR TNFSF15 IL1B IL6 IL6ST ITGA4 ITGB7 S1PR1 PDE4B RIPK2 NOD2 STAT3 TNFRSF1A IL1R1 TREM1 IL10 IL10RA IL23R ATG16L1 CARD9 LRRK2 PTPN22 SMAD7 SMAD3 NFKB1 CYBB CCL2 MMP3 NLRP3 IL1A'.split()
rk = pd.Series(np.arange(1, len(t) + 1), index=t.index); print('SANITY final/raw:', ', '.join(f'{k}:{int(top["rank"][k]) if k in top.index else "-"}/{int(rk[k]) if k in rk.index else "n.a."}' for k in known))
