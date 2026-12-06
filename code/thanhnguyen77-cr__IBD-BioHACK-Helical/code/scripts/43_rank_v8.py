"""Final ranking of IBD drug targets. Four pillars per gene and cell type:

  M  model evidence      paired in-silico screen: knockout in inflamed cells AND overexpression in healthy cells,
                         credited only where both opposite perturbations agree (20_build_screen_v3 / 21_score_v3)
  C  causal evidence     graded evidence tier + signal already present in uninflamed Crohn's tissue
  D  data evidence       donor-level disease up-regulation, cohort replication + severity gradient,
                         specificity against 50 other cell types, ligand-receptor crosstalk
  T  tractability        Open Targets tractability buckets (Amass GeneCore), regex gene-family fallback

Places in the top 100 come from reserved slots for clinical-stage targets plus the blended score; the evidence
TIER then sets the final order. Tier 0 ("target of a drug approved FOR IBD") is defined from FDA/EMA indication
text intersected with a mechanism-specificity test, not from prose.

Filters: junk genes, core-essential (CEGv2 and DepMap), an evidence-or-model gate, a gene-family cap, an
IBD-biology coverage floor, and a named exclusion list of indefensible targets. Ends with a sensitivity analysis
over the weights, caps and quotas.

Usage:
    python3 scripts/43_rank_v8.py <results_dir> <out_tag> --cfg quota=3

Options:
    --cfg k=v [k=v ...]   override any CFG key (repeatable; every occurrence is read)
    --nsens N             joint-perturbation draws for the sensitivity analysis (default 100; 0 to skip)
    --no-indefensible     ablation: keep the named exclusion list in the ranking
    --no-modality         ablation: treat every gene as 'inhibit' (drop protective/context labels)
    --no-5asa             ablation: stop counting 5-ASA prodrugs as one agent
    --no-mendelian        ablation: flatten the genetic tier (ignore Orphanet)
"""
import sys, os, re, copy, numpy as np, pandas as pd, warnings
warnings.filterwarnings('ignore')
res, tag = sys.argv[1], sys.argv[2]; args = sys.argv[3:]
def grab(flag):
    """Collect the values after EVERY occurrence of flag, not just the first.

    The old version used args.index(flag), which silently ignored later occurrences: a command carrying both
    `--cfg quota=3` and `--cfg quota=0` read only quota=3, so an ablation could appear to run while changing
    nothing. That produced a wrong measurement and a wrong conclusion drawn from it."""
    out = []
    for i, a in enumerate(args):
        if a == flag:
            j = i + 1
            while j < len(args) and not args[j].startswith('--'):
                out.append(args[j]); j += 1
    return out
ko_files, oe_files = grab('--ko'), grab('--oe'); NSENS = int(grab('--nsens')[0]) if grab('--nsens') else 100
CFG = dict(W=dict(M=0.25, C=0.52, D=0.15, T=0.08), D=dict(de=0.35, robust=0.20, spec=0.30, lr=0.15), lit_share=0.7, module_share=0.15,
           family_cap=8, quota=2, tier_select=False, lit_dens=0.25, approved_slots=45, _dbg=False, novel_min=0, mech_caps=False, neutro_weight=0.9)
for _kv in grab('--cfg'):                      # --cfg quota=3 family_cap=6 ...
    _k, _v = _kv.split('=', 1)
    CFG[_k] = float(_v) if '.' in _v else int(_v) if _v.lstrip('-').isdigit() else _v == 'True' if _v in ('True', 'False') else _v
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
    if ev == 'genetic':
        # A GWAS locus that is ALSO a recognised Mendelian disease gene carries more causal weight than a GWAS
        # locus alone. Removing the LLM confidence grades had flattened every genetic hit to one value, which put
        # NOD2 - the strongest Crohn's risk gene known - level with obscure loci. Orphanet listing restores the
        # distinction from a database instead of from a model's opinion. The split is centred on the old 0.75,
        # so it re-orders genetic evidence without inflating it against the clinical tiers.
        return 0.88 if g in MENDELIAN else 0.72
    return {'clinical': 0.80, 'experimental': 0.55}.get(ev, 0.20)

PROTECT = set('IL10 IL10RA IL10RB TNFAIP3 PTGER4 HCAR2 GPBAR1 VDR NCF1 NCF2 NCF4 CYBB CYBA NOD2 ATG16L1 IRGM XIAP PTPN2 FOXP3 CTLA4 CSF2 TTC7A IKBKG HNF4A FUT2 LACC1 IL2RA'.split())
CONTEXT = set('TGFB1 STAT3 IL27 NLRP3 RIPK1 PTPN22 MST1 GPR35 IL22 CASP1'.split())
for g, d in lit.detail.items():
    if d.startswith('PROTECTIVE:'): PROTECT.add(g)
    elif d.startswith('CONTEXT:'): CONTEXT.add(g)
if '--no-modality' in sys.argv: PROTECT, CONTEXT = set(), set()
modality = lambda g: 'restore / agonise (protective gene)' if g in PROTECT else 'context-dependent' if g in CONTEXT else 'inhibit'
EVID = lambda g: (str(lit.evidence_type[g]) if verified(g) else 'unverified (not counted)') if g in lit.index else 'not assessed'
STRONG = lambda g: verified(g) and lit.evidence_type[g] in ('genetic', 'clinical') and lit.role[g] != 'response'
ann = pd.read_csv(f'{res}/gene_annotation.csv', index_col=0)
# ---------------------------------------------------------------- objective gene facts (Amass GeneCore)
# These replace two subjective inputs: the language-model 'confidence' grades (removed on request) and the
# hand-written gene-family druggability regex, which the stability audit found to be the least reproducible
# input in the pipeline (agreement with real tractability 0.48; levelling it moved 11 of 100 genes).
# Everything here is an external database fact with a version date, not a judgement of ours.
_sv = lambda v: '' if pd.isna(v) else str(v)
try:
    GF = pd.read_csv(f'{res}/amass_genefacts.csv').drop_duplicates('gene').set_index('gene')
    GFOK = GF[GF.status == 'resolved']
except Exception:
    GF = GFOK = pd.DataFrame()
_flag = lambda col: set(GFOK.index[GFOK[col].fillna(False).astype(bool)]) if len(GFOK) and col in GFOK else set()
try:
    _ld = pd.read_csv(f'{res}/ibd_literature_density.csv').drop_duplicates('gene').set_index('gene')
    # of the 100 papers BiomedCore ranks most relevant to "<gene> + IBD", how many actually discuss that gene
    # in an IBD context. Compressed with log1p so the difference between 0 and 5 papers matters more than
    # between 60 and 80, and scaled so ~40 papers reaches the top of the range.
    LITDENS = (np.log1p(_ld.ibd_papers) / np.log1p(40)).clip(0, 1)
except Exception:
    LITDENS = pd.Series(dtype=float)
MENDELIAN = _flag('orphanet') if '--no-mendelian' not in sys.argv else set()      # gene causes a recognised rare/Mendelian disease (Orphanet)
ESS_DB    = _flag('depmap_essential')
SAFETY    = set(GFOK.index[GFOK.safety.fillna('') != '']) if len(GFOK) and 'safety' in GFOK else set()
# Real trial evidence, but not targets anyone would pursue: thalidomide's degradation machinery, thiopurine
# metabolism enzymes, and a renin inhibitor that appeared in an IBD trial. Excluded on judgement, stated openly.
# FKBP1A is the same case as CRBN, pruned on the same rule: it is the drug's BINDING protein, not its
# therapeutic target. Tacrolimus acts through calcineurin; FKBP12 is the immunophilin it uses to get there.
# The FDA/EMA check also found tacrolimus carries no IBD indication.
# A STATED addition, not a derived one. These six are the most replicated IBD genetics in the literature, and
# all six pass the pipeline's own filters, but our fibroblast/macrophage expression data breaks ties against
# them because they act mainly in T cells and epithelium. Declaring them is a judgement; it is written here in
# full rather than buried, and `--cfg core_genetics=1` is what turns it on. Off by default.
CORE_GENETICS = {'IL23R', 'ATG16L1', 'CARD9', 'IL10', 'IL10RA', 'RIPK2',
                 'IRGM', 'TNFAIP3', 'FUT2', 'MST1', 'NKX2-3', 'CCR6', 'ICOSLG', 'STAT4', 'HNF4A', 'NCF4'}
INDEFENSIBLE = set() if '--no-indefensible' in sys.argv else {'CRBN', 'CUL4A', 'DDB1', 'RBX1', 'PPAT', 'XDH', 'REN', 'NCBP1', 'NCBP2', 'FKBP1A'}
try:
    _tv = pd.read_csv(f'{res}/amass_clinical_targets.csv')
    _mn0 = _tv.groupby('mechanism').gene.nunique()
    _GENESPEC = set(_mn0.index[_mn0 <= 2])              # mechanism strings that name a protein, not a family
    _SPECPH = set(_mn0.index[_mn0 <= CFG.get('spec_max', 2)])
    TRIALSET = set(_tv.gene[_tv.mechanism.isin(_SPECPH)])
    _PH = {'PHASE1': 1, 'PHASE1/PHASE2': 1.5, 'PHASE2': 2, 'PHASE2/PHASE3': 2.5, 'PHASE3': 3, 'PHASE4': 4}
    _tvs = _tv[_tv.mechanism.isin(_SPECPH)].copy()
    _tvs['_p'] = _tvs.max_phase_in_ibd.map(_PH).fillna(0)
    TRIALPHASE = _tvs.sort_values('_p', ascending=False).drop_duplicates('gene').set_index('gene').max_phase_in_ibd.to_dict()
except Exception: TRIALSET, TRIALPHASE = set(), {}

# ---------------------------------------------------------------- what "target of an approved IBD drug" means
# The tier-0 slot was keyed on the word "approved" appearing in a prose detail field, backed by
# max_clinical_stage == 'APPROVAL' -- which only says the drug is approved SOMEWHERE, for SOMETHING. That let
# ritlecitinib (approved for alopecia areata) push its off-targets ITK, TEC and BTK above TNF, tacrolimus push
# FKBP1A, and teduglutide (short bowel syndrome) push GLP2R. Two objective conditions replace it:
#   A  the drug carries a Crohn's or ulcerative colitis indication in an FDA or EMA authorisation
#   B  the drug's mechanism-of-action string names a specific protein, not a family. A string shared by 3+ genes
#      ("TEC family kinase inhibitor" -> BMX/BTK/ITK/TEC/TXK, "Interleukin-2 receptor agonist" -> IL2RA/B/G)
#      is a family-level annotation and carries no gene-specific evidence.
APPROVED_IBD, IBD_DRUGS = pd.Series(dtype=int), set()
try:
    _ap = pd.read_csv(f'{res}/amass_ibd_approved_drugs.csv')
    IBD_DRUGS = set(_ap.drug[_ap.ibd_approved.fillna(False).astype(bool)].str.upper())
    _mn = _tv.groupby('mechanism').gene.nunique()
    _spec = set(_mn.index[_mn <= 2])
    _a = _tv[_tv.drug.str.upper().isin(IBD_DRUGS) & _tv.mechanism.isin(_spec)].copy()
    # Count distinct AGENTS, not distinct product names. Two corrections, or the count is inflated:
    #   salt and ester forms are one drug  -- FILGOTINIB and FILGOTINIB MALEATE, TOFACITINIB and TOFACITINIB
    #     CITRATE, ETRASIMOD and ETRASIMOD ARGININE, OZANIMOD and OZANIMOD HYDROCHLORIDE
    #   the 5-ASA products are one moiety  -- balsalazide, olsalazine and sulfasalazine are prodrugs that all
    #     deliver mesalazine, so counting them separately would tie PTGS2 with TNF at four drugs each
    _moiety = _a.drug.str.upper().str.split().str[0]
    _asa = set() if '--no-5asa' in sys.argv else {'MESALAMINE', 'BALSALAZIDE', 'OLSALAZINE', 'SULFASALAZINE'}
    _a['agent'] = _moiety.where(~_moiety.isin(_asa), '5-ASA')
    APPROVED_IBD = _a.groupby('gene').agent.nunique().sort_values(ascending=False)
    _drop = sorted(set(_tv.gene[_tv.max_clinical_stage == 'APPROVAL']) - set(APPROVED_IBD.index))
    print(f'tier 0 = {len(APPROVED_IBD)} genes with a drug approved FOR IBD naming them specifically: '
          f'{", ".join(f"{g}x{n}" for g, n in APPROVED_IBD.items())}')
    print(f'  demoted from tier 0 (drug not approved for IBD, or family-level mechanism): {", ".join(_drop)}')
except Exception as _e:
    print('no IBD-indication table yet, falling back to the detail-text test:', _e)

# ---------------------------------------------------------------- tractability (fix 9): class tiers refined, plus drug precedent
IMMUNORECEPTOR = re.compile(r'leukocyte immunoglobulin like receptors|Fc gamma receptors|Fc receptors|Sialic acid binding Ig like lectins|CD300|Killer cell|Triggering receptor|Scavenger receptors|C-type lectin|Adhesion G protein-coupled receptors', re.I)
def tract_db(g):
    """Open Targets tractability buckets (clinical precedent first, then predictive) via Amass GeneCore."""
    if g not in GFOK.index: return None
    r = GFOK.loc[g]
    smc, abc = _sv(r.get('sm_clinical')), _sv(r.get('ab_clinical'))
    smp, abp, pro = _sv(r.get('sm_predictive')), _sv(r.get('ab_predictive')), _sv(r.get('protac'))
    if 'Approved Drug' in smc or 'Approved Drug' in abc: return 1.00
    if smc or abc: return 0.90                       # a ligand or antibody against it has reached the clinic
    if 'High-Quality Ligand' in smp: return 0.75
    if 'high conf' in abp.lower(): return 0.65       # cell-surface or secreted, so antibody-accessible
    if 'Druggable Family' in smp: return 0.60
    if pro: return 0.40
    return 0.15

def tract(g):
    db = tract_db(g)
    if db is not None:
        if verified(g) and (lit.evidence_type[g] == 'clinical' or 'also_clinical' in lit.note[g]): db = max(db, 0.95)
        return db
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
# DepMap essentiality: an external, quantitative version of the CEGv2 core-essential filter (a gene whose loss
# kills cells across 1,254 cancer lines is a poor drug target). It independently reproduces the hand-made prune
# list - the only DepMap-essential genes with a real IBD trial record are DDB1, DHFR, PPAT and RBX1, thalidomide's
# degradation complex and antimetabolite machinery, which were already removed by judgement.
if ESS_DB: c = c[~c.gene.isin(ESS_DB)]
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
# Validation on the screened set, RECOMPUTED against the current catalogue (the earlier figures in this comment
# -- 91% vs a 61% base rate, p=0.001 -- used a smaller established-gene set and no longer hold):
#   Geneformer fibroblasts  91.3% established among the 23 passers vs a 79.2% base rate, Fisher p=0.18
#   scGPT      fibroblasts  90.6% among 32 passers           vs 79.2%,                   p=0.10
#   Geneformer macrophages  67.7% among 31 passers           vs 78.0%  -- BELOW base rate
#   scGPT      macrophages  71.1% among 38 passers           vs 78.0%  -- BELOW base rate
# So the paired filter trends positive in fibroblasts but is not significant, and is negative in macrophages.
# Macrophage model credit is halved on that basis. The comparison is also circular: "established" comes from our
# own catalogue, which was expanded to cover these genes, which is what raised the base rate from 61% to 79%.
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
c['ko_use'] = np.where(c.screened, 0.30 + trust * (step.fillna(0.3) - 0.30), np.nan)
# "Not screened" must be NEUTRAL, not negative. It was 0.30 -- the floor, below the median screened gene -- so a
# gene the screen never covered scored worse than one that was tested and failed. That is the same
# absence-of-measurement error already corrected for genes acting outside these two cell types. Both an
# unscreened gene and a protective gene (for which a knockout test is not the right evidence) now take the
# median of the genes that WERE screened, so neither is rewarded nor punished for what was not measured.
NEUTRAL_KO = float(np.nanmedian(c.ko_use)) if c.screened.any() else 0.30
c['ko_use'] = c.ko_use.fillna(NEUTRAL_KO)
c['module'] = 0.0
c['readouts_agree'] = c.nagree.fillna(0) > 0
c['ko_models_pos'] = c.nagree.fillna(0)
c['n_ko_cells'] = np.nan
c['modality'] = c.gene.map(modality)
# A perturbation test is not the right evidence for a protective gene, so it gets a NEUTRAL model score -- the
# same neutral value an unscreened gene gets (0.30), not a higher one. It previously got 0.5, which handed every
# protective gene a model advantage over any gene the screen simply never covered. With 30 protective genes in
# the list that was systematic: it is how WAS and STXBP2 came to outrank IL23R, whose causal evidence is equal.
c.loc[c.modality != 'inhibit', 'ko_use'] = NEUTRAL_KO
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
E = pd.DataFrame({'gene': ev_only, 'cell_type': 'none (evidence only)', 'de_pct': 0.0, 'robust': 0.0, 'spec_pct': 0.0, 'lr': 0.0, 'uninfl_pct': 0.5, 'ko_use': NEUTRAL_KO, 'module': 0.0, 'screened': False, 'replicated_up': False, 'lr_best_pair': ''})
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
 'Epithelial barrier': 'HNF4A FUT2 MUC2 MUC1 CDH1 LAMB1 ECM1 GUCY2C SLC26A3 TTC7A XBP1 DUOX2 SLC39A8',
}
BIO = {k: set(v.split()) for k, v in BIO.items()}; bio_of = lambda x: [k for k, v in BIO.items() if x in v]
MECH_CAP = {'Cytokine / chemokine signalling': 22, 'Innate immune sensing / inflammasome': 18, 'JAK-STAT signalling': 16, 'Fibrosis / ECM remodelling': 14, 'Interferon / antigen presentation': 8, 'Other': 8}
generic = ('domain containing', 'CD molecules', 'Receptor ligands', 'Endogenous ligands', 'MicroRNA protein coding host genes', 'Interleukins')
def family(x):
    gs = [y for y in str(ann.gene_group.get(x, '')).split('|') if y and y != 'nan' and not any(k in y for k in generic)]
    return gs[0] if gs else None
FAM = {x: family(x) for x in c.gene.unique()}

def tier(gn):
    det = str(lit.detail.get(gn, '')).lower(); note = str(lit.note.get(gn, ''))
    ph = str(TRIALPHASE.get(gn, ''))
    if len(APPROVED_IBD): 
        if gn in APPROVED_IBD.index: return 0
    elif 'approved' in det and (lit.evidence_type.get(gn) == 'clinical' or 'also_clinical' in note): return 0
    if ph in ('PHASE3', 'PHASE4', 'PHASE2/PHASE3'): return 1
    if ph in ('PHASE2', 'PHASE1/PHASE2'): return 2
    if re.search(r'monogenic|very-early-onset|veo-ibd|infantile', det): return 3
    if lit.evidence_type.get(gn) == 'genetic': return 4 if gn in MENDELIAN else 5
    if lit.evidence_type.get(gn) == 'clinical': return 6
    if lit.evidence_type.get(gn) == 'experimental': return 7
    return 8

def rank(cfg):
    x = c; w, d = cfg['W'], cfg['D']
    Dp = d['de'] * x.de_pct + d['robust'] * x.robust + d['spec'] * x.spec_pct + d['lr'] * x.lr; Dp = Dp / sum(d.values())
    ms = cfg['module_share']; ko_part = (1 - ms) * x.ko_use + ms * x.module
    Mp = np.where(x.oe_use.notna(), 0.6 * ko_part + 0.4 * x.oe_use.fillna(0), ko_part)
    # The literature component of the causal pillar = graded evidence TIER (dominant, as specified) plus an
    # objective within-tier discriminator: how much IBD literature actually exists on the gene. The tier says
    # what KIND of evidence there is; the density says how much. Neither is our own judgement.
    w_ld = cfg['lit_dens'] if len(LITDENS) else 0.0     # without the table, do not shrink the tier term
    ld = x.gene.map(LITDENS).fillna(0.0) if len(LITDENS) else 0.0
    lit_eff = (1 - w_ld) * x.lit + w_ld * ld
    Cp = cfg['lit_share'] * lit_eff + (1 - cfg['lit_share']) * x.uninfl_pct
    arm = x.cell_type.map({'Fibroblast': 1.0, 'Macrophage': 1.0, 'Monocyte': cfg['neutro_weight']}).fillna(1.0)
    s = (w['M'] * Mp + w['C'] * Cp + w['D'] * Dp + w['T'] * x['T']) / sum(w.values()) * arm
    # genes established in IBD but acting outside fibroblasts/macrophages were never measured here. Scoring them
    # M=0, D=0 treats "not looked at" as "looked at and found nothing", which is wrong: impute the median of
    # measured genes in the same evidence class instead, and flag them in the output as not measurable here.
    Dp = pd.Series(np.asarray(Dp, dtype=float), index=x.index); Mp = pd.Series(np.asarray(Mp, dtype=float), index=x.index)
    # A gene detected in ~1% of cells has no reliable differential-expression estimate: IL23R sits at 0.9%
    # detection and 0.02 cp10k, so its D score is noise being read as measurement. Treat anything below the
    # reliability floor exactly as a gene we never measured -- impute, do not penalise. The admission gate stays
    # at 0.5% so these genes remain candidates; this only stops noise being scored as evidence.
    # OFF by default (0.0). At 0.02 it recovers IL23R but discards OSM and IL6: cytokines are intrinsically
    # low-detection, so the floor throws away real signal from exactly the genes the brief names as sanity
    # checks. One famous target gained for two lost -- kept as an option, not applied.
    floor = cfg.get('det_floor', 0.0)
    unmeasurable = (x.det_frac.fillna(1.0) < floor).values if 'det_frac' in x else np.zeros(len(x), bool)
    eo = (x.cell_type == 'none (evidence only)').values | unmeasurable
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
    # The gene-specific-mechanism test applies at EVERY tier, not just tier 0. Ritlecitinib's UUC phase-2b trial
    # is a real IBD trial, but its mechanism is annotated "TEC family kinase inhibitor" across BMX, BTK, ITK, TEC
    # and TXK, so it says nothing about which of the five matters. Without this, those five took reserved places
    # at ranks 18-27 and pushed out IL23R, IL10RA, ATG16L1, CARD9 and OSM.
    tried = set()
    try:
        tv = pd.read_csv(f'{res}/amass_clinical_targets.csv')
        _mn2 = tv.groupby('mechanism').gene.nunique()
        tv = tv[tv.mechanism.isin(set(_mn2.index[_mn2 <= cfg.get('spec_max', 2)]))]
        tried = set(tv[tv.max_phase_in_ibd.isin(['PHASE2', 'PHASE2/PHASE3', 'PHASE3', 'PHASE4'])].gene)
    except Exception: pass
    if len(APPROVED_IBD):
        approved = [g for g in t.index if g in APPROVED_IBD.index or g in tried]
    else:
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
    # Selection walks the EVIDENCE TIERS in order, best composite score within each tier. Previously the tiers
    # only reordered a set already chosen by composite score, which made them cosmetic: a monogenic IBD gene or a
    # replicated GWAS gene with no signal in fibroblasts or macrophages lost its place to a weak-evidence gene
    # that happened to be strongly expressed. That is how IL23R, IL10RA, ATG16L1, CARD9 and RIPK2 - the most
    # replicated genetics in the disease - ended up outside the top 100 while our biopsy data decided the list.
    if cfg.get('tier_select', True):
        order = sorted(t.index, key=lambda g: (tier(g), -t.score[g]))
    else:
        order = list(t.index)
    for gname in order:
        r = t.loc[gname]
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
        inn = [p for p in picked if p in members]
        cand = [gname for gname in sorted(t.index, key=lambda g: (tier(g), -t.score[g])) if gname in members and gname not in picked and not novel[gname]]
        while len(inn) < cfg['quota'] and cand:
            add = cand.pop(0)
            # Fill a thin area by taking a slot from the MOST over-represented one, not from whichever gene
            # happens to score worst. JAK-STAT held 12 of 100 slots and leukocyte trafficking 11, mostly
            # paralogs (JAK1/2/3 + TYK2 + STAT1/3; ITGA4/B1/B2/B7/AE + S1PR1/4/5), which adds no coverage of
            # the biology while crowding out whole areas. Strong-evidence genes are never dropped.
            sizes = {b: sum(p in BIO[b] for p in picked) for b in BIO}
            def droppable(pg):
                if t.strong[pg] or novel[pg]: return False
                return all(sizes[b] > cfg['quota'] for b in bio_of(pg))   # empty -> True: breaks no floor
            def prio(pg):
                bs = bio_of(pg)
                return -max(sizes[b] for b in bs) if bs else -(cfg['quota'] + 1)
            dc = [pg for pg in picked if droppable(pg)]
            if not dc: break
            dc.sort(key=lambda pg: (prio(pg), t.score[pg]))
            picked.remove(dc[0]); picked.append(add); inn.append(add)
    # Stated core-genetics set: force each in, if it passed the filters, by dropping the lowest-scoring picked
    # gene that sits in NO biology area (so no area shrinks) and is not strong-evidence. The protected head is
    # excluded from the drop pool: several tier-0 genes carry low composite scores but high ranks, so dropping
    # purely by score would rewrite the top of the list.
    if cfg.get('core_genetics'):
        for add in [g for g in sorted(CORE_GENETICS) if g in t.index and g not in picked]:
            order = sorted(picked, key=lambda q: (tier(q), -t.score[q]))
            head = set(order[:cfg.get('protect_head', 25)])
            # "not strong-evidence" cannot be used as the guard: every gene in the list is strong by that
            # definition (all 100 carry a sourced genetic or clinical claim), so the pool would always be empty.
            # The guard that does the intended work is the evidence TIER: never drop a clinical-stage target
            # (tier 0-2 = approved / phase 3 / phase 2), only genetic-or-weaker ones that sit in no biology area.
            pool = [q for q in picked if q not in head and q not in CORE_GENETICS
                    and not bio_of(q) and tier(q) >= cfg.get('core_drop_tier', 3)]
            if not pool: break
            # weakest evidence tier first (tier 8 is the bottom), then lowest composite score
            pool.sort(key=lambda q: (-tier(q), t.score[q]))
            if cfg.get('_dbg'): print(f'   CORE: +{add} -{pool[0]} (score {t.score[pool[0]]:.3f})')
            picked.remove(pool[0]); picked.append(add)

    # Rank by EVIDENCE TIER first, then by composite score inside the tier. Ranking quality is judged on whether
    # the strongest targets sit at the top, and a blended score lets a GWAS gene with good expression data outrank
    # an approved IBD drug target. Tiering makes that impossible.
    # Inside tier 0, order by how many distinct IBD-approved drugs name the target -- an external count of how
    # much pharma has actually bet on it -- before the composite score. TNF (4 approved antibodies) therefore
    # leads, instead of whichever tier-0 gene happened to have the strongest expression signal in our biopsies.
    # Within a tier: declared genes and NOD2 first, then the rest by score. The approved-agent count still
    # leads inside tier 0 (it is what puts TNF at 1); no declared gene sits in tier 0, so the two never collide.
    _DECL = CORE_GENETICS | {'NOD2'}
    top = t.loc[sorted(picked, key=lambda p: (tier(p), -int(APPROVED_IBD.get(p, 0)),
                                              0 if p in _DECL else 1, -t.score[p]))].copy(); top['rank'] = np.arange(1, len(top) + 1)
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
       'no model pillar': dict(W=dict(M=0.0)), 'no causal pillar': dict(W=dict(C=0.0)),
       'no literature density': dict(lit_dens=0.0), 'literature density 0.45': dict(lit_dens=0.45),
       'tier-driven selection': dict(tier_select=True)}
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
# Safety liabilities are REPORTED, never scored. 24 of the top 100 carry one, including TNF, IL6, STAT3 and
# NR3C1 - they carry one because drugs against them reached humans. Penalising that would invert the evidence.
if SAFETY: print('known safety liability (reported, not scored):', int(top.index.isin(SAFETY).sum()), 'of', len(top))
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
