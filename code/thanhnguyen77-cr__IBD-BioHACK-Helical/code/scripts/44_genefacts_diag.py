"""Before letting these database facts move the ranking, check each one actually discriminates.

A flag that is true for every gene carries no information (v1's OMIM field was true for all 134 it resolved).
A flag that disagrees with the heuristic it replaces needs to be shown to be the better of the two.
"""
import pandas as pd, numpy as np, warnings
warnings.filterwarnings('ignore')
res = 'results'
GF = pd.read_csv(f'{res}/amass_genefacts.csv').drop_duplicates('gene').set_index('gene')
ok = GF[GF.status == 'resolved']
lit = pd.read_csv(f'{res}/literature_evidence_merged.csv').drop_duplicates('gene').set_index('gene')
ann = pd.read_csv(f'{res}/gene_annotation.csv', index_col=0)
try: TRIALSET = set(pd.read_csv(f'{res}/amass_clinical_targets.csv').gene)
except Exception: TRIALSET = set()
top = pd.read_csv(f'{res}/top100_v30_detailed.csv')
sv = lambda v: '' if pd.isna(v) else str(v)
print(f"=== resolution: {dict(GF.status.value_counts())}  (v1 lost 286 of 420 to a rate-limit bug)\n")

print('=== does each flag discriminate?  (fraction true, by evidence class)')
verified = lambda g: g in lit.index and sv(lit.source.get(g)).strip() != ''
cls = {}
for g in ok.index:
    if g in TRIALSET: cls[g] = 'trial-verified'
    elif verified(g) and lit.evidence_type.get(g) == 'genetic': cls[g] = 'genetic'
    elif verified(g) and lit.evidence_type.get(g) == 'clinical': cls[g] = 'clinical (no trial record)'
    elif verified(g) and lit.evidence_type.get(g) == 'experimental': cls[g] = 'experimental'
    else: cls[g] = 'unverified / none'
ok = ok.assign(cls=pd.Series(cls))
flags = {'omim': 'OMIM-listed', 'orphanet': 'Orphanet rare-disease gene', 'iuphar': 'IUPHAR target',
         'depmap_essential': 'DepMap essential'}
hdr = f'{"evidence class":28s}{"n":>5s}' + ''.join(f'{v:>28s}' for v in flags.values())
print(hdr)
for k, grp in ok.groupby('cls'):
    row = f'{k:28s}{len(grp):5d}'
    for c in flags:
        row += f'{100*grp[c].fillna(False).astype(bool).mean():27.0f}%'
    print(row)
row = f'{"ALL RESOLVED":28s}{len(ok):5d}'
for c in flags: row += f'{100*ok[c].fillna(False).astype(bool).mean():27.0f}%'
print(row)

print('\n=== Open Targets tractability vs our hand-written gene-family regex')
def tract_db(g):
    if g not in ok.index: return np.nan
    r = ok.loc[g]
    smc, abc = sv(r.sm_clinical), sv(r.ab_clinical)
    smp, abp, pro = sv(r.sm_predictive), sv(r.ab_predictive), sv(r.protac)
    if 'Approved Drug' in smc or 'Approved Drug' in abc: return 1.00
    if smc or abc: return 0.90
    if 'High-Quality Ligand' in smp: return 0.75
    if 'high conf' in abp.lower(): return 0.65
    if 'Druggable Family' in smp: return 0.60
    if pro: return 0.40
    return 0.15
d = pd.DataFrame({'db': [tract_db(g) for g in ok.index], 'regex': [ann.drug_weight.get(g, 0.05) for g in ok.index]}, index=ok.index).dropna()
print(f'  spearman {d.db.corr(d.regex, method="spearman"):.2f} over {len(d)} genes | regex and database differ by >0.3 for {int((d.db-d.regex).abs().gt(0.3).sum())} genes')
print(f'  database says clinical-stage druggable, regex said <=0.3: {", ".join(d.index[(d.db>=0.9)&(d.regex<=0.3)][:12])}')
print(f'  regex said >=0.8, database says no ligand and no druggable family: {", ".join(d.index[(d.regex>=0.8)&(d.db<=0.4)][:12])}')
# which ordering better separates genes with a real IBD trial?
for lab, col in [('Open Targets buckets', 'db'), ('our regex heuristic', 'regex')]:
    o = d.sort_values(col, ascending=False).index.tolist()
    hit = np.array([g in TRIALSET for g in o]); base = hit.mean()
    print(f'  precision@100 for trial-verified targets, ranking by {lab:22s} {100*hit[:100].mean():.0f}%  ({hit[:100].mean()/base:.2f}x base rate {100*base:.0f}%)')

print('\n=== DepMap essentiality vs our CEGv2 core-essential filter')
ess_db = set(ok.index[ok.depmap_essential.fillna(False).astype(bool)])
try:
    comp = pd.read_csv(f'{res}/components.csv')
    ceg = set(comp.gene[comp.core_essential.fillna(False).astype(bool)]) if 'core_essential' in comp else set()
except Exception: ceg = set()
print(f'  DepMap essential {len(ess_db)} | CEGv2 {len(ceg & set(ok.index))} | both {len(ess_db & ceg)}')
print(f'  DepMap-essential genes currently in the top 100: {", ".join(sorted(ess_db & set(top.gene))) or "none"}')
print(f'  DepMap-essential but trial-verified IBD targets: {", ".join(sorted(ess_db & TRIALSET)) or "none"}')
saf = set(ok.index[ok.safety.fillna("") != ""])
print(f'  known safety liability, in top 100: {", ".join(sorted(saf & set(top.gene))) or "none"}')

print('\n=== the genes this was meant to rescue')
for g in ['NOD2', 'ATG16L1', 'CARD9', 'IL23R', 'PTPN2', 'IL10RA', 'XIAP', 'MADCAM1', 'TNFSF15', 'IRGM', 'LACC1']:
    if g in ok.index:
        r = ok.loc[g]
        print(f'  {g:9s} orphanet={bool(r.orphanet)!s:5s} iuphar={bool(r.iuphar)!s:5s} loeuf_dec={sv(r.loeuf_decile):4s} '
              f'tract_db={tract_db(g):.2f} regex={ann.drug_weight.get(g, 0.05):.2f}  sm_clin="{sv(r.sm_clinical)[:28]}" in_top100={g in set(top.gene)}')
    else:
        print(f'  {g:9s} NOT RESOLVED ({sv(GF.status.get(g))})')
