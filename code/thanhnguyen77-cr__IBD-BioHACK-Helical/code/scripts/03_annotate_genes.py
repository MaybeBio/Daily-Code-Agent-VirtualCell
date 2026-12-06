"""Gene annotation: protein-coding, junk filter, housekeeping, druggable class (from HGNC gene groups)."""
import sys, re, numpy as np, pandas as pd
work, hgnc_path, out = sys.argv[1], sys.argv[2], sys.argv[3]
var = pd.read_csv(f'{work}/var.csv', index_col=0)
h = pd.read_csv(hgnc_path, sep='\t', low_memory=False)
h = h[h.status == 'Approved']
by_ens = h.dropna(subset=['ensembl_gene_id']).drop_duplicates('ensembl_gene_id').set_index('ensembl_gene_id')
by_sym = h.drop_duplicates('symbol').set_index('symbol')
rows = []
for sym, ens in zip(var.index, var.gene_ids):
    r = by_ens.loc[ens] if ens in by_ens.index else (by_sym.loc[sym] if sym in by_sym.index else None)
    rows.append((sym, ens, None, None, None, None) if r is None else (sym, ens, r.symbol if 'symbol' in r.index else r.name, r.locus_group, r.gene_group, r['name']))
ann = pd.DataFrame(rows, columns=['gene', 'ensembl', 'hgnc_symbol', 'locus_group', 'gene_group', 'gene_name']).set_index('gene')
ann['hgnc_symbol'] = [by_ens.loc[e].symbol if e in by_ens.index else (s if s in by_sym.index else None) for s, e in zip(ann.index, ann.ensembl)]
ann['protein_coding'] = ann.locus_group == 'protein-coding gene'
junk_pat = re.compile(r'^(MT-|RPL\d|RPS\d|RPLP|RPSA|MRPL|MRPS|IG[HKL][VDJCGAME]|TR[ABGD][VDJC]|HB[ABDEGMQZ]\d?$|HLA-|H1-|H2A|H2B|H3-|H4C|HIST|HSP|DNAJ|EEF|EIF|SNR|HNRN|PSM[ABCD]|NDUF|COX\d|ATP5|UQC)')
hk = set('ACTB ACTG1 GAPDH B2M TMSB4X TMSB10 TPT1 UBB UBC UBA52 FAU PPIA FTL FTH1 TUBA1B TUBB PFN1 MYL6 NACA MALAT1 NEAT1 PABPC1 CFL1 SERF2 OAZ1 H3F3A H3F3B HMGB1 YWHAZ PTMA GNB2L1 RACK1 CALM1 CALM2 ARPC2 ARPC3 SRP14 BTF3 EDF1 TXNIP FOS FOSB JUN JUNB JUND EGR1 IER2 DUSP1 KLF2 KLF6 ATF3 NR4A1 ZFP36 PPP1R15A UBE2D3 SAT1 DDX5 XIST'.split())
ann['junk_pattern'] = [bool(junk_pat.match(g)) or g in hk for g in ann.index]
# data-driven housekeeping: broadly detected across all 57 labels
det = pd.read_parquet(f'{work}/label_detfrac.parquet')
ann['ubiq_frac_labels'] = (det > 0.3).mean(1).reindex(ann.index).values
ann['housekeeping_like'] = ann.ubiq_frac_labels >= 0.9
# druggable class, evaluated per HGNC gene group (first match in priority order wins on weight)
RULES = [  # (class, weight, include regex, exclude regex)
 ('cytokine / chemokine ligand', 1.0, r'^(Interleukins|Chemokine ligands|Tumor necrosis factor superfamily|Interferons|Interleukin \d+ family|Interleukin 6 type cytokine family|Interleukin 12 type subunits|Colony stimulating factors|Transforming growth factor beta family|Bone morphogenetic proteins|Wnt family|Oncostatin.*|.*growth factor family.*|Neurotrophins)$', None),
 ('receptor', 1.0, r'receptor', r'olfactory|vomeronasal|taste|T cell receptor|immunoglobulin|ligands|receptor domain|associated|interacting|accessory|adaptor|coactivator|corepressor|substrate|nuclear hormone|binding|domain containing|non-receptor|kinase|regulator|subunits of|transporter|protein tyrosine phosphatases'),
 ('kinase', 1.0, r'kinase', r'anchoring|inhibitor|regulatory|kinase interacting|galactokinase|FGGY|pseudokinase|substrate|binding|activator|adaptor|scaffold|carbohydrate|nucleoside|nucleotide|creatine|adenylate|guanylate|pantothenate|acylglycerol|choline|hexokinase|phosphofructo|pyruvate|glycer'),
 ('nuclear receptor', 0.9, r'nuclear hormone receptor', None),
 ('adhesion receptor', 0.9, r'^(Integrin (alpha|beta) subunits|Selectins)$', None),
 ('enzyme (drug-target class)', 0.9, r'matrix metallopeptidase|^Caspases$|^Cathepsins$|^Phosphodiesterases$|^Histone deacetylases|ADAM metallopeptidase domain containing$|sphingosine|Prostaglandin|cyclooxygenase|lipoxygenase|Bromodomain containing$', None),
 ('ligand (other)', 0.85, r'^(Receptor ligands|Endogenous ligands)$', None),
 ('ion channel', 0.7, r'channel', r'regulatory|interacting|auxiliary'),
 ('surface (CD molecule)', 0.6, r'^CD molecules$', None),
 ('enzyme', 0.5, r'protease|peptidase|phospholipase|synthase|dehydrogenase|oxidase|sirtuin|poly\(ADP|E3 ubiquitin|deubiquitin|phosphatase|kinase|transferase|NLR family|dismutase', r'inhibitor|regulatory subunit|anchoring|kinase interacting|binding|pseudokinase'),
 ('transporter', 0.4, r'solute carrier|ATP binding cassette|ATPase', None),
 ('transcription factor', 0.2, r'transcription factor|zinc finger|homeobox|basic helix|forkhead|bZIP|Signal transducer and activator', None),
]
import re as _re
cls, w = [], []
for sym, groups, name in zip(ann.index, ann.gene_group.fillna(''), ann.gene_name.fillna('')):
    best = ('', 0.05 if groups or name else 0.0)
    for c, wt, inc, exc in RULES:
        if wt <= best[1]: continue
        for g in groups.split('|'):
            if g and _re.search(inc, g, _re.I) and not (exc and _re.search(exc, g, _re.I)): best = (c, wt); break
    # name-based receptor fallback (HGNC groups miss e.g. OSMR)
    if best[1] < 1 and _re.search(r'\breceptor\b', name, _re.I) and not _re.search(r'associated|interacting|accessory|adaptor|coactivator|corepressor|substrate|binding|ligand|antagonist|non-receptor|receptor domain|ubiquitin receptor|retention|recognition particle|mitochondrial|nuclear receptor|like \d|kinase|phosphatase', name, _re.I):
        best = ('receptor', 1.0)
    cls.append(best[0]); w.append(best[1])
cls = pd.Series(cls, index=ann.index); w = pd.Series(w, index=ann.index)
ann['drug_class'] = cls; ann['drug_weight'] = w
ann['eligible'] = ann.protein_coding & ~ann.junk_pattern & ~ann.housekeeping_like
ann.to_csv(out)
print(ann.protein_coding.sum(), 'protein-coding;', ann.junk_pattern.sum(), 'junk by pattern;', ann.housekeeping_like.sum(), 'housekeeping-like;', ann.eligible.sum(), 'eligible')
print(ann[ann.eligible].drug_class.value_counts())
for g in 'TNF IL23A JAK1 JAK2 TYK2 OSM OSMR TNFSF15 IL1B IL6 ITGA4 ITGB7 S1PR1 IL12B NOD2 PDE4B STAT3 TGFB1 PDGFRA FAP IL13RA2 CXCL8 TREM1 CSF1R RIPK2 PTGS2 MMP3 IL11 CCL2 TLR4 NLRP3 CD14 SMAD7 IL10 IFNG IL17A'.split():
    if g in ann.index: print(g, ann.loc[g, ['eligible','drug_class','drug_weight','ubiq_frac_labels']].tolist(), '|', str(ann.loc[g,'gene_group'])[:60])
    else: print(g, 'MISSING')
