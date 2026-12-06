"""Non-model score components per (cell type, gene): DE, specificity to focus cell types, druggability, mechanism."""
import sys, re, numpy as np, pandas as pd
work, res = sys.argv[1], sys.argv[2]
ann = pd.read_csv(f'{res}/gene_annotation.csv', index_col=0)
mean = pd.read_parquet(f'{work}/label_mean_cp10k.parquet'); det = pd.read_parquet(f'{work}/label_detfrac.parquet')
n = pd.read_csv(f'{work}/label_ncells.csv', index_col=0).iloc[:, 0]
focus = {'Fibroblast': [l for l in mean.columns if l == 'Fibroblasts'], 'Macrophage': [l for l in mean.columns if l.startswith('Macrophages')], 'Monocyte': [l for l in mean.columns if l.startswith('Monocytes')]}
allfocus = sum(focus.values(), []); other = [l for l in mean.columns if l not in allfocus]
# mechanism categories: HGNC gene-group patterns + curated symbols
gg = ann.gene_group.fillna(''); nm = ann.gene_name.fillna('')
mech_rules = [
 ('JAK-STAT signalling', r'Jak family|Signal transducer and activator|Suppressors of cytokine signaling|Interleukin 6 type|Protein inhibitor of activated STAT', 'OSMR IL6ST LIFR IL6R PIM1 PIM2 PIM3 PTPN1 PTPN2 PTPN11 IRF1 IRF9 CISH BCL3'),
 ('Cytokine / chemokine signalling', r'Interleukins|Interleukin receptors|Interleukin \d+ family|Chemokine ligands|chemokine receptors|Tumor necrosis factor (receptor )?superfamily|Colony stimulating|Interferon', 'CSF1R CSF2RA CSF2RB CSF3R TNFAIP3 TNFAIP6 TNIP1 TRAF1 TRAF2 TRAF3 TRAF6 TNFRSF1A TNFRSF1B IFNGR1 IFNGR2 IFNAR1 IFNAR2'),
 ('Innate immune sensing / inflammasome', r'Toll like receptors|NLR family|C-type lectin|Scavenger receptors|S100 calcium|Complement system|Fc gamma|Pyrin domain|Caspase recruitment|Triggering receptor|Formyl peptide|Sialic acid binding Ig|Leukocyte immunoglobulin like', 'MYD88 IRAK1 IRAK2 IRAK3 IRAK4 RIPK2 CARD9 NOD2 NOD1 TREM1 TREM2 TYROBP SYK LYZ CD14 MEFV PYCARD CASP1 CASP4 CASP5 GSDMD NLRP3 AIM2 LILRA5 MARCO MSR1 CLEC7A CLEC4E FCGR1A FCGR2A FCGR3A FPR1 FPR2'),
 ('NF-kB / MAPK signalling', r'NF-kappa B|Mitogen-activated protein kinase|MAPK activated|Dual specificity phosphatases|NFKB inhibitor', 'NFKB1 NFKB2 RELA RELB REL NFKBIA NFKBIZ NFKBIE IKBKB IKBKE CHUK MAP3K8 MAP3K7 TAB2 TBK1 RIPK1 BIRC3 TNFAIP3'),
 ('Fibrosis / ECM remodelling', r'Collagen|Matrix metallopeptidases|Tissue inhibitor of metallo|Lysyl oxidase|Transforming growth factor beta|ADAM metallopeptidase with thrombospondin|Laminin|Fibulin|Proteoglycan|Serpin|Bone morphogenetic|Platelet derived growth|Fibroblast growth factor', 'FAP PDPN POSTN TNC FN1 CTHRC1 TIMP1 PLAU PLAUR SERPINE1 CTSK THY1 PDGFRA PDGFRB TGFBR1 TGFBR2 SMAD3 SMAD7 CDH11 IL11 IL13RA2 CHI3L1 WNT5A WNT2 TWIST1 TFPI2 NNMT LOXL2 HAS1 HAS2 CD44 ITGA5 ITGB1 ITGAV TGFBI'),
 ('Leukocyte trafficking / adhesion', r'Integrin (alpha|beta) subunits|Selectins|Sphingosine 1-phosphate receptors|Cadherins|CD molecules.*Immunoglobulin like', 'ICAM1 VCAM1 MADCAM1 ITGA4 ITGB7 ITGB2 ITGAL ITGAM ITGAX SELL SELE SELP S1PR1 S1PR4 CCR7 CCR2 CCR1 CXCR4 CXCR2 CD44 PECAM1 JAML'),
 ('Interferon / antigen presentation', r'Guanylate binding|Interferon induced|Tripartite motif|Proteasome|Poly\(ADP-ribose\)|Apolipoprotein L|Oligoadenylate|TAP|Butyrophilin', 'STAT1 STAT2 IRF1 IRF7 IRF8 GBP1 GBP2 GBP4 GBP5 TAP1 TAP2 PSMB8 PSMB9 PSME1 PSME2 WARS1 WARS IDO1 CXCL9 CXCL10 CXCL11 CIITA CD74 CD274 PDCD1LG2 LAP3 NLRC5 EPSTI1 UBE2L6 ISG15 IFITM3 IFI30 PLSCR1'),
 ('Metabolism / hypoxia / oxidative stress', r'Solute carrier|Aldo-keto|Cytochrome P450|NADPH oxidase|Peroxiredoxin|Glutathione|Acyl-CoA|Fatty acid|Prostaglandin|Phosphodiesterases|Lipoxygenase|Phospholipase|Carbonic anhydrase', 'HIF1A NAMPT SOD2 SLC2A3 SLC2A1 PTGS2 PTGES NOS2 CYBB NCF1 NCF2 NCF4 TYMP PFKFB3 LDHA HK2 ACOD1 TXN GCH1 PDE4B PDE4D ALOX5 ALOX5AP PLA2G7 VEGFA EGLN3 DUOX2'),
 ('Cell death / stress / autophagy', r'Caspases|BCL2 family|Autophagy related|Receptor interacting serine|Heat shock|Gasdermin|Baculoviral IAP', 'ATG16L1 IRGM LRRK2 XBP1 MCL1 BCL2A1 CFLAR RIPK1 RIPK3 MLKL BIRC2 BIRC3 XIAP VMP1 SQSTM1 OPTN'),
 ('Growth factor / RTK / other signalling', r'Receptor tyrosine kinases|Erb-b2|Ephrin|EPH receptors|Vascular endothelial growth|Insulin like|Epidermal growth factor|Wnt family|Frizzled|Notch|Hedgehog|G protein-coupled receptors|Src family|Protein kinase C|Phosphatidylinositol 3-kinase|Regulators of G-protein', 'HBEGF AREG EREG NRG1 OSM LIF EGFR MET HGF KIT KITLG PIK3CD PIK3CG BTK SYK LYN HCK FGR SRC'),
]
mech = pd.Series('Other', index=ann.index)
for name, pat, syms in reversed(mech_rules):   # earlier rules take priority
    m = gg.str.contains(pat, case=False, regex=True) | ann.index.isin(syms.split())
    mech[m] = name
ann['mechanism'] = mech
import os
ext = sys.argv[3] if len(sys.argv) > 3 else None
if ext and os.path.exists(f'{ext}/CEGv2.txt'):
    ceg = set(pd.read_csv(f'{ext}/CEGv2.txt', sep='\t').GENE)
    ann['core_essential'] = ann.index.isin(ceg) | ann.hgnc_symbol.isin(ceg)
    hm = {l.split('\t')[0].replace('HALLMARK_', ''): set(l.rstrip('\n').split('\t')[2:]) for l in open(f'{ext}/h.all.v7.0.symbols.gmt')}
    ann['hallmarks'] = [';'.join(k for k, v in hm.items() if g in v) for g in ann.index]
    print('core-essential genes flagged:', int(ann.core_essential.sum()))
rows = []
for ct, labs in focus.items():
    w = n[labs] / n[labs].sum()
    m_ct = (mean[labs] * w.values).sum(1); d_ct = (det[labs] * w.values).sum(1)
    m_other = mean[other].mean(1); m_other_max = mean[other].max(1)
    spec = np.log2((m_ct + 0.01) / (m_other + 0.01))
    de = pd.read_csv(f'{res}/de_{"Myeloid" if ct == "Monocyte" else ct}.csv', index_col=0)   # monocyte arm uses the compartment-level test
    df = pd.DataFrame({'cell_type': ct, 'gene': mean.index, 'mean_cp10k': m_ct.values, 'det_frac': d_ct.values, 'specificity_log2': spec.values, 'mean_other_max': m_other_max.values}).set_index('gene')
    df = df.join(de[['log2FoldChange_inflamed', 'stat_inflamed', 'padj_inflamed', 'log2FoldChange_uninflamed', 'stat_uninflamed', 'padj_uninflamed']])
    df = df.join(ann[[c for c in ['ensembl', 'protein_coding', 'eligible', 'drug_class', 'drug_weight', 'mechanism', 'gene_name', 'core_essential', 'hallmarks'] if c in ann.columns]])
    rows.append(df.reset_index())
out = pd.concat(rows); out.to_csv(f'{res}/components.csv', index=False)
ann.to_csv(f'{res}/gene_annotation.csv')
man = pd.read_csv(f'{res}/isp_manifest.csv')
c = man[man.kind == 'candidate'].merge(out, on=['cell_type', 'gene'])
print(c.groupby('cell_type').mechanism.value_counts().unstack(0).fillna(0).astype(int))
print('unique candidate genes:', c.gene.nunique())
