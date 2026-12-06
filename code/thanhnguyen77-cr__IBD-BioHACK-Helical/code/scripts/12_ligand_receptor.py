"""Ligand-receptor crosstalk between the focus cell types: which signalling pairs are switched on in inflamed tissue.
Pairs from CellChat (Jin 2020) and Ramilowski 2015 (literature-supported). A pair counts when the ligand is expressed in the
sender, every receptor subunit is expressed in the receiver, and at least one side is significantly up in CD_inflamed."""
import sys, numpy as np, pandas as pd
res, lr = sys.argv[1], sys.argv[2]
comp = pd.read_csv(f'{res}/components.csv')
comp = comp[comp.stat_inflamed.notna()].copy()
comp['de_pct'] = comp.groupby('cell_type').stat_inflamed.rank(pct=True)
comp['up'] = (comp.padj_inflamed < 0.05) & (comp.log2FoldChange_inflamed > 0.25)
C = {ct: d.set_index('gene') for ct, d in comp.groupby('cell_type')}
j = pd.read_csv(f'{lr}/Human-2020-Jin-LR-pairs.csv')
pairs = {(l, r): p for l, r, p in zip(j.ligand_symbol, j.receptor_symbol, j.pathway_name)}
r15 = pd.read_csv(f'{lr}/Human-2015-Ramilowski-LR-pairs.txt', sep='\t'); r15 = r15[r15['Pair.Evidence'] == 'literature supported']
for l, r in zip(r15['Ligand.ApprovedSymbol'], r15['Receptor.ApprovedSymbol']): pairs.setdefault((l, r), '')
arms = ['Fibroblast', 'Macrophage', 'Monocyte']; rows = []
for (lig, rec), pw in pairs.items():
    subs = str(rec).split('&')
    for s in arms:
        if lig not in C[s].index or C[s].det_frac[lig] < 0.05: continue
        for t in arms:
            if any(x not in C[t].index or C[t].det_frac[x] < 0.05 for x in subs): continue
            lp = C[s].de_pct[lig]; rp = min(C[t].de_pct[x] for x in subs)
            up = bool(C[s].up[lig]) or all(bool(C[t].up[x]) for x in subs)
            if not up: continue
            rows.append(dict(ligand=lig, receptor=rec, pathway=pw, sender=s, receiver=t, ligand_lfc=C[s].log2FoldChange_inflamed[lig], ligand_de_pct=lp,
                             receptor_lfc=np.mean([C[t].log2FoldChange_inflamed[x] for x in subs]), receptor_de_pct=rp, ligand_up=bool(C[s].up[lig]),
                             receptor_up=all(bool(C[t].up[x]) for x in subs), score=(lp + rp) / 2))
P = pd.DataFrame(rows).sort_values('score', ascending=False); P.to_csv(f'{res}/ligand_receptor_pairs.csv', index=False)
g = []
for _, r in P.iterrows():
    g.append((r.ligand, r.sender, r.score, f'{r.ligand}->{r.receptor} ({r.sender}->{r.receiver})'))
    for x in r.receptor.split('&'): g.append((x, r.receiver, r.score, f'{r.ligand}->{r.receptor} ({r.sender}->{r.receiver})'))
G = pd.DataFrame(g, columns=['gene', 'cell_type', 'lr_score', 'lr_best_pair']).sort_values('lr_score', ascending=False).drop_duplicates(['gene', 'cell_type'])
G.to_csv(f'{res}/lr_gene_scores.csv', index=False)
x = P[(P.sender != P.receiver) & P.sender.isin(['Fibroblast', 'Macrophage']) & P.receiver.isin(['Fibroblast', 'Macrophage'])]
print('active pairs:', len(P), '| macrophage<->fibroblast pairs:', len(x), '| both sides up:', int((P.ligand_up & P.receptor_up).sum()), '| genes with an LR score:', G.gene.nunique())
both = P[P.ligand_up & P.receptor_up].drop_duplicates(['ligand', 'receptor'])
print('top pairs with BOTH sides up:'); print(both.head(25)[['ligand', 'receptor', 'sender', 'receiver', 'ligand_lfc', 'receptor_lfc', 'score']].round(2).to_string(index=False))
print('top macrophage->fibroblast:', ', '.join((x[x.sender == 'Macrophage'].drop_duplicates(['ligand', 'receptor']).head(15)).apply(lambda r: f'{r.ligand}>{r.receptor}', axis=1)))
print('top fibroblast->macrophage:', ', '.join((x[x.sender == 'Fibroblast'].drop_duplicates(['ligand', 'receptor']).head(15)).apply(lambda r: f'{r.ligand}>{r.receptor}', axis=1)))
