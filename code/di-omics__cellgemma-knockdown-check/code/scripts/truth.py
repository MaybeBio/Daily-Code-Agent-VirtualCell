import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cg import *
import h5py, csv
def load_truth(depth=12142.0):
    f=h5py.File(f'{ROOT}/data/K562_essential_raw_bulk_01.h5ad','r')
    X=f['X'][:].astype(np.float64); obs=f['obs']; var=f['var']
    idx=[a.decode() for a in obs['gene_transcript'][:]]
    gn=var['gene_name']
    if 'categories' in var.get('__categories',{}) or 'gene_name' in var['__categories']:
        cats=[a.decode() for a in var['__categories']['gene_name'][:]]; names=[cats[i] for i in gn[:]]
    else: names=[a.decode() for a in gn[:]]
    names=[n.upper() for n in names]
    n=obs['num_cells_filtered'][:].astype(float); mw=obs['mann_whitney_counts'][:].astype(float)
    kd=obs['fold_expr'][:].astype(float)
    tg=np.array([a.split('_')[1] for a in idx]); nt=np.array(['non-targeting' in a for a in idx])
    return X,np.array(names),tg,nt,n,mw,kd
def build(ctx):
    X,names,tg,nt,n,mw,kd=load_truth()
    seen=set(); keep=[]
    for j,g in enumerate(names):
        if g in ctx.ix and g not in seen: seen.add(g); keep.append(j)
    keep=np.array(keep); G=names[keep]; X=X[:,keep]
    # Library size is taken over the shared genes only (subset first, then normalize). Normalizing the full profile
    # first instead moves the T4 means by up to about 0.005 and changes no verdict. The 12 non-core non-targeting
    # rows have no filtered cell count, so they get weight 0 in the pooled control.
    tot=X.sum(1,keepdims=True); L=np.log1p(X/tot*12142.0)
    w=n[nt]; w=np.where(np.isfinite(w),w,0); ctrl=np.log1p((X[nt]*w[:,None]).sum(0)/((X[nt].sum(1)*w).sum())*12142.0)
    return G,L-ctrl,tg,nt,n,mw,kd,ctrl
if __name__=='__main__':
    ctx=Ctx('k562',J('controls_sample.json')); G,D,tg,nt,n,mw,kd,ctrl=build(ctx)
    R={k:[r['target_gene'] for r in csv.DictReader(open(f'{ROOT}/data/pert_counts_{k}.csv'))] for k in ('Training','Validation','Test')}
    held=set(R['Validation'])|set(R['Test']); tr=set(R['Training'])
    print('shared genes',len(G),'| non-targeting rows',nt.sum())
    xs=np.stack([ctx.cell(i)[0] for i in range(100)]).mean(0); ii=np.array([ctx.ix[g] for g in G])
    print('control profile, shipped cells vs Replogle bulk: r=%.3f'%np.corrcoef(xs[ii],ctrl)[0,1])
    H=[i for i in range(len(tg)) if tg[i] in held and not nt[i]]; T=[i for i in range(len(tg)) if tg[i] in tr and not nt[i]]
    print('held-out rows',len(H),'genes',len({tg[i] for i in H}),'| strong (>=50 changed)',sum(mw[i]>=50 for i in H)); print('VCC-train rows',len(T),'| strong',sum(mw[i]>=50 for i in T))
    print('knockdown left (fraction of control), held-out median %.2f'%np.nanmedian([kd[i] for i in H]))
    other=[i for i in range(len(tg)) if not nt[i] and tg[i] not in held and tg[i] not in tr]
    cm=D[other].mean(0)
    bl=np.stack([ctx.cell(i)[1]-ctx.cell(i)[0] for i in range(100)]).mean(0)[ii]
    print('shipped global shift vs mean of the other %d K562 knockdowns: r=%.3f'%(len(other),np.corrcoef(bl,cm)[0,1]))
    P=lambda a,b:np.corrcoef(a,b)[0,1]
    for nm,S in (('held-out, all',H),('held-out, strong',[i for i in H if mw[i]>=50]),('VCC-train, all',T)):
        print(f'{nm:18s} n={len(S):3d}  shipped global shift {np.mean([P(bl,D[i]) for i in S]):.3f}   K562 knockdown mean {np.mean([P(cm,D[i]) for i in S]):.3f}')
    print('paper, K562 unseen perturbation: mean shift 0.34, CellGemma 0.45')
