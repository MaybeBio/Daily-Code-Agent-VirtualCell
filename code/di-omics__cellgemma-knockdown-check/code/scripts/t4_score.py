# Scores T4 against the real K562 data, following PLAN.md. Written before any T4 output was read.
# The VCC Test-list / Validation-list split was added on 1 Dec 2026, also before any T4 output was read.
# Usage: t4_score.py [predictions.jsonl] [output prefix]
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cg import *; from truth import build; import csv
src=sys.argv[1] if len(sys.argv)>1 else f'{ROOT}/results/t4.jsonl'
pre=sys.argv[2] if len(sys.argv)>2 else f'{ROOT}/results/t4'
ctx=Ctx('k562',J('controls_sample.json')); G,D,tg,nt,n,mw,kd,ctrl=build(ctx)
ii=np.array([ctx.ix[g] for g in G]); pos={g:k for k,g in enumerate(G)}
vlist,tlist=({r['target_gene'] for r in csv.DictReader(open(f'{ROOT}/data/pert_counts_{k}.csv'))} for k in ('Validation','Test'))
held=vlist|tlist  # the report says VCC Test-list targets were kept out of K562 training; it does not say so for Validation-list ones
cm=D[[i for i in range(len(tg)) if not nt[i] and tg[i] not in held]].mean(0)  # baseline (b): every non-held-out knockdown
rows=[json.loads(l) for l in open(src)]; genes=[r['gene'] for r in rows]
def P(a,b): return 0.0 if a.std()==0 or b.std()==0 else float(np.corrcoef(a,b)[0,1])
T,strong={}, {}
for g in genes:
    k=[i for i in range(len(tg)) if tg[i]==g and not nt[i]]
    T[g]=D[k].mean(0); strong[g]=bool(np.nanmax(mw[k])>=50)  # strong = at least 1 measurement with >=50 changed genes
pred,basea,res,info=[],[],[],[]
for r in rows:
    x,b=ctx.cell(r['cell']); e,l=reconstruct(r['text'],ctx,x,b); up,dn,nt_=parse(r['text'],ctx.ix)
    pred.append(l[ii]); basea.append((b-x)[ii]); res.append((e-b)[ii])
    info.append(dict(ended=r['ended'],valid=(len(up)+len(dn))/max(nt_,1),listed=len(up)+len(dn),target_down=r['gene'] in dn,target_up=r['gene'] in up))
keep=np.ones(len(G),bool)
for g in genes:
    if g in pos: keep[pos[g]]=False   # "no targets" version drops all tested target genes
def boot(d):
    d=np.asarray(d); r=np.random.default_rng(0).integers(0,len(d),(10000,len(d))); lo,hi=np.percentile(d[r].mean(1),[2.5,97.5]); return float(d.mean()),float(lo),float(hi)
out={}; per=[]
for ver,m in (('all genes',np.ones(len(G),bool)),('target genes removed',keep)):
    M=np.array([[P(p[m],T[g][m]) for g in genes] for p in pred])             # row = prediction, column = whose truth
    MR=np.array([[P(p[m],(T[g]-cm)[m]) for g in genes] for p in res])        # extra: specific part only, vs deviation from the knockdown mean
    A=np.array([P(a[m],T[g][m]) for a,g in zip(basea,genes)]); B=np.array([P(cm[m],T[g][m]) for g in genes])
    right=np.diag(M); N=len(genes); wrong=(M.sum(1)-right)/(N-1); rr=np.diag(MR); rw=(MR.sum(1)-rr)/(N-1)
    rng=np.random.default_rng(0); perm=np.array([M[np.arange(N),rng.permutation(N)].mean() for _ in range(10000)])
    for nm,s in (('all',np.ones(N,bool)),('strong',np.array([strong[g] for g in genes])),
                 ('VCC test list',np.array([g in tlist for g in genes])),('VCC validation list',np.array([g in vlist for g in genes]))):
        if s.sum()<3: continue
        out[f'{ver} | {nm}']=dict(n=int(s.sum()),model=right[s].mean(),shipped_shift=A[s].mean(),k562_mean=B[s].mean(),wrong_gene=wrong[s].mean(),
            model_minus_shift=boot((right-A)[s]),model_minus_k562_mean=boot((right-B)[s]),right_minus_wrong=boot((right-wrong)[s]),
            specific_right=rr[s].mean(),specific_wrong=rw[s].mean(),specific_right_minus_wrong=boot((rr-rw)[s]))
        if nm=='all': out[f'{ver} | all']['perm_p_right_gene']=float((1+(perm>=right.mean()).sum())/10001)
    if ver=='all genes':
        for j,g in enumerate(genes): per.append(dict(gene=g,vcc_list='Test' if g in tlist else 'Validation' if g in vlist else '',strong=strong[g],model=round(right[j],4),shipped_shift=round(A[j],4),k562_mean=round(B[j],4),wrong_gene_mean=round(wrong[j],4),**{k:(round(v,3) if isinstance(v,float) else v) for k,v in info[j].items()}))
f=lambda t:f'{t[0]:+.3f} [{t[1]:+.3f}, {t[2]:+.3f}]'
L=[f'{len(rows)} genes scored, {len(G)} shared genes. Average correlation with the real change. Differences: mean [95% bootstrap interval].',
   f"VCC lists: {sum(g in tlist for g in genes)} Test (the report says these were kept out of training), {sum(g in vlist for g in genes)} Validation (the report does not say)",
   f"stopped on its own {sum(i['ended'] for i in info)}/{len(info)} | valid signed genes {np.mean([i['valid'] for i in info]):.3f} | median genes listed {np.median([i['listed'] for i in info]):.0f} | target listed as down {sum(i['target_down'] for i in info)}/{len(info)}, as up {sum(i['target_up'] for i in info)}/{len(info)}"]
for k,v in out.items():
    L+=[f"\n== {k} (n={v['n']})",f"  CellGemma {v['model']:.3f} | shipped shift {v['shipped_shift']:.3f} | mean of other knockdowns {v['k562_mean']:.3f} | wrong-gene match {v['wrong_gene']:.3f}",
        f"  vs shipped shift            {f(v['model_minus_shift'])}",f"  vs mean of other knockdowns {f(v['model_minus_k562_mean'])}",f"  right gene vs wrong gene    {f(v['right_minus_wrong'])}"+(f"   (label-shuffle p={v['perm_p_right_gene']:.4f})" if 'perm_p_right_gene' in v else ''),
        f"  extra, specific part only: right {v['specific_right']:.3f}, wrong {v['specific_wrong']:.3f}, difference {f(v['specific_right_minus_wrong'])}"]
v=out['all genes | all']; ok=[v[k][1]>0 for k in ('model_minus_shift','model_minus_k562_mean','right_minus_wrong')]
L.append(f"\nPLAN.md pass rule (all 3 lower bounds above 0): {'PASS' if all(ok) else 'NOT SHOWN'}  beats shift {ok[0]}, beats knockdown mean {ok[1]}, right beats wrong {ok[2]}")
print('\n'.join(L)); open(pre+'_summary.txt','w').write('\n'.join(L)+'\n'); json.dump(out,open(pre+'_scores.json','w'),indent=1)
w=csv.DictWriter(open(pre+'_per_gene.csv','w',newline=''),fieldnames=list(per[0])); w.writeheader(); w.writerows(per)
