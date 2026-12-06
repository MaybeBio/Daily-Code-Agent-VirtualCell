# Extra checks on T4, written after T4 was scored. Exploratory: NOT part of the PLAN.md pass rule.
# Same truth, baselines, correlation and bootstrap as t4_score.py. Never loads the language model.
# Usage: t4_extra.py [predictions.jsonl] [output file]
import os, sys; sys.dont_write_bytecode=True; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cg import *; from truth import build; import csv
src=sys.argv[1] if len(sys.argv)>1 else f'{ROOT}/results/t4.jsonl'
dst=sys.argv[2] if len(sys.argv)>2 else f'{ROOT}/results/t4_extra.txt'
ctx=Ctx('k562',J('controls_sample.json')); G,D,tg,nt,n,mw,kd,ctrl=build(ctx)
ii=np.array([ctx.ix[g] for g in G]); pos={g:k for k,g in enumerate(G)}
held=set()
for k in ('Validation','Test'): held|={r['target_gene'] for r in csv.DictReader(open(f'{ROOT}/data/pert_counts_{k}.csv'))}
cm=D[[i for i in range(len(tg)) if not nt[i] and tg[i] not in held]].mean(0)   # knockdown mean, as in t4_score.py
rows=[json.loads(l) for l in open(src)]; genes=[r['gene'] for r in rows]; N=len(rows)
def P(a,b): return 0.0 if a.std()==0 or b.std()==0 else float(np.corrcoef(a,b)[0,1])
def boot(d):
    d=np.asarray(d); r=np.random.default_rng(0).integers(0,len(d),(10000,len(d))); lo,hi=np.percentile(d[r].mean(1),[2.5,97.5]); return float(d.mean()),float(lo),float(hi)
f=lambda t:f'{t[0]:+.3f} [{t[1]:+.3f}, {t[2]:+.3f}]'
T,strong,left=[],[],[]
for g in genes:
    k=[i for i in range(len(tg)) if tg[i]==g and not nt[i]]; T.append(D[k].mean(0)); strong.append(bool(np.nanmax(mw[k])>=50)); left.append(float(np.mean(kd[k])))
strong=np.array(strong); ended=np.array([bool(r['ended']) for r in rows]); XB=[ctx.cell(r['cell']) for r in rows]
shift=[(b-x)[ii] for x,b in XB]
def signed(t): return [w for w in t.split() if w[:1] in '+-']
def pred(text,j): x,b=XB[j]; e,l=reconstruct(text,ctx,x,b); return l,(e-b)
full=[pred(r['text'],j) for j,r in enumerate(rows)]
model=np.array([P(full[j][0][ii],T[j]) for j in range(N)]); A=np.array([P(shift[j],T[j]) for j in range(N)])
L=['Extra checks on T4, written after T4 was scored. Exploratory: not part of the PLAN.md pass rule.',
   f'{N} genes. Average correlation with the real change. Differences: mean [95% bootstrap interval].']

# 1. Right gene vs wrong gene, with controls that do not know which gene was knocked down
def matrix(preds): return np.array([[P(p,t) for t in T] for p in preds])   # row = prediction, column = whose truth
def right_wrong(M,s): right=np.diag(M); wrong=(M.sum(1)-right)/(len(M)-1); return boot((right-wrong)[s])
def shuffle_p(M):
    rng=np.random.default_rng(0); m=len(M); perm=np.array([M[np.arange(m),rng.permutation(m)].mean() for _ in range(10000)])
    return float((1+(perm>=np.diag(M).mean()).sum())/10001)
M=matrix([full[j][0][ii] for j in range(N)]); Ms=matrix(shift); Mc=matrix([cm]*N)
res=[full[j][1][ii] for j in range(N)]                               # CellGemma's own changes (decoded residual e - b)
MRf=lambda preds: np.array([[P(p,t-cm) for t in T] for p in preds])  # 'specific part only': changes vs truth minus knockdown mean
loo=[(sum(res)-res[j])/(N-1) for j in range(N)]                      # control: mean of the other 19 answers' changes
keep=[j for j,g in enumerate(genes) if g not in ('MED19','MAX')]
L+=['\n1. Right gene minus wrong gene, next to predictions that do not know the gene']
for nm,s in (('all 20',np.ones(N,bool)),(f'{strong.sum()} strong',strong)):
    L.append(f'  {nm:8s}: CellGemma {f(right_wrong(M,s))} | shipped shift alone {f(right_wrong(Ms,s))} | knockdown mean alone {f(right_wrong(Mc,s))}')
    L.append(f'  {"":8s}  specific part only: CellGemma {f(right_wrong(MRf(res),s))} | mean of the other 19 answers\' changes {f(right_wrong(MRf(loo),s))}')
L+=[f'  label-shuffle p, all 20: CellGemma {shuffle_p(M):.4f} | shipped shift alone {shuffle_p(Ms):.4f}',
    f'  label-shuffle p, CellGemma without MED19 and MAX ({len(keep)} genes): {shuffle_p(M[np.ix_(keep,keep)]):.4f}']

# 2. Size and direction of CellGemma's own changes next to the shipped shift
ratio=np.array([res[j].std()/shift[j].std() for j in range(N)])
def first_listed(text):
    seen,out=set(),[]
    for w in signed(text):
        g=w[1:].upper()
        if g in pos and g not in seen: seen.add(g); out.append((pos[g],1.0 if w[0]=='+' else -1.0))
    return out
agree=[np.mean([np.sign(shift[j][i])==s for i,s in first_listed(r['text'])[:50]]) for j,r in enumerate(rows)]
L+=['\n2. Size and direction of CellGemma\'s changes',
    f'  spread of its changes / spread of the shipped shift: median {np.median(ratio):.2f} (range {ratio.min():.2f} to {ratio.max():.2f})',
    f'    stopped on its own: median {np.median(ratio[ended]):.2f} | hit the token limit: median {np.median(ratio[~ended]):.2f}',
    f'  its first 50 listed genes point the same way as the shipped shift: {np.mean(agree):.1%} on average']

# 3. Shorter answers: keep only the first K signed entries (up and down together)
L.append('\n3. Only the first K entries of each answer, up and down together (reconstruct on the shortened text), CellGemma minus shipped shift')
for K in (50,100,200,400,None):
    mk=np.array([P(pred(r['text'] if K is None else ' '.join(signed(r['text'])[:K]),j)[0][ii],T[j]) for j,r in enumerate(rows)])
    L.append(f'  K={str(K or "all"):>4s}: CellGemma {mk.mean():.3f} vs shift {A.mean():.3f}, difference {f(boot(mk-A))}')

# 4. Answers that stopped on their own vs answers that hit the 8,192-token limit
def repeat_share(text,start=0):
    seen,rep=set(),[]
    for k,w in enumerate(signed(text)):
        key=(w[0],w[1:].upper())
        if k>=start: rep.append(key in seen)
        seen.add(key)
    return float(np.mean(rep)) if rep else float('nan')
L.append('\n4. Stopped on its own vs hit the 8,192-token limit')
for nm,s in (('stopped on its own',ended),('hit the limit',~ended)):
    n_e=[len(signed(r['text'])) for r,k in zip(rows,s) if k]
    L.append(f'  {nm:18s} n={s.sum():2d}: entries {min(n_e)} to {max(n_e)} | CellGemma {model[s].mean():.3f}, shift {A[s].mean():.3f}, difference {f(boot((model-A)[s]))}')
rs=[repeat_share(r['text']) for r in rows if r['ended']]; rl=[repeat_share(r['text'],3000) for r in rows if not r['ended']]; r1=[repeat_share(r['text']) for r in rows if not r['ended']]
L+=[f'  repeated entries (same sign and gene listed earlier): stopped {min(rs):.1%} to {max(rs):.1%} of all entries',
    f'    hit the limit: {min(r1):.1%} to {max(r1):.1%} of all entries, {min(rl):.1%} to {max(rl):.1%} of entries after the first 3,000']

# 5. Which way the shipped decoder moves each listed gene, by position in its list (rows as reconstruct builds them,
#    before later copies of a gene overwrite earlier ones). Down rows count only where the starting value is above 0.05.
def decoded_rows(text,j):
    x,b=XB[j]; up,dn,_=parse(text,ctx.ix); oh=[0.0]*7+[1.0]; F,C,meta=[],[],[]
    for s,Ls in ((1.0,up),(0.0,dn)):
        for k,g in enumerate(Ls):
            i=ctx.ix[g]; F.append([s,float(k),float(len(up)),float(len(dn))]+oh); C.append(b[i]); meta.append((s,k/len(Ls),b[i]))
    if not F: return []
    with torch.no_grad(): d=ctx.dec(torch.tensor(F),torch.tensor(np.array(C))).numpy().flatten()
    return [(s,q,bb,v) for (s,q,bb),v in zip(meta,d)]
L.append('\n5. Share of listed genes that decode in the listed direction, by position in their up or down list (quarters)')
for nm,s in (('stopped on its own',ended),('hit the limit',~ended)):
    hit=np.zeros(4); tot=np.zeros(4)
    for j,r in enumerate(rows):
        if not s[j]: continue
        for sg,q,bb,v in decoded_rows(r['text'],j):
            if sg==0.0 and bb<=0.05: continue
            qq=min(3,int(4*q)); tot[qq]+=1; hit[qq]+=(v>0) if sg==1.0 else (v<0)
    L.append(f'  {nm:18s}: '+' | '.join(f'quarter {k+1} {hit[k]/tot[k]:.1%}' for k in range(4)))

# 6. The knocked-down gene itself
L.append('\n6. The knocked-down gene: where CellGemma lists it, and its decoded change')
L.append(f'  real data: fraction of target expression left, median over genes {np.median(left):.2f} (range {min(left):.2f} to {max(left):.2f})')
n_dn=n_top=n_low=n_unl=n_same=0
for j,r in enumerate(rows):
    g=r['gene']
    if g not in ctx.ix: L.append(f'  {g:8s} not in the model\'s K562 gene list'); continue
    up,dn,_=parse(r['text'],ctx.ix); i=ctx.ix[g]; x,b=XB[j]; l=full[j][0]
    ranks=[k+1 for k,h in enumerate(dn) if h==g]; low=bool(l[i]<(b-x)[i]-1e-9); real=f'{T[j][pos[g]]:+.3f}' if g in pos else 'n/a'
    n_dn+=bool(ranks); n_top+=bool(ranks and ranks[0]<=10); n_low+=bool(ranks) and low
    unl=not ranks and g not in up; n_unl+=unl; n_same+=unl and abs(l[i]-(b-x)[i])<1e-6
    if ranks or g in up:
        L.append(f'  {g:8s} down ranks {ranks or "-"}{" (also listed up)" if g in up else ""} | decoded change {l[i]:+.3f}, shift alone {(b-x)[i]:+.3f}, real {real}')
L+=[f'  listed as down in {n_dn}/{N} answers ({n_top} within the first 10 down entries); decoded below the shift alone in {n_low} of those {n_dn}',
    f'  answers that do not list the target at all: {n_unl}; the decoded value equals the shift alone in {n_same} of them']

print('\n'.join(L)); open(dst,'w').write('\n'.join(L)+'\n')
