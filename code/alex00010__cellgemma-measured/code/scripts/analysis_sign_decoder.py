import glob, json, os, re, numpy as np, torch
exec(open('control_sign.py',encoding='utf-8').read().split('# ---- datos ----')[0])
DEC,MDG=cargar('k562')
c=json.load(open('model/controls_sample.json',encoding='utf-8'))['k562']
G=[g.upper() for g in c['genes']]; IDX={g:i for i,g in enumerate(G)}
CTRL=np.array(c['cells'][0]['expression'],dtype=np.float32)
BASE=np.maximum(0.0,CTRL+np.array([MDG.get(g,0.0) for g in G],dtype=np.float32))
ALT=re.compile(r"([+-])([A-Za-z0-9._:-]+)")
alt=lambda t:(lambda s:0 if len(s)<=10 else sum(1 for a,b in zip(s,s[1:]) if a!=b)/(len(s)-1))([a for a,_ in ALT.findall(t or '')])
cv_all,ok_all,dv_all=[],[],[]
for f in [x for d in ('results/k562_4bit','results/k562_v2_partial') for x in glob.glob(os.path.join(d,'**','run_*.json'),recursive=True)]:
    r=json.load(open(f,encoding='utf-8')); t=r.get('salida','')
    if alt(t)>=.95: continue
    up,dn=parse_genes(t,IDX)
    if not(up or dn): continue
    feats=[];cvs=[];mk=[]
    for is_up,L in ((1.,up),(0.,dn)):
        for rk,g in enumerate(L):
            feats.append([is_up,float(rk),float(len(up)),float(len(dn))]+[0.]*7+[1.]); cvs.append(BASE[IDX[g]]); mk.append(is_up)
    with torch.no_grad():
        d=DEC(torch.tensor(feats,dtype=torch.float32),torch.tensor(cvs,dtype=torch.float32)).numpy().ravel()
    m=np.array(mk); cv_all+=cvs; dv_all+=list(d); ok_all+=list((d>0)==(m==1))
cv=np.array(cv_all);dv=np.array(dv_all);ok=np.array(ok_all)
print(f"{'|delta|':>18} {'n':>7} {'% of the total':>12} {'correct sign':>15}")
for a,b,et in ((0,1e-5,'< 0,00001'),(1e-5,1e-3,'0,00001-0,001'),(1e-3,.01,'0,001-0,01'),(.01,.1,'0,01-0,1'),(.1,1e9,'> 0,1')):
    s=(np.abs(dv)>=a)&(np.abs(dv)<b)
    if s.sum(): print(f"  {et:>16} {s.sum():7,} {100*s.mean():11.1f}% {100*ok[s].mean():14.1f}%")
rel=np.abs(dv)>1e-5
print(f"\n  Dropping the numerically null deltas (<1e-5): {rel.sum():,} of {len(dv):,} tokens,")
print(f"  correct sign {100*ok[rel].mean():.1f} %  (before, counting all of them: {100*ok.mean():.1f} %)")
