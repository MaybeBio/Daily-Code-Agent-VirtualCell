# The 13 decoders, each at ITS training length and with baseline values
# taken from ITS own statistics (gamma fitted to the mean and sd that BatchNorm stores).
import json, os, numpy as np, torch, safetensors.torch as st
exec(open('control_sign.py',encoding='utf-8').read().split('# ---- datos ----')[0])
task=[0.0]*7+[1.0]; rng=np.random.default_rng(0); N=800
print(f"{'decoder':11} {'len_up':>7} {'len_dn':>7} {'+GEN ok':>8} {'-GEN ok':>8}  verdict")
for n in sorted(os.listdir('model/decoders')):
    try: DEC,_=cargar(n)
    except Exception as e: print(f"{n:11} error {e}"); continue
    rm=st.load_file(f'model/decoders/{n}/model.safetensors')['bn0.running_mean'].numpy()
    rv=st.load_file(f'model/decoders/{n}/model.safetensors')['bn0.running_var'].numpy()
    nup,ndn=max(1,round(rm[2])),max(1,round(rm[3]))
    mu,sd=float(rm[12]),float(rv[12])**.5                 # training ctrl distribution
    k=max((mu/sd)**2,.05); ctrl=rng.gamma(k,mu/k,N).astype(np.float32)
    res={}
    for is_up in (1.0,0.0):
        feats=[[is_up,float(r*(nup if is_up else ndn)/N),float(nup),float(ndn)]+task for r in range(N)]
        with torch.no_grad():
            res[is_up]=DEC(torch.tensor(feats,dtype=torch.float32),torch.tensor(ctrl)).numpy().ravel()
    u,d=100*(res[1.0]>0).mean(),100*(res[0.0]<0).mean()
    v='INVERTIDO' if u<50 and d<50 else ('ok' if u>=50 and d>=50 else 'mixto')
    print(f"{n:11} {nup:7} {ndn:7} {u:7.1f}% {d:7.1f}%  {v}")
