import json, os, sys, time
import numpy as np, torch, safetensors.torch
from torch import nn
ROOT=os.environ.get('CG_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__))); MO=f'{ROOT}/model-original'
def J(f): return json.load(open(f'{MO}/{f}',encoding='utf-8'))
PREAMBLE=("Examine how the single-cell sample, captured in 'Source:', responds transcriptionally to the perturbation under the stated experimental conditions. You are given the dataset-wide average prediction in 'Mean Global prediction:' and you need to predict the residual from that mean to the true final expression.")
# ---- copied from the official model card ----
class ExpressionDecoder(nn.Module):
    def __init__(self,input_dim,hidden_dims,max_exp_arg=88.0):
        super().__init__(); self.max_exp_arg=max_exp_arg
        self.bn0=nn.BatchNorm1d(input_dim+1); layers,d=[self.bn0],input_dim+1
        for h in hidden_dims: layers+=[nn.Linear(d,h),nn.ReLU()]; d=h
        self.mlp=nn.Sequential(*layers,nn.Linear(d,1))
    def forward(self,features,control_expression):
        eps,ctrl=1e-6,control_expression.view(-1,1)
        x=self.mlp(torch.cat([features,ctrl],dim=1))
        cs=ctrl-torch.where(x>=0,eps,-eps)
        neg=cs*(torch.exp((x/cs).clamp(max=self.max_exp_arg))-1.0)
        return torch.where(x>0,x,neg)+eps
def load_decoder(name):
    c=J(f'decoders/{name}/config.json'); d=ExpressionDecoder(c['input_dim'],c['hidden_dims'])
    d.load_state_dict(safetensors.torch.load_file(f'{MO}/decoders/{name}/model.safetensors'))
    return d.eval(),{k.upper():float(v) for k,v in J(f'decoders/{name}/mean_delta_global.json').items()}
class Ctx:
    def __init__(s,ds,controls):
        s.ds=ds; s.dec,md=load_decoder(ds); c=controls[ds]; s.raw=c
        s.genes=[g.upper() for g in c['genes']]; s.ix={g:i for i,g in enumerate(s.genes)}
        s.md=np.array([md[g] for g in s.genes],dtype=np.float32)
    def cell(s,i):
        x=np.array(s.raw['cells'][i]['expression'],dtype=np.float32)
        return x,np.maximum(0.0,x+s.md)
def top_genes(v,genes,k=1000):
    return ' '.join([genes[i] for i in np.argsort(v)[::-1] if v[i]>0][:k])
def build_prompt(p,ctx,x,b):
    return f"{PREAMBLE}\n\n{p}\n\nSource: {top_genes(x,ctx.genes)}\n\nMean Global prediction: {top_genes(b,ctx.genes)}\nTarget: "
def wrap(p): return f"<bos><|turn>user\n{p}<turn|>\n<|turn>model\n"
def parse(text,ix):
    t=text.split(); up=[a[1:].upper() for a in t if a.startswith('+')]; dn=[a[1:].upper() for a in t if a.startswith('-')]
    return [g for g in up if g in ix],[g for g in dn if g in ix],len(t)
def reconstruct(text,ctx,x,b):
    up,dn,_=parse(text,ctx.ix); r=np.zeros_like(b)
    if up or dn:
        oh=[0.0]*7+[1.0]; F,C,I=[],[],[]
        for s,L in ((1.0,up),(0.0,dn)):
            for k,g in enumerate(L):
                i=ctx.ix[g]; F.append([s,float(k),float(len(up)),float(len(dn))]+oh); C.append(b[i]); I.append(i)
        with torch.no_grad(): d=ctx.dec(torch.tensor(F),torch.tensor(np.array(C)))
        r[I]=d.numpy().flatten()
    return b+r,b+r-x
# ---- MLX generation, sampler in the same order as transformers: temperature, top_k, top_p ----
class Gen:
    def __init__(s,path=f'{ROOT}/model-8bit'):
        import mlx.core as mx; from mlx_lm import load
        s.mx=mx; mx.set_cache_limit(1<<30)
        s.model,s.tok=load(path); s.hf=s.tok._tokenizer
        s.stop={s.hf.eos_token_id,s.hf.convert_tokens_to_ids('<turn|>')}
    def sampler(s,T=0.7,k=64,p=0.95):
        mx=s.mx
        def f(lp):
            idx=mx.argpartition(-lp,kth=k-1,axis=-1)[...,:k]; v=mx.take_along_axis(lp,idx,-1)/T
            o=mx.argsort(-v,axis=-1); v=mx.take_along_axis(v,o,-1); idx=mx.take_along_axis(idx,o,-1)
            q=mx.softmax(v,axis=-1); before=mx.cumsum(q,axis=-1)-q
            v=mx.where(before<p,v,-mx.inf); c=mx.random.categorical(v)
            return mx.take_along_axis(idx,c[...,None],-1).squeeze(-1)
        return f
    def run(s,prompt,seed=0,max_new=8192):
        from mlx_lm.generate import generate_step
        mx=s.mx; mx.random.seed(seed)
        ids=s.hf(wrap(prompt),add_special_tokens=False)['input_ids']; out=[]; t0=time.time(); tf=None; ended=False
        for tok,_ in generate_step(mx.array(ids),s.model,max_tokens=max_new,sampler=s.sampler()):
            tok=int(tok)
            if tf is None: tf=time.time()
            if tok in s.stop: ended=True; break
            out.append(tok)
            if len(out)%500==0: print(f'    {len(out)} tok, {time.time()-tf:.0f}s',flush=True)
        t1=time.time(); mx.clear_cache()
        return dict(text=s.hf.decode(out,skip_special_tokens=True).strip(),n_in=len(ids),n_out=len(out),ended=ended,
                    prefill_s=round(tf-t0,1),total_s=round(t1-t0,1),tok_s=round(len(out)/max(t1-tf,1e-6),1),
                    peak_gb=round(mx.get_peak_memory()/1e9,1),out_ids=out,in_ids=ids)
