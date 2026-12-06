# Same text through the original bf16 weights (CPU, file-backed) and the 8-bit copy. Usage: t0_fidelity.py orig|mlx|compare
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cg import *
N=200; mode=sys.argv[1]; R=json.load(open(f'{ROOT}/results/t1_official.json')); TMP=os.environ['T0_TMP']; out=f'{TMP}/t0_{mode}.npz'
def seqs():
    for k,r in R.items(): yield k,r['in_ids']+r['out_ids'][:N],len(r['in_ids'])
if mode=='orig':
    from transformers import AutoModelForCausalLM
    import torch.nn.functional as F
    # macOS has no fast bf16 CPU kernels: multiply in float32, then round the result back to bf16.
    # Weights stay the original memory-mapped bf16 tensors; only one matrix at a time is expanded.
    def lin(self,x):
        xf=x.float(); bias=None if self.bias is None else self.bias.float()
        if self.weight.numel()>50_000_000 and bias is None:
            y=torch.cat([F.linear(xf,w.float()) for w in self.weight.split(32768)],-1)
        else: y=F.linear(xf,self.weight.float(),bias)
        return y.to(x.dtype)
    torch.nn.Linear.forward=lin
    sdpa=F.scaled_dot_product_attention
    def att(q,k,v,attn_mask=None,**kw):
        if attn_mask is not None and attn_mask.is_floating_point(): attn_mask=attn_mask.float()
        return sdpa(q.float(),k.float(),v.float(),attn_mask=attn_mask,**kw).to(q.dtype)
    F.scaled_dot_product_attention=att
    m=AutoModelForCausalLM.from_pretrained(MO,dtype=torch.bfloat16,device_map='cpu',attn_implementation='sdpa').eval(); d={}
    t00=time.time(); Ls=m.model.layers
    for j,l in enumerate(Ls):
        if j%6==5: l.register_forward_hook(lambda *_,j=j: print(f'  layer {j+1}/{len(Ls)} at {time.time()-t00:.0f}s',flush=True))
    for k,ids,n in seqs():
        t=time.time()
        with torch.no_grad(): lg=m(input_ids=torch.tensor([ids]),logits_to_keep=len(ids)-n+1,use_cache=False).logits[0,:-1].float()
        d[k]=torch.log_softmax(lg,-1).numpy().astype(np.float32); print(k,d[k].shape,round(time.time()-t),'s',flush=True)
    np.savez(out,**d)
elif mode=='mlx':
    g=Gen(); mx=g.mx; d={}
    for k,ids,n in seqs():
        from mlx_lm.models.cache import make_prompt_cache
        cache=make_prompt_cache(g.model); pre=ids[:n-1]
        for i in range(0,len(pre),1024):
            g.model(mx.array([pre[i:i+1024]]),cache=cache); mx.eval([c.state for c in cache]); mx.clear_cache()
        lg=g.model(mx.array([ids[n-1:len(ids)-1]]),cache=cache)[0].astype(mx.float32)
        lp=lg-mx.logsumexp(lg,axis=-1,keepdims=True); mx.eval(lp); d[k]=np.array(lp); print(k,d[k].shape,flush=True); del lg,lp; mx.clear_cache()
    np.savez(out,**d)
else:
    a=np.load(f'{TMP}/t0_orig.npz'); b=np.load(f'{TMP}/t0_mlx.npz')
    for k in a.files:
        x,y=a[k],b[k]; kl=(np.exp(x)*(x-y)).sum(1)
        print(f"{k}: top-1 agreement {100*(x.argmax(1)==y.argmax(1)).mean():.1f}%  median KL {np.median(kl):.4f}  95th pct KL {np.percentile(kl,95):.4f}  (n={len(kl)} tokens)")
