import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cg import *
controls=J('controls_sample.json'); kg=J('kg_sentences.json')
for ds in ('tahoe','k562'):
    c=Ctx(ds,controls); x,b=c.cell(0); a=top_genes(x,c.genes).split(); q=c.raw['cells'][0]['prompt_sentence'].split()
    print(f'{ds}: my Source vs shipped prompt_sentence: same order at {sum(m==n for m,n in zip(a,q))}/{len(q)}, same genes {len(set(a)&set(q))}')
only=sys.argv[1]; out=f'{ROOT}/results/t1_official.json'; res=json.load(open(out)) if os.path.exists(out) else {}
g=Gen(); print('stop ids',g.stop,[g.hf.convert_ids_to_tokens(i) for i in g.stop],flush=True)
PANO="Drug name: Panobinostat\nDrug SMILES: Cc1[nH]c2ccccc2c1CCNCc1ccc(/C=C/C(=O)NO)cc1\nConcentration: 0.5 uM"
for name,ds,p in (('panobinostat','tahoe',PANO),('MYC_kd','k562','Gene knockdown: '+kg['MYC'].strip())):
    if name!=only: continue
    c=Ctx(ds,controls); x,b=c.cell(0); pr=build_prompt(p,c,x,b); r=g.run(pr,seed=1)
    up,dn,n=parse(r['text'],c.ix); e,l=reconstruct(r['text'],c,x,b)
    print(f"\n== {name}: in {r['n_in']} out {r['n_out']} tok, ended={r['ended']}, prefill {r['prefill_s']}s total {r['total_s']}s, {r['tok_s']} tok/s, peak {r['peak_gb']} GB")
    print(f"valid signed genes {len(up)+len(dn)}/{n}  up {len(up)} down {len(dn)}"); print(r['text'][:260])
    if name=='MYC_kd': print('MYC predicted change',round(float(l[c.ix['MYC']]),3),'| control',round(float(x[c.ix['MYC']]),3))
    res[name]={k:v for k,v in r.items()}
json.dump(res,open(out,'w'))
