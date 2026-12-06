# Resumable: one line per generation. Held-out genes first, in a fixed random order, then the probably-seen genes.
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cg import *; from truth import build; import csv,random
out=f'{ROOT}/results/t4.jsonl'; done=set()
if os.path.exists(out): done={json.loads(l)['gene'] for l in open(out)}
controls=J('controls_sample.json'); kg=J('kg_sentences.json'); ctx=Ctx('k562',controls)
G,D,tg,nt,n,mw,kd,ctrl=build(ctx); have=set(tg[~nt])
R={k:[r['target_gene'] for r in csv.DictReader(open(f'{ROOT}/data/pert_counts_{k}.csv'))] for k in ('Training','Validation','Test')}
held=sorted((set(R['Validation'])|set(R['Test']))&have&set(kg)); tr=sorted(set(R['Training'])&have&set(kg))
random.Random(0).shuffle(held); random.Random(0).shuffle(tr)
# proof of concept: first 20 of the fixed random order, see PLAN.md
todo=[(g,'held') for g in held[:20]]; print(len(held),'held',len(tr),'train; done',len(done),flush=True)
gen=Gen()
for j,(gene,split) in enumerate(todo):
    if gene in done: continue
    cell=random.Random(gene).randrange(100); x,b=ctx.cell(cell)
    r=gen.run(build_prompt('Gene knockdown: '+kg[gene].strip(),ctx,x,b),seed=1000+j)
    r.pop('out_ids'); r.pop('in_ids')
    with open(out,'a') as f: f.write(json.dumps(dict(gene=gene,split=split,cell=cell,**r))+'\n')
    print(j,gene,split,r['n_out'],'tok',r['total_s'],'s ended',r['ended'],flush=True)
