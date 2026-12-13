import json,glob,re
from tokenizers import Tokenizer
TOK=Tokenizer.from_file('model/tokenizer.json')
R=re.compile(r"([+-])([A-Za-z0-9._:-]+)")
def alt(t):
    s=[a for a,_ in R.findall(t or '')]
    return 0.0 if len(s)<=10 else sum(1 for a,b in zip(s,s[1:]) if a!=b)/(len(s)-1)
def onset(ids):
    # first token from which the alternation of a 60-sign window is 1
    txt=TOK.decode(ids); m=list(R.finditer(txt)); s=[x.group(1) for x in m]
    for i in range(len(s)-60):
        if all(s[j]!=s[j+1] for j in range(i,i+60)):
            return len(TOK.encode(txt[:m[i].start()],add_special_tokens=False).ids)
    return None
for nombre,pat in [('v1 4bit cap4096','results/k562_4bit/**/run_*.json'),('v2 4bit cap8192','results/k562_v2_partial/**/run_*.json')]:
    fs=sorted(glob.glob(pat,recursive=True)); print('====',nombre,len(fs))
    cerr=[]; 
    for f in fs:
        r=json.load(open(f,encoding='utf-8')); ids=TOK.encode(r['salida'],add_special_tokens=False).ids; n=len(ids); cap=r['max_new_tokens']
        a=alt(r['salida']); topo=n>=0.9*cap
        if not topo: cerr.append(n); continue
        cortes={c:alt(TOK.decode(ids[:c])) for c in (2048,4096) if c<n}
        print(f"  CAP {f.split(chr(92))[-1][:28]:28} n={n} alt={a:.3f} | "+' '.join(f"a{c}={v:.3f}" for c,v in cortes.items())+f" | loop from token {onset(ids)}")
    print('  cerradas:',len(cerr),'max',max(cerr),'p95',sorted(cerr)[int(.95*len(cerr))-1])
