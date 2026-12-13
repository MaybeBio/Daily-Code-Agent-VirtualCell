import json, array
from collections import defaultdict
interes = set(json.load(open('gold_standard_genes.json')).keys())
# neurological gene-dosage genes that we already studied, to always have them
interes |= {"APP","ATXN2","ATXN1","ATXN3","SOD1","TARDBP","HTT","SNCA","MAPT","PRNP","GRN",
            "FXN","GBA1","NPC1","TFEB","UBE3A","MECP2","NFE2L2","FUS","C9orf72","SMN1","SMN2",
            "PARK7","PINK1","PRKN","LRRK2","SNCB","CHMP2B","TBK1","VCP","OPTN","SQSTM1"}
todos = defaultdict(lambda: array.array('f'))
val = defaultdict(dict)
with open('hpa/rna_celline.tsv', encoding='utf-8') as f:
    f.readline()
    for n, l in enumerate(f):
        p = l.rstrip('\n').split('\t')
        if len(p) < 6: continue
        g, cl, ntpm = p[1], p[2], p[5]
        try: v = float(ntpm)
        except ValueError: continue
        todos[cl].append(v)
        if g in interes: val[cl][g] = max(val[cl].get(g, 0.0), v)
print('filas', n+1, 'lineas', len(todos), 'genes per line ~', len(todos[next(iter(todos))]))
import numpy as np
rangos = {}
for cl, arr in todos.items():
    a = np.frombuffer(arr, dtype='f4')
    orden = np.sort(a)[::-1]
    for g, v in val[cl].items():
        r = int(np.searchsorted(-orden, -v, side='left')) + 1
        rangos.setdefault(g, {})[cl] = (round(v, 3), r)
json.dump({'n_lineas': len(todos), 'rangos': rangos}, open('hpa_ranks.json', 'w'))
print('genes with rank:', len(rangos))
