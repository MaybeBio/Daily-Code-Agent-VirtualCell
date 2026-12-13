"""Checks in OUR runs whether the decoder inverts the sign.

Third parties (dsugurtuna/cellgemma-chemistry-bench, Dec-2026) maintain that ~half of the
+GENE tokens that CellGemma emits are decoded to a NEGATIVE delta, and ~a third of the -GENE ones to
positive. If that is true, our ATXN2 screen ("comes out downward") measures something else.
Here I do not trust the other repo: I reproduce the calculation with the model card code
(ExpressionDecoder + reconstruct, copied as is) over the runs we already have.

CPU only and 12 KB decoders: it does not touch the GPU or the big model.
Usage: python scripts/control_sign.py [FOLDER ...]
"""
import glob, json, os, re, sys
import numpy as np, torch, torch.nn as nn, safetensors.torch

# ---- copied verbatim from the model card (model/README.md, lines 144-171) ----
class ExpressionDecoder(nn.Module):
    def __init__(self, input_dim, hidden_dims, max_exp_arg=88.0):
        super().__init__()
        self.input_dim, self.max_exp_arg = input_dim, max_exp_arg
        self.bn0 = nn.BatchNorm1d(input_dim + 1)
        layers, d = [self.bn0], input_dim + 1
        for h in hidden_dims:
            layers += [nn.Linear(d, h), nn.ReLU()]; d = h
        self.mlp = nn.Sequential(*layers, nn.Linear(d, 1))
    def forward(self, features, control_expression):
        eps, ctrl = 1e-6, control_expression.view(-1, 1)
        x = self.mlp(torch.cat([features, ctrl], dim=1))
        ctrl_safe = ctrl - torch.where(x >= 0, eps, -eps)
        exp_term = (x / ctrl_safe).clamp(max=self.max_exp_arg)
        neg_delta = ctrl_safe * (torch.exp(exp_term) - 1.0)
        return torch.where(x > 0, x, neg_delta) + eps

def cargar(nombre):
    cfg = json.load(open(f'model/decoders/{nombre}/config.json', encoding='utf-8'))
    dec = ExpressionDecoder(cfg['input_dim'], cfg['hidden_dims'])
    dec.load_state_dict(safetensors.torch.load_file(f'model/decoders/{nombre}/model.safetensors'))
    mdg = json.load(open(f'model/decoders/{nombre}/mean_delta_global.json', encoding='utf-8'))
    return dec.eval(), {k.upper(): float(v) for k, v in mdg.items()}

def parse_genes(text, gene_to_idx):
    toks = text.split()
    up = [t[1:].upper() for t in toks if t.startswith('+')]
    down = [t[1:].upper() for t in toks if t.startswith('-')]
    return [g for g in up if g in gene_to_idx], [g for g in down if g in gene_to_idx]

# ---- datos ----
DEC, MDG = cargar('k562')
ctrls = json.load(open('model/controls_sample.json', encoding='utf-8'))['k562']
GENES = [g.upper() for g in ctrls['genes']]
IDX = {g: i for i, g in enumerate(GENES)}
CTRL = np.array(ctrls['cells'][0]['expression'], dtype=np.float32)
MEAN = np.array([MDG.get(g, 0.0) for g in GENES], dtype=np.float32)
BASE = np.maximum(0.0, CTRL + MEAN)              # same as load_control_cell

ALT = re.compile(r"([+-])([A-Za-z0-9._:-]+)")
def alternancia(t):
    s = [a for a, _ in ALT.findall(t or '')]
    return 0.0 if len(s) <= 10 else sum(1 for a, b in zip(s, s[1:]) if a != b) / (len(s) - 1)

carpetas = sys.argv[1:] or ['results/k562_4bit', 'results/k562_v2_partial']
fich = [f for c in carpetas for f in glob.glob(os.path.join(c, '**', 'run_*.json'), recursive=True)]
print(f"runs found: {len(fich)}  (folders: {', '.join(carpetas)})\n")

tot = {'up': [0, 0], 'down': [0, 0]}   # [de acuerdo, al reves]
por_corrida, atxn2 = [], {'up': [0, 0], 'down': [0, 0]}
for f in sorted(fich):
    r = json.load(open(f, encoding='utf-8'))
    txt = r.get('salida', '')
    if alternancia(txt) >= 0.95:     # degenerate run: does not count
        continue
    up, down = parse_genes(txt, IDX)
    if not (up or down):
        continue
    task_oh = [0.0] * 7 + [1.0]
    feats, ctrl_vals, marca, genes_ord = [], [], [], []
    for is_up, lista in ((1.0, up), (0.0, down)):
        for rank, g in enumerate(lista):
            feats.append([is_up, float(rank), float(len(up)), float(len(down))] + task_oh)
            ctrl_vals.append(BASE[IDX[g]]); marca.append(is_up); genes_ord.append(g)
    with torch.no_grad():
        d = DEC(torch.tensor(feats, dtype=torch.float32),
                torch.tensor(ctrl_vals, dtype=torch.float32)).numpy().ravel()
    m = np.array(marca)
    ok_up = int(((m == 1) & (d > 0)).sum()); mal_up = int(((m == 1) & (d < 0)).sum())
    ok_dn = int(((m == 0) & (d < 0)).sum()); mal_dn = int(((m == 0) & (d > 0)).sum())
    tot['up'][0] += ok_up; tot['up'][1] += mal_up
    tot['down'][0] += ok_dn; tot['down'][1] += mal_dn
    for g, sg, dv in zip(genes_ord, m, d):
        if g == 'ATXN2':
            k = 'up' if sg == 1 else 'down'
            atxn2[k][0 if (dv > 0) == (sg == 1) else 1] += 1
    n = len(d)
    por_corrida.append((os.path.basename(f), n, (mal_up + mal_dn) / n))

def linea(et, par):
    ok, mal = par; n = ok + mal
    print(f"  {et:5} {n:7,} tokens · wrong way {mal:7,} ({100*mal/n:5.1f} %) · agree {100*ok/n:5.1f} %" if n else f"  {et}: 0")

print("=== TOKEN SIGN against SIGN OF THE DECODED DELTA (k562 decoder) ===")
linea('+GEN', tot['up']); linea('-GEN', tot['down'])
tn = sum(tot['up']) + sum(tot['down']); tm = tot['up'][1] + tot['down'][1]
print(f"  TOTAL {tn:7,} tokens · wrong way {tm:,} ({100*tm/tn:.1f} %)" if tn else '  no tokens')
print(f"\n  what the other repo says: 50.8 % of the +GEN and 31.9 % of the -GEN the wrong way round")
if any(atxn2['up'] + atxn2['down']):
    print(f"  ATXN2 in particular: +GEN {atxn2['up']} · -GEN {atxn2['down']}  [agreement, inverted]")
peor = sorted(por_corrida, key=lambda x: -x[2])[:3]
print("\n  runs with the most inversions:", ' | '.join(f"{a} {100*c:.0f} %" for a, _b, c in peor))
print(f"  usable runs analyzed: {len(por_corrida)}")
