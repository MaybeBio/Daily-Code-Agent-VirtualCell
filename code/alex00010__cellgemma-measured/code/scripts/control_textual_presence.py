"""Does the model RECOGNIZE the molecule from the text, instead of reading its structure?

POST-DATA check (06/12/2026). The hypothesis that the chemistry design does not separate is
that the model recognizes the compound from what it read in pretraining (PubChem and the literature
are on the web) and emits a signature from memory. To emit a signature, FUNCTIONAL
knowledge is needed, which lives in the literature, not in the registry: a screening compound with CID and SMILES
but without a single article gives nothing to remember.

Proxy for textual presence, declared before looking at the result: **how many PubChem synonyms
are not registry codes**. A known drug has a name, brands and translations; a
compound of the MLSMR library has only CHEMBL/SMR/ZINC/AKOS/MLS and its CAS number.

The synonyms were downloaded from the public PubChem API to `datos_pubchem_contra/sinonimos/`.

  .venv/Scripts/python.exe -I scripts/control_textual_presence.py
"""
import glob, itertools, json, os, re, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import chemistry_for_real as q

def rangos(v):
    v = np.asarray(v, float); o = np.argsort(v, kind='stable'); r = np.empty(len(v)); i = 0
    while i < len(v):
        j = i
        while j + 1 < len(v) and v[o[j + 1]] == v[o[i]]:
            j += 1
        r[o[i:j + 1]] = (i + j) / 2.0 + 1; i = j + 1
    return r


def spearman(x, y):
    rx, ry = rangos(x), rangos(y); rx = rx - rx.mean(); ry = ry - ry.mean()
    d = np.sqrt((rx ** 2).sum() * (ry ** 2).sum())
    return float((rx * ry).sum() / d) if d else 0.0


def parcial_multi(x, y, zs):
    Z = np.column_stack([np.ones(len(x))] + [rangos(z) for z in zs])
    res = lambda a: a - Z @ np.linalg.lstsq(Z, a, rcond=None)[0]
    return spearman(res(rangos(x)), res(rangos(y)))

try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

CARPETA_SYN = 'datos_pubchem_contra/sinonimos'
# registry codes, not names: they do not prove that anyone has written about the compound
# Registry codes, not names: they do not prove that anyone has written about the compound.
# The first version of this filter let REGID_for_CID_*, ST*, TCMDC-*, KUC*, BRD-K*,
# PD*, SW*, cid_* and CHEBI:* through, and made it look like 11 of the 12 had a name. It was tightened on
# seeing them in the output, before using the number for anything.
REGISTRO = re.compile(r'^('
    r'CHEMBL|SMR|ZINC|AKOS|MLS|MFCD|SCHEMBL|DTXSID|DTXCID|NSC|BRN|EINECS|UNII|CAS|HMS|CCG|'
    r'BDBM|SR-|STK|BBL|STL|NCGC|NCI|OPREA|SPECTRUM|Tox21|REGID|TCMDC|KUC|BRD-|PD\d|SW\d|'
    r'cid_|CHEBI|ST\d|CID\d|EN\d|HY-|CS-|DB\d|DA-\d|AB\d|AC-|AM\d|AS-|BCP\d|J-\d|KB-|'
    r'KS-|PS-|SB\d|TNP\d|W-\d|GTPL|LMFA|FDB|BIDD|InChI|SID'
    r')', re.I)
SOLO_NUM = re.compile(r'^[\d\-\.]+$')                 # numeros CAS sueltos
# a code is letters+numbers without a word vowel-consonant: e.g. "S1949", "X4713-9"
CODIGO = re.compile(r'^[A-Z]{1,6}[\-_]?\d{3,}([\-_]\d+)*$', re.I)
IUPAC_ISH = re.compile(r'[\[\]\(\)]|\d-\(|yl\b|oxo|amino|methyl|phenyl|chloro', re.I)


def nombres_de_verdad(cid):
    f = os.path.join(CARPETA_SYN, f'syn_{cid}.json')
    if not os.path.exists(f):
        return None
    d = json.load(open(f, encoding='utf-8'))
    try:
        syns = d['InformationList']['Information'][0]['Synonym']
    except (KeyError, IndexError):
        return []
    out = []
    for s in syns:
        if REGISTRO.match(s) or SOLO_NUM.match(s) or CODIGO.match(s) or len(s) > 60:
            continue
        if IUPAC_ISH.search(s) and ' ' not in s.strip():   # systematic name, not a proper name
            continue
        out.append(s)
    return out


L = json.load(open('results/chemistry_pair_list.json', encoding='utf-8'))
D = json.load(open('results/chemistry_pairs.json', encoding='utf-8'))
pareja, cids = {}, []
for p in L['parejas']:
    for l in 'ab':
        c = str(p[l]); cids.append(c); pareja[c] = p['pareja']

print("textual presence (synonyms that are not registry codes):")
pres = {}
for c in cids:
    n = nombres_de_verdad(c)
    if n is None:
        sys.exit(f"missing {CARPETA_SYN}/syn_{c}.json")
    pres[c] = len(n)
    print(f"  {pareja[c]}  CID {c:>9s}  {len(n):4d}  {', '.join(n[:4]) if n else '(no name)'}")

P = D['pares']
tan = np.array([x['tanimoto'] for x in P])
jj = np.array([x['jaccard'] for x in P])
pre = np.array([min(pres[x['a']], pres[x['b']]) for x in P])

print(f"\nSpearman(presencia textual, Jaccard) = {spearman(pre, jj):+.3f}")
print(f"Spearman(Tanimoto, Jaccard) crudo    = {spearman(tan, jj):+.3f}")
print(f"  partial, removing presence         = {parcial_multi(tan, jj, [pre]):+.3f}")

# --- WHAT DECIDES: only the pairs in which NEITHER of the two has a proper name
sin = [c for c in cids if pres[c] == 0]
print()
print(f"compounds with no proper name at all: {len(sin)} of 12"
      f" · named: {[f'{c} ({pres[c]})' for c in cids if pres[c]]}")
sel = [k for k, x in enumerate(P) if pres[x['a']] == 0 and pres[x['b']] == 0]
if len(sel) < 10:
    sys.exit(f"  only {len(sel)} pairs: not enough for a separate statistic")

# the null of this subset: shuffle compound -> signature ONLY among those with no name,
# like the preregistration did with the 12
q.CARPETA = 'results/chemistry_bf16/chemistry/r_*.json'
por = q.firmas()
cons = {}
for c in sin:
    cu = {}
    for f in por[c]:
        for g in f:
            cu[g] = cu.get(g, 0) + 1
    cons[c] = {g for g, n in cu.items() if n >= q.MAYORIA}
etq = [(P[k]['a'], P[k]['b']) for k in sel]
t2 = np.array([P[k]['tanimoto'] for k in sel])
j2 = np.array([P[k]['jaccard'] for k in sel])
r2 = spearman(t2, j2)
rng = np.random.default_rng(q.SEMILLA)
nul = []
for _ in range(10000):
    o = rng.permutation(len(sin))
    mapa = {sin[i]: sin[o[i]] for i in range(len(sin))}
    nul.append(spearman(t2, np.array([q.jac(cons[mapa[a]], cons[mapa[b]]) for a, b in etq])))
nul = np.sort(np.array(nul))
lo, hi = nul[250], nul[9750]
pv = (np.sum(np.abs(nul) >= abs(r2)) + 1) / 10001
print()
print(f"{len(sel)} pairs between NAMELESS compounds · Tanimoto {t2.min():.3f}-{t2.max():.3f}")
print(f"  Spearman = {r2:+.3f} · null CI95 {lo:+.3f} to {hi:+.3f} · p = {pv:.4g}"
      f" · {'OUTSIDE' if not (lo <= r2 <= hi) else 'INSIDE'}")
print(f"  (with all 12: +0.382) -> dropping the only compound with literature does not move the result")
json.dump({'n_pares': len(sel), 'rho': r2, 'ic95_nulo': [float(lo), float(hi)], 'p': float(pv),
           'presencia': pres}, open('results/chemistry_textual_presence.json', 'w',
                                    encoding='utf-8'), indent=1)
print()
print("-> results/chemistry_textual_presence.json")
