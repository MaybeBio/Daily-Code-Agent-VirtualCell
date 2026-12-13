import os
"""How the 24 compounds of `preregistrations/chemistry-without-literature.md` were chosen.

It is run ONCE, before generating anything, and leaves the list frozen with its seal in
`results/pairs_without_literature.json`. Reproducible: seed 20261206.

Filters, in this order:
  1. from the ATXN2 sample (`results/atxn2_sample.json`, frozen on 05/12);
  2. out the 22 already used (12 from chemistry + 10 from identity);
  3. out those that are in Tahoe-100M (the 379 of the perturbation training);
  4. only ACTIVES in ATXN2-luc (see the preregistration: with mixed classes, the class gets stuck
     to the main axis, because the high-Tanimoto pairs are always active-active);
  5. of the candidate pairs per Tanimoto band, out those that have a NAME in PubChem
     (`pubchem_names.py` over `datos_pubchem_contra/sinonimos_pool/`): that is how
     topotecan and 10-hydroxycamptothecin fell, which had come in on an earlier selection;
  6. 3 disjoint pairs per band, the highest Tanimoto within each one.

  .venv/Scripts/python.exe -I scripts/select_without_literature.py            # only shows the selection
  .venv/Scripts/python.exe -I scripts/select_without_literature.py --write # and freezes it with its seal
"""
import hashlib, itertools, json, random, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # -I removes the script dir
import pyarrow.parquet as pq
from pubchem_names import desde_carpeta
from rdkit import Chem, RDLogger
from rdkit.Chem import rdFingerprintGenerator, DataStructs
RDLogger.DisableLog('rdApp.*')
try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

SEMILLA, BANDAS = 20261206, [(0.30, 0.45), (0.45, 0.60), (0.60, 0.75), (0.75, 1.01)]
M = {str(c['cid']): c for c in json.load(open('results/atxn2_sample.json', encoding='utf-8'))['compuestos']}
usados = set()
for p in json.load(open('results/chemistry_pair_list.json', encoding='utf-8'))['parejas']:
    usados |= {str(p['a']), str(p['b'])}
for c in json.load(open('results/identity/compounds_used.json', encoding='utf-8'))['compuestos']:
    usados.add(str(c['cid']))
T = pq.read_table('third_party_data/tahoe/drug_metadata.parquet').to_pydict()
tahoe = {str(c) for c in T['pubchem_cid'] if c is not None}
gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
fp = {}
for cid, c in M.items():
    if cid in usados or cid in tahoe or not c['activo']:
        continue
    m = Chem.MolFromSmiles(c['smiles'])
    if m is not None:
        fp[cid] = gen.GetFingerprint(m)
print(f"{len(fp)} active candidates (of {len(M)}; excluding {len(usados)} used and the Tahoe ones)")

pares = {b: [] for b in BANDAS}
for a, b in itertools.combinations(sorted(fp), 2):
    t = DataStructs.TanimotoSimilarity(fp[a], fp[b])
    for bb in BANDAS:
        if bb[0] <= t < bb[1]:
            pares[bb].append((round(t, 4), a, b)); break

# The pool was cut to 60 pairs per band BEFORE querying PubChem (139 compounds, so as not to
# hammer its API). That cut uses its own shuffle, and the selection another: both are reproduced
# as they were, because otherwise the seal does not come out and the frozen list would not be verifiable.
rnd_pool = random.Random(SEMILLA)
fondo = {}
for bb in BANDAS:
    c = sorted(pares[bb]); rnd_pool.shuffle(c)
    fondo[bb] = c[:60]

nom = desde_carpeta('datos_pubchem_contra/sinonimos_pool')
limpio = {c for c, n in nom.items() if not n}
print(f"PubChem: {len(nom)} compounds queried | without own name {len(limpio)}")

rnd = random.Random(SEMILLA)
eleg, tom = [], set()
for bb in BANDAS:
    cand = [x for x in fondo[bb] if x[1] in limpio and x[2] in limpio]
    print(f"  band {bb[0]:.2f}-{bb[1]:.2f}: {len(pares[bb])} pairs, {len(fondo[bb])} in the background,"
          f" {len(cand)} with both unnamed")
    rnd.shuffle(cand)
    puesto = 0
    for t, a, b in sorted(cand, key=lambda x: -x[0]):
        if puesto >= 3:
            break
        if a in tom or b in tom:
            continue
        eleg.append({'banda': f"{bb[0]:.2f}-{bb[1]:.2f}", 'tanimoto': t, 'a': int(a), 'b': int(b),
                     'smiles_a': M[a]['smiles'], 'smiles_b': M[b]['smiles']})
        tom |= {a, b}; puesto += 1

eleg = sorted(eleg, key=lambda x: x['tanimoto'])
for i, e in enumerate(eleg):
    e['pareja'] = f"P{i+1:02d}"
cids = [c for e in eleg for c in (e['a'], e['b'])]
sello = hashlib.sha256(",".join(str(c) for c in cids).encode()).hexdigest()
print(f"\n{len(eleg)} pairs | {len(set(cids))} compounds | seal {sello[:16]}")
for e in eleg:
    print(f"  {e['pareja']}  {e['banda']}  T={e['tanimoto']:.3f}  {e['a']} / {e['b']}")

if '--write' in sys.argv:
    tans = [e['tanimoto'] for e in eleg]
    json.dump({'ensayo': 'chemistry-sin-literatura', 'fecha': '2026-12-06', 'dosis_um': 10.0,
               'replicas': 6, 'tokens': 1024, 'temperatura': 0.7, 'semilla_seleccion': SEMILLA,
               'todos_activos_atxn2': True, 'ninguno_en_tahoe100m': True,
               'ninguno_con_nombre_pubchem': True, 'ninguno_usado_antes': True,
               'tanimoto_dentro': tans, 'sha256_cids': sello, 'parejas': eleg},
              open('results/pairs_without_literature.json', 'w', encoding='utf-8'), indent=1)
    print("-> results/pairs_without_literature.json")
