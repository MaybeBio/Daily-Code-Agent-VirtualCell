"""Crosses our 800 preregistered compounds with the counter-assays of the original screen.

The assay they come from (AID 1745845) measures a luciferase reporter driven by the
regulatory region of ATXN2. A compound can lower that signal for three different reasons:
  (a) it really lowers ATXN2  -> it is what we want
  (b) it shuts off any promoter (CMV counter-assay, AID 1745847) or inhibits the luciferase itself
      (AID 1745846)
  (c) it kills the cell (viability, AID 651635 and 1745850)
Without separating them, a high AUC can mean "the model recognizes toxic compounds".
This does NOT change the preregistered sample: it adds a secondary label.
CPU only, standard library.
"""
import csv, json, os, sys
csv.field_size_limit(10**7)
D = 'datos_pubchem_contra'
AIDS = {'cmv': 'aid1745847.csv', 'luciferasa': 'aid1745846.csv',
        'confirmatorio': 'aid1745848.csv', 'viab_conf': 'aid1745850.csv',
        'viabilidad': 'aid651635_nuestros.csv'}

def leer(fn):
    """CID -> Active/Inactive/other. The 2nd row of the PubChem CSV is the types, not data."""
    p = os.path.join(D, fn)
    if not os.path.exists(p): return {}
    with open(p, newline='', encoding='utf-8', errors='replace') as f:
        r = csv.reader(f); cab = next(r)
        i = {n: k for k, n in enumerate(cab)}
        next(r, None)
        out = {}
        for fila in r:
            if len(fila) < len(cab): continue
            c = fila[i['PUBCHEM_CID']].strip()
            if c.isdigit(): out[int(c)] = fila[i['PUBCHEM_ACTIVITY_OUTCOME']].strip()
    return out

tablas = {k: leer(v) for k, v in AIDS.items()}
m = json.load(open('results/atxn2_sample.json', encoding='utf-8'))
comp = m['compuestos']
act = [c for c in comp if c['activo']]; ina = [c for c in comp if not c['activo']]
print(f"preregistered sample: {len(act)} active, {len(ina)} inactive  (sha256 {m['sha256_cids'][:16]})\n")
print("=== COVERAGE OF THE COUNTER-ASSAYS OVER OUR 800 ===")
for k, t in tablas.items():
    n = sum(1 for c in comp if c['cid'] in t)
    na = sum(1 for c in act if c['cid'] in t)
    print(f"  {k:14} {n:4} of 800 (of these {na} are our actives)")

def es(cid, k): return tablas[k].get(cid)

print("\n=== NUESTROS 400 ACTIVOS, DESGLOSADOS ===")
clas = {}
for c in act:
    cid = c['cid']
    banderas = []
    if es(cid, 'cmv') == 'Active': banderas.append('generico (CMV)')
    if es(cid, 'luciferasa') == 'Active': banderas.append('inhibe luciferasa')
    if es(cid, 'viabilidad') == 'Active' or es(cid, 'viab_conf') == 'Active': banderas.append('citotoxico')
    # CAUTION: the primary viability assay (651635) covers almost all 800; the other three only 125.
    # If 651635 is not included here, a cytotoxic compound without the other counter-assays was
    # classified as 'no counter-assay' and disappeared from the count. It was a mistake of mine.
    sin_datos = all(es(cid, k) is None for k in ('cmv', 'luciferasa', 'viab_conf', 'viabilidad'))
    etq = 'ESPECIFICO' if not banderas and not sin_datos else ('no counter-assay' if sin_datos else ' + '.join(banderas))
    clas.setdefault(etq, []).append(cid)
for k, v in sorted(clas.items(), key=lambda x: -len(x[1])):
    print(f"  {k:28} {len(v):4} ({100*len(v)/len(act):.1f} %)")

esp = set(clas.get('ESPECIFICO', []))
conf = {c['cid'] for c in act if es(c['cid'], 'confirmatorio') == 'Active'}
print(f"\n  actives that ALSO confirm in the confirmatory qHTS: {len(conf)}")
print(f"  activos ESPECIFICOS y confirmados: {len(esp & conf)}")

print("\n=== NUESTROS 400 INACTIVOS ===")
ni = sum(1 for c in ina if any(es(c['cid'], k) is not None for k in tablas))
print(f"  appear in some counter-assay: {ni} (normally almost none: they did not pass the primary)")
tox_i = sum(1 for c in ina if es(c['cid'], 'viabilidad') == 'Active')
print(f"  inactives that ARE cytotoxic: {tox_i}  (these matter: toxic but without lowering ATXN2)")

salida = {'fecha': '2026-12-05', 'fuente': {k: v for k, v in AIDS.items()},
          'especificos': sorted(esp), 'confirmados': sorted(conf),
          'especificos_y_confirmados': sorted(esp & conf),
          'citotoxicos_activos': sorted({c for k, v in clas.items() if 'citotox' in k for c in v}),
          'inactivos_citotoxicos': sorted(c['cid'] for c in ina if es(c['cid'], 'viabilidad') == 'Active')}
json.dump(salida, open('results/counterassay_labels.json', 'w', encoding='utf-8'),
          ensure_ascii=False, indent=1)
print("\nescrito results/counterassay_labels.json")
