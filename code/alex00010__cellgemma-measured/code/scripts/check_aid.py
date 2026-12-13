import csv, sys, collections
p = sys.argv[1]
act = collections.Counter(); smi = 0; n = 0; cols = None
with open(p, newline='', encoding='utf-8', errors='replace') as f:
    r = csv.DictReader(f)
    cols = r.fieldnames
    for row in r:
        a = (row.get('PUBCHEM_ACTIVITY_OUTCOME') or '').strip()
        if not a:
            continue
        n += 1; act[a] += 1
        if (row.get('PUBCHEM_EXT_DATASOURCE_SMILES') or '').strip():
            smi += 1
print('rows with outcome:', n)
print('clases:', dict(act))
print('with SMILES:', smi, f'({100*smi/max(n,1):.3f} %)')
print('columnas:', len(cols))
print([c for c in cols if 'SMILE' in c.upper() or 'ACTIVITY' in c.upper() or 'CID' in c.upper()][:12])
