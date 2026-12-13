"""Were the compounds we measure with in the perturbation training (Tahoe-100M)?

POST-DATA check (06/12/2026, ~17:30). The chemistry preregistration framed the
alternative as "reads the SMILES or REMEMBERS the compound from Tahoe-100M". That dichotomy only makes
sense if the measured compounds are in Tahoe. The 12 of chemistry and the 10 of identity came out of the
ATXN2 screen of PubChem (AID 1745845, MLSMR library), not from the Tahoe drug list.

Third-party metadata: metadata/drug_metadata.parquet of `tahoebio/Tahoe-100M` (CC0), 379 drugs with
pubchem_cid and canonical_smiles. They are read as a file, nothing of theirs is executed.

  .venv/Scripts/python.exe -I scripts/control_were_in_tahoe.py <drug_metadata.parquet>
"""
import json, sys
import pyarrow.parquet as pq
from rdkit import Chem, RDLogger
from rdkit.Chem import rdFingerprintGenerator, DataStructs
RDLogger.DisableLog('rdApp.*')
try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

RUTA = sys.argv[1] if len(sys.argv) > 1 else 'third_party_data/tahoe/drug_metadata.parquet'
T = pq.read_table(RUTA).to_pydict()
tahoe_cid = {str(c) for c in T['pubchem_cid'] if c is not None}
gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
tahoe_fp = []
for nombre, smi in zip(T['drug'], T['canonical_smiles']):
    m = Chem.MolFromSmiles(smi) if smi else None
    if m:
        tahoe_fp.append((nombre, gen.GetFingerprint(m)))
print(f"Tahoe-100M: {len(T['drug'])} drugs · {len(tahoe_cid)} with CID · {len(tahoe_fp)} with readable SMILES")

grupos = {}
L = json.load(open('results/chemistry_pair_list.json', encoding='utf-8'))
grupos['chemistry (12)'] = [(str(p[l]), p['smiles_' + l]) for p in L['parejas'] for l in 'ab']
I = json.load(open('results/identity/compounds_used.json', encoding='utf-8'))
grupos['identity (10)'] = [(str(c['cid']), c['smiles']) for c in I['compuestos']]

for nombre, comps in grupos.items():
    print(f"\n=== {nombre} ===")
    dentro = 0
    for cid, smi in comps:
        en = cid in tahoe_cid
        dentro += en
        m = Chem.MolFromSmiles(smi)
        if m:
            fp = gen.GetFingerprint(m)
            sims = [(DataStructs.TanimotoSimilarity(fp, f), n) for n, f in tahoe_fp]
            mx, quien = max(sims)
        else:
            mx, quien = float('nan'), '?'
        print(f"  CID {cid:>9s}  {'IN TAHOE' if en else 'no'}  · closest in Tahoe: {mx:.3f} ({quien})")
    print(f"  -> in Tahoe: {dentro} of {len(comps)}")
