"""Chemical triage of the compounds that DO lower ATXN2 in the real PubChem screen.

It does not use the model at all: these are measured data. Question: of the 25 compounds that are
active, specific (not cytotoxic in the counter-assays) AND confirmed, how many look like
real starting points for a drug?

  .venv/Scripts/python.exe scripts/atxn2_hit_triage.py
Needs rdkit. The network is only used to put names on the compounds (PubChem), it is optional.
"""
import json
from collections import Counter
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, FilterCatalog
from rdkit.Chem.Scaffolds import MurckoScaffold
RDLogger.DisableLog('rdApp.*')

et = json.load(open('results/counterassay_labels.json', encoding='utf-8'))
M = {c['cid']: c for c in json.load(open('results/atxn2_sample.json', encoding='utf-8'))['compuestos']}
ORO = et['especificos_y_confirmados']

par = FilterCatalog.FilterCatalogParams()
for c in (FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS,
          FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK,
          FilterCatalog.FilterCatalogParams.FilterCatalogs.NIH):
    par.AddCatalog(c)
cat = FilterCatalog.FilterCatalog(par)

# names looked up by hand in PubChem on 05/12/2026, so as not to depend on the network
NOMBRES = {2817: '5-cloro-8-hidroxiquinolina (quelante de metales)',
           11352: '1-aminoacridina (intercalante de ADN)',
           36462: 'ETOPOSIDO (veneno de topoisomerasa II, quimioterapico)',
           980159: 'thiazole-benzamide with morpholine sulfonamide',
           3751638: 'tetrahidroisoquinolina-carbonitrilo',
           6437352: 'beta-zearalenol (micotoxina estrogenica)',
           23641076: 'esteroide natural complejo',
           2724385: 'DIGOXINA (glucosido cardiaco)'}

filas, escaf = [], Counter()
for cid in ORO:
    c = M.get(cid)
    m = Chem.MolFromSmiles(c['smiles']) if c else None
    if not m:
        continue
    alertas = sorted({e.GetDescription() for e in cat.GetMatches(m)})
    s = MurckoScaffold.MurckoScaffoldSmiles(mol=m)
    escaf[s] += 1
    filas.append({'cid': cid, 'nombre': NOMBRES.get(cid, ''), 'pm': round(Descriptors.MolWt(m), 1),
                  'logp': round(Descriptors.MolLogP(m), 2), 'andamio': s,
                  'alertas': alertas, 'limpio': not alertas})

print(f'{len(filas)} active, specific and confirmed compounds')
print(f'{sum(1 for f in filas if not f["limpio"])} dan alerta estructural (PAINS / Brenk / NIH)')
print(f'{len(escaf)} distinct Murcko scaffolds in {len(filas)} compounds '
      f'-> {"NO series" if max(escaf.values()) == 1 else "there are series"}\n')
print('the ones that raise NO alert:')
for f in filas:
    if f['limpio']:
        print(f'  {f["cid"]:>9}  PM {f["pm"]:6.1f}  {f["nombre"] or "(no name annotated)"}')
print('\nthe ones that DO raise an alert:')
for f in sorted(filas, key=lambda x: -len(x['alertas'])):
    if not f['limpio']:
        print(f'  {f["cid"]:>9}  {", ".join(f["alertas"])[:72]}')
json.dump(filas, open('results/atxn2_hit_triage.json', 'w', encoding='utf-8'),
          ensure_ascii=False, indent=1)
print('\n-> results/atxn2_hit_triage.json')
