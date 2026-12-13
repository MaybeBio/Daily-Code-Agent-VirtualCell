"""Draws the preregistered subsample of the ATXN2 screen (PubChem AID 1745845).

It is run ONCE, before generating anything with the model, and the output hash
freezes which compounds go in. CPU only and standard library.
"""
import csv, hashlib, json, random, sys, collections
from datetime import date

# The assay CSV is downloaded from PubChem (AID 1745845, public domain) and passed as an argument:
#   python -I scripts/atxn2_sample.py <path to aid1745845_full.csv>
CSV = sys.argv[1] if len(sys.argv) > 1 else "datos_pubchem_contra/aid1745845_full.csv"
SALIDA = "results/atxn2_sample.json"
SEMILLA = 20261205
N_ACTIVOS, N_INACTIVOS = 400, 400
MAX_SMILES = 200          # fits in the prompt without displacing the gene list
DOSIS_UM = 10.0           # fixed; the median potency of the actives is 14,1 uM

csv.field_size_limit(10**7)

def leer():
    with open(CSV, newline="", encoding="utf-8", errors="replace") as f:
        r = csv.reader(f); cab = next(r); next(r)      # 2a fila = tipos
        i = {n: k for k, n in enumerate(cab)}
        vistos = set()
        for fila in r:
            if len(fila) < len(cab):
                continue
            o = fila[i["PUBCHEM_ACTIVITY_OUTCOME"]]
            if o not in ("Active", "Inactive"):
                continue                               # out Inconclusive and empty
            cid = fila[i["PUBCHEM_CID"]].strip()
            smi = fila[i["PUBCHEM_EXT_DATASOURCE_SMILES"]].strip()
            if not cid or not smi or len(smi) > MAX_SMILES or cid in vistos:
                continue
            vistos.add(cid)
            try:
                pot = float(fila[i["Potency"]])
            except ValueError:
                pot = None
            yield {"cid": int(cid), "smiles": smi, "activo": o == "Active",
                   "curva": fila[i["Curve_Description"]] or None,
                   "potencia_um": pot,
                   "score": int(fila[i["PUBCHEM_ACTIVITY_SCORE"]] or 0)}

activos, inactivos = [], []
for c in leer():
    (activos if c["activo"] else inactivos).append(c)
print(f"elegibles: {len(activos)} activos, {len(inactivos)} inactivos")

rng = random.Random(SEMILLA)

# Actives: proportional split among the four curve classes, so as not to
# keep only the complete curves (the easy ones).
porclase = collections.defaultdict(list)
for c in activos:
    porclase[c["curva"]].append(c)
elegidos_act, cupos = [], {}
clases = sorted(porclase, key=lambda k: -len(porclase[k]))
for k in clases:
    cupos[k] = round(N_ACTIVOS * len(porclase[k]) / len(activos))
while sum(cupos.values()) != N_ACTIVOS:                 # cuadra el redondeo
    k = clases[0] if sum(cupos.values()) < N_ACTIVOS else clases[-1]
    cupos[k] += 1 if sum(cupos.values()) < N_ACTIVOS else -1
for k in clases:
    elegidos_act += rng.sample(porclase[k], cupos[k])
elegidos_ina = rng.sample(inactivos, N_INACTIVOS)

muestra = sorted(elegidos_act + elegidos_ina, key=lambda c: c["cid"])
rng.shuffle(muestra)                                    # orden de generación
cids = [c["cid"] for c in muestra]
sello = hashlib.sha256(",".join(map(str, cids)).encode()).hexdigest()

doc = {
    "ensayo": "PubChem AID 1745845 (ATXN2-luc, primary MLSMR)",
    "fecha_muestreo": date.today().isoformat(),
    "semilla": SEMILLA, "dosis_um": DOSIS_UM, "max_smiles": MAX_SMILES,
    "n_activos": N_ACTIVOS, "n_inactivos": N_INACTIVOS,
    "cupos_por_clase_de_curva": cupos,
    "prevalencia_real": round(len(activos) / (len(activos) + len(inactivos)), 6),
    "nota_prevalencia": ("Deliberately enriched sample: half actives against "
                         "0,76 % real. The AUC does not depend on the class split, so it is "
                         "comparable; the enrichment factor and the precision are NOT "
                         "and must not be published as if they were."),
    "direccion": "The 2593 actives are Inhibitor: all of them lower ATXN2. No sign confusion.",
    "puntuacion": ("By the rank of ATXN2 in the stage 1 list, NEVER by the stage 2 LFC: "
                   "the decoder does not see the identity of the gene and its magnitude is a function of rank."),
    "sha256_cids": sello,
    "compuestos": muestra,
}
with open(SALIDA, "w", encoding="utf-8") as f:
    json.dump(doc, f, ensure_ascii=False, indent=1)

print(f"actives by curve class: {cupos}")
print(f"wrote {SALIDA}: {len(muestra)} compounds")
print(f"sha256 of the CIDs (preregistration) = {sello}")

# The order of 'compuestos' is shuffled with the seed, so ANY PREFIX of the list
# is also a valid random sample. That allows stopping when the GPU time runs out
# without choosing after the fact which compounds go in.
