"""Checks that the gold standard of the NON-interferon cytokines is really usable.

It runs nothing from the downloaded files: it reads them as data.
Usage: python -I verificar_oro.py <geo_folder> <geo_detalle.json> <mean_delta_global.json>
"""
import gzip, json, math, os, sys

CARPETA, DETALLE, MDG = sys.argv[1], sys.argv[2], sys.argv[3]


def abrir(p):
    return gzip.open(p, "rt", encoding="utf-8", errors="replace")


# ---------- 1. ENSG -> symbol map, from the GEO files themselves ----------
mapa = {}
p = os.path.join(CARPETA, "GSE273482_gene_merge.txt.gz")
with abrir(p) as f:
    f.readline()
    for ln in f:
        gid = ln.split("\t", 1)[0]
        tr = gid.split("|")
        if len(tr) >= 2:
            mapa[tr[0].split(".")[0]] = tr[1]
print(f"ENSG->symbol map from GSE273482: {len(mapa)} entries")

p = os.path.join(CARPETA, "GSE278224_raw_counts.txt.gz")
with abrir(p) as f:
    cab = f.readline().rstrip("\n").split("\t")
    i_sym, i_ens = cab.index("hgnc_symbol"), cab.index("ensembl_gene_id")
    n_extra = 0
    for ln in f:
        c = ln.rstrip("\n").split("\t")
        if len(c) <= max(i_sym, i_ens):
            continue
        e, s = c[i_ens].split(".")[0], c[i_sym].strip()
        if e and s and e not in mapa:
            mapa[e] = s
            n_extra += 1
print(f"  + {n_extra} from GSE278224  -> total {len(mapa)}")

espacio = set(json.load(open(MDG, encoding="utf-8")).keys())
print(f"gene space of the parse decoder: {len(espacio)}")

# ---------- 2. GSE120411: 48 muestras = 8 donantes x 6 condiciones ----------
det = json.load(open(DETALLE, encoding="utf-8"))
titulos = [t.strip() for t in det["GSE120411"]["muestras"]]
cnt = os.path.join(CARPETA, "g120411")
ficheros = sorted(os.listdir(cnt))
assert len(ficheros) == len(titulos) == 48, (len(ficheros), len(titulos))

def cond(t):
    d, c = [x.strip() for x in t.split(" - ")]
    return d.replace(" ", ""), c

muestras = {}
genes_ref = None
for fn, ti in zip(ficheros, titulos):
    don, c = cond(ti)
    g, v = [], []
    with abrir(os.path.join(cnt, fn)) as f:
        f.readline()
        for ln in f:
            a = ln.rstrip("\n").split("\t")
            g.append(a[0].split(".")[0])
            v.append(float(a[1]))
    if genes_ref is None:
        genes_ref = g
    assert g == genes_ref, fn
    tot = sum(v)
    muestras[(don, c)] = [math.log1p(x * 1e6 / tot) for x in v]  # log CPM

donantes = sorted({d for d, _ in muestras})
condis = sorted({c for _, c in muestras})
print(f"\nGSE120411: {len(donantes)} donantes {donantes}")
print(f"            {len(condis)} condiciones {condis}")

# genes of the model space
idx = [(i, mapa[e]) for i, e in enumerate(genes_ref) if e in mapa and mapa[e] in espacio]
vistos, idx2 = set(), []
for i, s in idx:
    if s not in vistos:
        vistos.add(s)
        idx2.append((i, s))
print(f"genes mapped and inside the parse space: {len(idx2)}")

# ---------- 3. paired logFC per condition, and the majority-class null ----------
print(f"\n{'contrast':18} {'n genes':>8} {'|lfc|>0.25':>11} {'up':>7} {'majority class':>18}")
resumen = {}
for c in condis:
    if c == "Unstim":
        continue
    pares = [d for d in donantes if (d, c) in muestras and (d, "Unstim") in muestras]
    lfc = []
    for i, s in idx2:
        difs = [muestras[(d, c)][i] - muestras[(d, "Unstim")][i] for d in pares]
        lfc.append((s, sum(difs) / len(difs)))
    fuertes = [(s, x) for s, x in lfc if abs(x) > 0.25]
    suben = sum(1 for _, x in fuertes if x > 0)
    may = max(suben, len(fuertes) - suben) / len(fuertes) * 100 if fuertes else 0
    print(f"{c:18} {len(pares):>3} donors {len(fuertes):>7} {suben:>7} {may:>17.1f}%")
    resumen[c] = {"donantes": len(pares), "n_genes_evaluables": len(fuertes),
                  "suben": suben, "clase_mayoritaria_pct": round(may, 1)}

json.dump({"n_genes_espacio": len(idx2), "contrastes": resumen},
          open(os.path.join(CARPETA, "..", "..", "verificacion_oro.json"), "w", encoding="utf-8"),
          ensure_ascii=False, indent=1)
print("\nguardado verificacion_oro.json")
