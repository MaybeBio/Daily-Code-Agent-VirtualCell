import gzip, json, math, sys, statistics
GEO, MDG = sys.argv[1], sys.argv[2]
espacio = set(json.load(open(MDG, encoding="utf-8")).keys())
f = gzip.open(GEO + "/GSE273482_gene_merge.txt.gz", "rt", encoding="utf-8", errors="replace")
cab = f.readline().rstrip("\n").split("\t")[1:]
grupos = {}
for j, m in enumerate(cab):
    if "_IL4_" in m: g = "IL4"
    elif "_3F_" in m: g = "3F(IL34+MCSF+TGFb1)"
    elif "_Mix_" in m: g = "Mix(3F+IL4)"
    else: g = "NT"
    grupos.setdefault(g, []).append(j)
print({k: len(v) for k, v in grupos.items()})
filas = []
for ln in f:
    a = ln.rstrip("\n").split("\t")
    tr = a[0].split("|")
    if len(tr) < 2 or tr[1] not in espacio: continue
    filas.append((tr[1], [float(x) for x in a[1:]]))
vistos, F = set(), []
for s, v in filas:
    if s not in vistos: vistos.add(s); F.append((s, v))
print(f"genes in the parse space: {len(F)}")
# the values are already normalized (FPKM/TPM-like); log1p and mean per group
print(f"\n{'contrast':24} {'|lfc|>0.25':>11} {'up':>7} {'majority class':>18}")
for g in ["IL4", "3F(IL34+MCSF+TGFb1)", "Mix(3F+IL4)"]:
    fuertes = []
    for s, v in F:
        a = statistics.fmean(math.log1p(v[j]) for j in grupos[g])
        b = statistics.fmean(math.log1p(v[j]) for j in grupos["NT"])
        if abs(a - b) > 0.25: fuertes.append(a - b)
    su = sum(1 for x in fuertes if x > 0)
    may = max(su, len(fuertes) - su) / len(fuertes) * 100 if fuertes else 0
    print(f"{g:24} {len(fuertes):>11} {su:>7} {may:>17.1f}%")
