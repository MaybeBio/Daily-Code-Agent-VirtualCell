"""For each new contrast: what sign accuracy the PRIOR of parse (mean_delta_global) gives
and what the majority class gives. Both without touching the model. It measures the margin that is left."""
import gzip, json, math, os, statistics, sys
GEO, DET, MDGP = sys.argv[1], sys.argv[2], sys.argv[3]
mdg = json.load(open(MDGP, encoding="utf-8"))

def ab(p): return gzip.open(p, "rt", encoding="utf-8", errors="replace")

mapa = {}
with ab(GEO + "/GSE273482_gene_merge.txt.gz") as f:
    f.readline()
    for ln in f:
        tr = ln.split("\t", 1)[0].split("|")
        if len(tr) >= 2: mapa.setdefault(tr[0].split(".")[0], tr[1])
with ab(GEO + "/GSE278224_raw_counts.txt.gz") as f:
    c = f.readline().rstrip("\n").split("\t"); i_s, i_e = c.index("hgnc_symbol"), c.index("ensembl_gene_id")
    for ln in f:
        a = ln.rstrip("\n").split("\t")
        if len(a) > max(i_s, i_e) and a[i_e] and a[i_s].strip():
            mapa.setdefault(a[i_e].split(".")[0], a[i_s].strip())

def informe(nombre, lfc):
    """lfc: dict symbol -> mean log2FC. Only genes with |lfc|>0.25."""
    f = {s: x for s, x in lfc.items() if abs(x) > 0.25 and s in mdg}
    if not f: print(f"{nombre:26} no genes"); return
    su = sum(1 for x in f.values() if x > 0)
    may = max(su, len(f) - su) / len(f)
    pr = sum(1 for s, x in f.items() if (mdg[s] > 0) == (x > 0)) / len(f)
    nz = {s: x for s, x in f.items() if mdg[s] != 0}
    prnz = sum(1 for s, x in nz.items() if (mdg[s] > 0) == (x > 0)) / len(nz) if nz else 0
    print(f"{nombre:26} {len(f):>7} {may*100:>9.1f}% {pr*100:>9.1f}% {prnz*100:>11.1f}% {max(may,pr)*100:>9.1f}%")

print(f"{'contraste':26} {'n genes':>7} {'mayoria':>10} {'prior':>10} {'prior(md!=0)':>12} {'LISTON':>10}")

# --- GSE120411: iPSC astrocytes, paired by donor ---
tit = [t.strip() for t in json.load(open(DET, encoding="utf-8"))["GSE120411"]["muestras"]]
cnt = GEO + "/g120411"
fich = sorted(os.listdir(cnt))
M, gref = {}, None
for fn, ti in zip(fich, tit):
    d, c = [x.strip() for x in ti.split(" - ")]
    g, v = [], []
    with ab(os.path.join(cnt, fn)) as f:
        f.readline()
        for ln in f:
            a = ln.rstrip("\n").split("\t"); g.append(a[0].split(".")[0]); v.append(float(a[1]))
    gref = gref or g
    tot = sum(v)
    M[(d.replace(" ", ""), c)] = [math.log1p(x * 1e6 / tot) for x in v]
don = sorted({d for d, _ in M})
ix, vis = [], set()
for i, e in enumerate(gref):
    s = mapa.get(e)
    if s and s in mdg and s not in vis: vis.add(s); ix.append((i, s))
for c in ["TNFa", "TNFa+IL-1b", "IL-1b", "IL-6", "FBS"]:
    pa = [d for d in don if (d, c) in M and (d, "Unstim") in M]
    informe(f"120411 {c} (astroc.)",
            {s: statistics.fmean(M[(d, c)][i] - M[(d, "Unstim")][i] for d in pa) for i, s in ix})

# --- GSE273482: THP-1 macrophages, 4 per group ---
with ab(GEO + "/GSE273482_gene_merge.txt.gz") as f:
    cab = f.readline().rstrip("\n").split("\t")[1:]
    gr = {}
    for j, m in enumerate(cab):
        k = "IL4" if "_IL4_" in m else "3F" if "_3F_" in m else "Mix" if "_Mix_" in m else "NT"
        gr.setdefault(k, []).append(j)
    F, vis = [], set()
    for ln in f:
        a = ln.rstrip("\n").split("\t"); tr = a[0].split("|")
        if len(tr) < 2 or tr[1] not in mdg or tr[1] in vis: continue
        vis.add(tr[1]); F.append((tr[1], [float(x) for x in a[1:]]))
for k, nom in [("IL4", "273482 IL-4 (THP-1)"), ("3F", "273482 IL34+MCSF+TGFb1"), ("Mix", "273482 3F+IL-4")]:
    informe(nom, {s: statistics.fmean(math.log1p(v[j]) for j in gr[k]) -
                     statistics.fmean(math.log1p(v[j]) for j in gr["NT"]) for s, v in F})

# --- GSE278224: iPSC microglia + IL-6, paired by donor ---
with ab(GEO + "/GSE278224_raw_counts.txt.gz") as f:
    cab = f.readline().rstrip("\n").split("\t")
    i_s = cab.index("hgnc_symbol")
    tcol = [i for i, c in enumerate(cab) if c.startswith("Treat ")]
    vcol = [i for i, c in enumerate(cab) if c.startswith("Veh ")]
    acc, vis = {}, set()
    for ln in f:
        a = ln.rstrip("\n").split("\t")
        if len(a) <= i_s: continue
        s = a[i_s].strip()
        if not s or s not in mdg or s in vis: continue
        vis.add(s)
        try: t = [float(a[i]) for i in tcol]; v = [float(a[i]) for i in vcol]
        except ValueError: continue
        acc[s] = statistics.fmean(math.log1p(x) for x in t) - statistics.fmean(math.log1p(x) for x in v)
informe("278224 IL-6 (microglia)", acc)
