import gzip, json, math, statistics, sys
GEO, MDGP = sys.argv[1], sys.argv[2]
mdg = json.load(open(MDGP, encoding="utf-8"))
f = gzip.open(GEO + "/GSE311382_RawCounts_iMG_IFNTreated_AllGroups.tsv.gz", "rt", encoding="utf-8", errors="replace")
cab = f.readline().rstrip("\n").split("\t")[1:]
gr = {}
for j, m in enumerate(cab):
    gr.setdefault(m.rsplit("_", 1)[0], []).append(j)
print({k: len(v) for k, v in gr.items()})
F, vis = [], set()
for ln in f:
    a = ln.rstrip("\n").split("\t")
    s = a[0].strip()
    if not s or s not in mdg or s in vis: continue
    vis.add(s)
    try: F.append((s, [float(x) for x in a[1:]]))
    except ValueError: pass
print(f"genes in the parse space: {len(F)}")
# normalizes to CPM per sample
tot = [sum(v[j] for _, v in F) for j in range(len(cab))]
print(f"\n{'contraste':22} {'n genes':>7} {'mayoria':>10} {'prior':>10} {'LISTON':>9}")
for g in ["IFNA", "IFNB", "IFNG"]:
    d = {}
    for s, v in F:
        a = statistics.fmean(math.log1p(v[j] * 1e6 / tot[j]) for j in gr[g])
        b = statistics.fmean(math.log1p(v[j] * 1e6 / tot[j]) for j in gr["Control"])
        if abs(a - b) > 0.25: d[s] = a - b
    su = sum(1 for x in d.values() if x > 0)
    may = max(su, len(d) - su) / len(d)
    pr = sum(1 for s, x in d.items() if (mdg[s] > 0) == (x > 0)) / len(d)
    print(f"{g:22} {len(d):>7} {may*100:>9.1f}% {pr*100:>9.1f}% {max(may,pr)*100:>8.1f}%")
