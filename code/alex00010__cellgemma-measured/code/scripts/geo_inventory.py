"""GEO inventory: differential expression tables of cytokines in human microglia / astrocytes.

It executes nothing foreign; it only queries E-utilities and saves JSON.
"""
import json, re, sys, time, urllib.parse, urllib.request

E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
UA = "geo-inventory-script/1.0"


def get(url):
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    for intento in range(4):
        try:
            with urllib.request.urlopen(req, timeout=90) as r:
                return r.read().decode("utf-8", "replace")
        except Exception as e:
            if intento == 3:
                raise
            time.sleep(2 + 3 * intento)


def esearch(term, retmax=60):
    u = f"{E}/esearch.fcgi?db=gds&retmax={retmax}&retmode=json&term=" + urllib.parse.quote(term)
    d = json.loads(get(u))
    return d["esearchresult"].get("idlist", [])


def esummary(ids):
    if not ids:
        return {}
    u = f"{E}/esummary.fcgi?db=gds&retmode=json&id=" + ",".join(ids)
    d = json.loads(get(u))
    return d.get("result", {})


CITOCINAS = {
    "TNF": '("TNF-alpha"[All Fields] OR TNFa[All Fields] OR "tumor necrosis factor"[All Fields])',
    "IL1B": '("IL-1beta"[All Fields] OR IL1B[All Fields] OR "interleukin-1 beta"[All Fields])',
    "IL4": '("IL-4"[All Fields] OR IL4[All Fields] OR "interleukin-4"[All Fields])',
    "IL10": '("IL-10"[All Fields] OR IL10[All Fields] OR "interleukin-10"[All Fields])',
    "TGFB1": '("TGF-beta"[All Fields] OR TGFB1[All Fields] OR "transforming growth factor beta"[All Fields])',
    "IFNG": '("IFN-gamma"[All Fields] OR IFNG[All Fields] OR "interferon gamma"[All Fields])',
}

CELULAS = {
    "microglia": '(microglia[All Fields] OR microglial[All Fields] OR iMGL[All Fields] OR HMC3[All Fields])',
    "astrocito": '(astrocyte[All Fields] OR astrocytes[All Fields] OR astroglia[All Fields])',
}

BASE = 'AND "Homo sapiens"[Organism] AND gse[Entry Type]'

filas = []
vistos = {}
for cname, cq in CITOCINAS.items():
    for tname, tq in CELULAS.items():
        term = f"{cq} AND {tq} {BASE}"
        ids = esearch(term)
        print(f"{cname:6} x {tname:10} -> {len(ids)} ids", file=sys.stderr)
        res = esummary(ids)
        for uid in ids:
            it = res.get(uid)
            if not isinstance(it, dict):
                continue
            acc = it.get("accession", "")
            if acc in vistos:
                vistos[acc]["pares"].append(f"{cname}/{tname}")
                continue
            fila = {
                "gse": acc,
                "titulo": it.get("title", ""),
                "resumen": (it.get("summary", "") or "")[:900],
                "tipo": it.get("gdstype", ""),
                "n": it.get("n_samples"),
                "fecha": it.get("pdat", ""),
                "supp": it.get("suppfile", ""),
                "taxon": it.get("taxon", ""),
                "pares": [f"{cname}/{tname}"],
            }
            vistos[acc] = fila
            filas.append(fila)
        time.sleep(0.4)

json.dump(filas, open(sys.argv[1], "w", encoding="utf-8"), ensure_ascii=False, indent=1)
print(f"\n{len(filas)} unique GSEs saved", file=sys.stderr)
