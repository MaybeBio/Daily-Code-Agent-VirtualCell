# -*- coding: utf-8 -*-
"""验收v2: 走NCBI官方E-utilities API核验GEO号与PMID的真实标题。"""
import json
import urllib.parse
import urllib.request

UA = {"User-Agent": "verify-script/0.1"}

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"

GSE = ["GSE224445", "GSE47755", "GSE22229", "GSE94557", "GSE11881",
       "GSE28842", "GSE30886", "GSE5967", "GSE87301", "GSE2445",
       "GSE46102", "GSE230650", "GSE230651", "GSE217762"]
PM = ["22790384", "9003465", "34426023", "14764663", "32511271",
      "36482709", "19625647", "25842911", "6871856", "1912367",
      "23630250", "19668220", "18483078", "26202572", "25786689",
      "28008806", "15178681", "23927662", "38945373", "31981960",
      "34751118", "1717027", "1912365", "35241519", "27344955",
      "40276760"]

print("== GEO esearch(存在性) ==")
term = urllib.parse.quote(" OR ".join(GSE))
with urllib.request.urlopen(
        f"{EUTILS}esearch.fcgi?db=gds&term={term}&retmax=50",
        timeout=30) as r:
    import re as _re
    ids = _re.findall(r"<Id>(\d+)</Id>", r.read().decode())
print(f"esearch命中: {len(ids)} 条(14个GSE中)")

print("\n== PubMed esummary(标题核对) ==")
url = (f"{EUTILS}esummary.fcgi?db=pubmed&id=" + ",".join(PM) +
       "&retmode=json")
with urllib.request.urlopen(url, timeout=40) as r:
    d = json.loads(r.read().decode())
res = d.get("result", {})
for pm in PM:
    info = res.get(pm)
    if not info:
        print(f"PMID {pm:9s} ❌ 不存在")
        continue
    title = info.get("title", "")[:90]
    src = info.get("source", "")
    yr = (info.get("pubdate", "") or "")[:4]
    print(f"PMID {pm:9s} ✅ {yr} {src}: {title}")
