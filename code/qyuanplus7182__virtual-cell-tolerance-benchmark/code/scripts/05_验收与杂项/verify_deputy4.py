# -*- coding: utf-8 -*-
"""验收第三单: PMID + GEO + NCT 批量核验。"""
import json
import urllib.parse
import urllib.request

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"

# ---- PMIDs (第三单全部) ----
PM = ["39781544", "37086265", "41309663", "42148795", "27140416",
      "35266275", "29706538", "42919924", "39596199", "41168880",
      "37267953", "25754370", "39402753", "26711051", "40437670",
      "39772754", "26147250", "35032339", "23521863", "32332723"]
url = (f"{EUTILS}esummary.fcgi?db=pubmed&id=" + ",".join(PM) +
       "&retmode=json")
with urllib.request.urlopen(url, timeout=40) as r:
    d = json.loads(r.read().decode())
res = d.get("result", {})
ok = 0
for pm in PM:
    info = res.get(pm)
    if not info:
        print(f"PMID {pm:9s} ❌")
        continue
    ok += 1
    print(f"PMID {pm:9s} ✅ {(info.get('pubdate') or '')[:4]} "
          f"{info.get('source','')}: {info.get('title','')[:70]}")
print(f"PMID: {ok}/{len(PM)} 真\n")

# ---- GEO ----
GSE = ["GSE173879", "GSE226225", "GSE297559", "GSE292762", "GSE63577",
       "GSE139563", "GSE98448", "GSE305898", "GSE246425", "GSE212496",
       "GSE297990", "GSE162921", "GSE49863", "GSE33612"]
term = urllib.parse.quote(" OR ".join(GSE))
with urllib.request.urlopen(
        f"{EUTILS}esearch.fcgi?db=gds&term={term}&retmax=100",
        timeout=30) as r:
    body = r.read().decode()
import re
n = len(re.findall(r"<Id>", body))
print(f"GEO esearch命中: {n} 条 / {len(GSE)} 个GSE(≥14即全部存在)")

# ---- NCT ----
NCT = ["NCT02874989", "NCT04313634", "NCT02848131", "NCT02652052",
       "NCT04063124", "NCT03222609", "NCT06431932", "NCT07676435",
       "NCT07871162", "NCT04210986", "NCT03675724", "NCT04488601",
       "NCT04742777", "NCT05414292", "NCT06592859", "NCT06459310",
       "NCT03451006"]
q = urllib.parse.quote(",".join(NCT))
u = (f"https://clinicaltrials.gov/api/v2/studies?filter.ids={q}"
     f"&fields=NCTId,BriefTitle,OverallStatus&pageSize=50")
try:
    with urllib.request.urlopen(u, timeout=40) as r:
        d2 = json.loads(r.read().decode())
    found = {}
    for st in d2.get("studies", []):
        p = st.get("protocolSection", {})
        found[p.get("identificationModule", {}).get("nctId")] = (
            p.get("statusModule", {}).get("overallStatus", "?"))
    print(f"\nNCT: API返回{len(found)}/{len(NCT)}")
    for nct in NCT:
        print(f"  {nct} {'✅' if nct in found else '❌'} "
              f"[{found.get(nct,'—')}]")
except Exception as e:
    print(f"NCT核验失败: {type(e).__name__} {str(e)[:120]}")
