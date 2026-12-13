# -*- coding: utf-8 -*-
"""验收第二单: PMID批量核验 + NCT号核验(ClinicalTrials.gov API v2)。"""
import json
import urllib.parse
import urllib.request

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"

PM = ["22790384", "30944247", "32761753", "21925473", "22508931",
      "34861509", "32117306", "24700119", "28255204", "23244718",
      "39766196", "38566992", "16120857", "22992146", "22118788",
      "32768592", "22156196", "31715056", "39731908", "33332922",
      "28222739", "24550909", "36109504"]

url = (f"{EUTILS}esummary.fcgi?db=pubmed&id=" + ",".join(PM) +
       "&retmode=json")
with urllib.request.urlopen(url, timeout=40) as r:
    d = json.loads(r.read().decode())
res = d.get("result", {})
ok = bad = 0
for pm in PM:
    info = res.get(pm)
    if not info:
        print(f"PMID {pm:9s} ❌ 不存在")
        bad += 1
        continue
    title = info.get("title", "")[:85]
    yr = (info.get("pubdate", "") or "")[:4]
    ok += 1
    print(f"PMID {pm:9s} ✅ {yr} {title}")
print(f"\nPMID核验: {ok}真 / {bad}假")

NCT = ["NCT02129881", "NCT06478017", "NCT00497757", "NCT00359658",
       "NCT03330795", "NCT02217410", "NCT03663335", "NCT03781414",
       "NCT05027906", "NCT05983770", "NCT02739412", "NCT02949492",
       "NCT02166177", "NCT02474199", "NCT05234190", "NCT03198234",
       "NCT04640987", "NCT04374877", "NCT05589909"]
q = urllib.parse.quote(",".join(NCT))
u = (f"https://clinicaltrials.gov/api/v2/studies?filter.ids={q}"
     f"&fields=NCTId,BriefTitle,OverallStatus&pageSize=50")
try:
    with urllib.request.urlopen(u, timeout=40) as r:
        d = json.loads(r.read().decode())
    found = {}
    for st in d.get("studies", []):
        p = st.get("protocolSection", {})
        idm = p.get("identificationModule", {})
        stt = p.get("statusModule", {})
        found[idm.get("nctId")] = (
            stt.get("overallStatus", "?"),
            (idm.get("briefTitle", "") or "")[:70])
    print(f"\nNCT核验: API返回{len(found)}/{len(NCT)}")
    for n in NCT:
        if n in found:
            print(f"{n} ✅ [{found[n][0]}] {found[n][1]}")
        else:
            print(f"{n} ❌ API未返回")
except Exception as e:
    print(f"NCT核验失败: {type(e).__name__} {str(e)[:150]}")
