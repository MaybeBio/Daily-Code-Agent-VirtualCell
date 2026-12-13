# -*- coding: utf-8 -*-
"""验收副agent成果: 抽查GEO号与关键PMID是否真实存在且标题相符。"""
import re
import urllib.request

UA = {"User-Agent": "Mozilla/5.0 (Windows NT 10.0; Win64; x64)"}

CHECKS = [
    # (类型, 标识, 期望标题关键词)
    ("GEO", "GSE224445", ["224445", "Bae"]),
    ("GEO", "GSE47755", ["47755"]),
    ("GEO", "GSE22229", ["22229"]),
    ("GEO", "GSE94557", ["94557"]),
    ("PM", "22790384", ["27", "IL-27", "cardiac"]),
    ("PM", "9003465", ["bestatin", "marrow"]),
    ("PM", "34426023", ["dimethyl fumarate", "ischemia", "Nrf2"]),
    ("PM", "14764663", ["IL-26", "receptor"]),
    ("PM", "32511271", ["dimethyl fumarate", "macrophage"]),
    ("PM", "36482709", ["ferroptosis", "ischemia"]),
]

for kind, acc, kws in CHECKS:
    if kind == "GEO":
        url = f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={acc}"
    else:
        url = f"https://pubmed.ncbi.nlm.nih.gov/{acc}/"
    try:
        req = urllib.request.Request(url, headers=UA)
        with urllib.request.urlopen(req, timeout=25) as r:
            html = r.read(60000).decode("utf-8", "replace")
        m = re.search(r"<title>(.*?)</title>", html, re.S | re.I)
        title = (m.group(1).strip()[:110] if m else "?")
        low = html.lower()
        hits = [k for k in kws if k.lower() in low]
        print(f"{acc:10s} HTTP{r.status}  标题含关键词{len(hits)}/{len(kws)}"
              f" {hits}\n           {title}")
    except Exception as e:
        print(f"{acc:10s} FAIL {type(e).__name__}: {str(e)[:80]}")
