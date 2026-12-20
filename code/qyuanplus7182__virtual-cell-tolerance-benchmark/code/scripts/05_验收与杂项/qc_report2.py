# -*- coding: utf-8 -*-
"""报告质检: 页数/文本抽样/关键数字在位。"""
import os

from pypdf import PdfReader

# QC target: override via VCTB_REPORT_PDF or edit this default.
P = os.environ.get("VCTB_REPORT_PDF",
                   os.path.join("reports", "虚拟细胞耐受筛选研究报告_v2.pdf"))
r = PdfReader(P)
n = len(r.pages)
print("pages:", n)
allt = "".join((p.extract_text() or "") for p in r.pages)
checks = ["六次自我修正", "组合实验轮", "平台边界", "+0.307",
          "0.112", "1.156", "GBP1", "髓系清扫", "B 细胞耐受程序证伪",
          "IL-27", "DMF", "盲测", "GSE224445", "不可临床", "MZB1",
          "BANK1", "anti-interferonomic", "NMN", "IDO1",
          "12-11→12-16"]
missing = [c for c in checks if c not in allt]
print("关键词缺失:", missing if missing else "无——全部在位")
print("总字符:", len(allt))
first = r.pages[0].extract_text()[:120].replace("\n", " ")
print("首页开头:", first)
