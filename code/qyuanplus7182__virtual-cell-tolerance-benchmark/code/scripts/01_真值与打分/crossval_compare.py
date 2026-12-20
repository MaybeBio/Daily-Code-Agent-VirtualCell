# -*- coding: utf-8 -*-


"""CellGemma vs OrbitCell 交叉对账: 同一程序基因集在两边榜单的表现。"""
import gzip
import json
import os

# --- portable path configuration (2026-12-12) ---
# Workstation absolute paths were parameterized; set these env vars
# to re-run against local originals. Defaults are neutral placeholders.
LOCAL_RUNTIME = os.environ.get("VCTB_LOCAL_RUNTIME", "./local_runtime")
CR = LOCAL_RUNTIME
OC = os.path.join(CR, "orbitcell_crossval")
TOPN = 50

# ---- OrbitCell 两跑 ----
def oc_lists(name):
    d = json.load(open(os.path.join(OC, name + ".json"), encoding="utf-8"))
    up = [g["symbol"] for g in d["top_upregulated"]][:TOPN]
    dn = [g["symbol"] for g in d["top_downregulated"]][:TOPN]
    return up, dn, d["summary"]

# ---- CellGemma 三方存档 ----
cg = json.load(open(os.path.join(CR, "triple_analysis.json"), encoding="utf-8"))
def cg_lists(cond):
    return cg[cond]["up"][:TOPN], cg[cond]["down"][:TOPN]

# ---- vocab 面板成员检查(自动 gzip/zstd) ----
vp = os.path.join(OC, "vocab_mrna.json")
raw = open(vp, "rb").read()
if raw[:2] == b"\x1f\x8b":
    raw = gzip.decompress(raw)
elif raw[:4] == b"\x28\xb5\x2f\xfd":
    from compression import zstd as _zstd
    raw = _zstd.decompress(raw)
vocab = json.loads(raw.decode("utf-8", "replace"))
symbols = set()
def collect(o):
    if isinstance(o, dict):
        for k, v in o.items():
            if isinstance(v, list):
                collect(v)
            elif isinstance(k, str) and k.isupper() and len(k) > 2 and "-" not in k:
                pass
        for v in o.values():
            if isinstance(v, list):
                for it in v:
                    if isinstance(it, str):
                        symbols.add(it)
    elif isinstance(o, list):
        for it in o:
            if isinstance(it, str):
                symbols.add(it)
collect(vocab)
symbols = {s for s in symbols if s and not s.startswith("ENSG")}
print(f"vocab parsed: {len(symbols)} symbols, first10={sorted(symbols)[:10]}")

KEYGENES = ["MZB1", "CD79A", "VPREB3", "CD79B", "STAT1", "HLA-DRB1",
            "HLA-DRA", "CD74", "CXCL9", "CXCL10", "CXCL11", "GBP1",
            "GBP5", "ISG15", "MX1", "OAS1", "RSAD2", "IFIT3", "IDO1",
            "F13A1", "CR1", "CD163", "LYZ", "NKG7", "CTSS", "TYROBP",
            "SLC7A11", "HMOX1", "GCLC", "AOAH"]
print("\n== OrbitCell 1324面板 含关键基因? ==")
missing = [g for g in KEYGENES if g not in symbols]
present = [g for g in KEYGENES if g in symbols]
print("在面板:", present)
print("不在面板:", missing)

# ---- 程序基因集 ----
PROGS = {
    "IFNG核心ISG": {"GBP1", "GBP2", "GBP4", "GBP5", "IFIT1", "IFIT2", "IFIT3",
                "ISG15", "MX1", "MX2", "OAS1", "OAS2", "OAS3", "OASL",
                "RSAD2", "STAT1", "STAT2", "IRF7", "IFI6", "IFI27", "IFI35"},
    "MHC-II呈递": {"CD74", "HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DQA1",
               "HLA-DPB1", "CIITA", "TAP1", "TAP2", "CALR"},
    "趋化警报": {"CXCL9", "CXCL10", "CXCL11", "CCL8"},
    "IDO/色氨酸": {"IDO1", "KYNU", "WARS1"},
    "B细胞耐受": {"MZB1", "CD79A", "CD79B", "VPREB3", "TCL1A", "BANK1",
              "FCRLA", "CD27", "CD72", "POU2AF1"},
    "髓系耐受开关": {"F13A1", "CR1", "CD163", "MS4A4A", "MS4A6A", "GPNMB",
               "CD36", "DAB2", "MRC1", "STAB1", "LGMN", "AOAH"},
    "髓系杀伤": {"LYZ", "NKG7", "CTSS", "HCK", "TYROBP", "MPEG1", "IFI30",
             "NCF2", "CYBB", "LYST"},
    "抗氧化/应激": {"SLC7A11", "GCLC", "GCLM", "HMOX1", "NUPR1", "DUSP4"},
}

def rank_of(lst, g):
    try:
        return lst.index(g) + 1
    except ValueError:
        return None

def prog_score(tag, up, dn):
    print(f"\n--- {tag} (top{TOPN}) ---")
    for pname, genes in PROGS.items():
        up_hits = sorted([(g, rank_of(up, g)) for g in genes if rank_of(up, g)])
        dn_hits = sorted([(g, rank_of(dn, g)) for g in genes if rank_of(dn, g)])
        panel_note = ""
        if pname in ("B细胞耐受",) and not symbols:
            panel_note = ""
        print(f"  {pname:10s} UP{len(up_hits):2d}{[f'{g}#{r}' for g,r in up_hits[:6]]}"
              f"  DOWN{len(dn_hits):2d}{[f'{g}#{r}' for g,r in dn_hits[:6]]}")

print("\n" + "=" * 70)
print("== CellGemma(parse/pbmc3k, 16459基因) ==")
for cond in ["IFNG", "IL10", "COMBO"]:
    u, d = cg_lists(cond)
    prog_score("CellGemma " + cond, u, d)

print("\n" + "=" * 70)
print("== OrbitCell(pbmc预设, 1324基因) ==")
for name in ["IFNG_single_pbmc", "IL10_single_pbmc", "IFNG_IL10_combo_pbmc"]:
    u, d, s = oc_lists(name)
    print(f"\n[summary] delta_l2={s['delta_l2']} max_up={s['delta_max_up']} "
          f"max_down={s['delta_max_down']} viability={s['viability_mean']}")
    prog_score("OrbitCell " + name, u, d)

# ---- 交集检验 ----
print("\n" + "=" * 70)
print("== Top50 交集 (Up∩Up / Down∩Down) ==")
for name in ["IFNG_single_pbmc", "IL10_single_pbmc", "IFNG_IL10_combo_pbmc"]:
    ou, od, _ = oc_lists(name)
    if "IL10_single" in name:
        cond = "IL10"
    elif "IFNG_single" in name:
        cond = "IFNG"
    else:
        cond = "COMBO"
    cu, cd = cg_lists(cond)
    print(f"{cond}: up∩={len(set(ou) & set(cu))}/50 {sorted(set(ou) & set(cu))[:12]}")
    print(f"{'':7s}down∩={len(set(od) & set(cd))}/50 {sorted(set(od) & set(cd))[:12]}")

# ---- OrbitCell 内部三方: COMBO 到底跟随谁 ----
print("\n" + "=" * 70)
print("== OrbitCell 内部: COMBO 与两个单药的 gene 级方向一致性(top50并集上) ==")
iu, idn, _ = oc_lists("IFNG_single_pbmc")
lu, ldn, _ = oc_lists("IL10_single_pbmc")
cou, cdn, _ = oc_lists("IFNG_IL10_combo_pbmc")
inter = set(iu + idn) | set(lu + ldn)
agree_ifng = agree_il10 = 0
for g in inter:
    s_ifng = 1 if g in iu else (-1 if g in idn else 0)
    s_il10 = 1 if g in lu else (-1 if g in ldn else 0)
    s_combo = 1 if g in cou else (-1 if g in cdn else 0)
    if s_ifng and s_combo == s_ifng:
        agree_ifng += 1
    if s_il10 and s_combo == s_il10:
        agree_il10 += 1
print(f"IFNG单药方向被COMBO保留: {agree_ifng}/{len([g for g in inter if g in iu or g in idn])}")
print(f"IL10单药方向被COMBO保留: {agree_il10}/{len([g for g in inter if g in lu or g in ldn])}")
flip = [g for g in iu if g in cdn]
print(f"IFNG单药UP→COMBO变DOWN(被IL10翻转): {len(flip)} {sorted(flip)}")
kept = [g for g in iu if g in cou]
print(f"IFNG单药UP→COMBO仍UP(存活): {len(kept)} {sorted(kept)}")

# ---- 关键锚点基因跨模型位置 ----
print("\n== 锚点基因位置对照( None=未进Top50 ) ==")
anchors = ["MZB1", "CD79A", "VPREB3", "CD74", "STAT1", "CXCL9", "CXCL10",
           "GBP1", "ISG15", "RSAD2", "IDO1", "F13A1", "CR1", "CD163", "LYZ"]
for g in anchors:
    cu, cd = cg_lists("IL10"); ou, od, _ = oc_lists("IL10_single_pbmc")
    cu2, cd2 = cg_lists("COMBO"); ou2, od2, _ = oc_lists("IFNG_IL10_combo_pbmc")
    print(f"{g:8s} IL10: CG up{rank_of(cu,g) or '-'} dn{rank_of(cd,g) or '-'} | "
          f"OC up{rank_of(ou,g) or '-'} dn{rank_of(od,g) or '-'} || "
          f"COMBO: CG up{rank_of(cu2,g) or '-'} dn{rank_of(cd2,g) or '-'} | "
          f"OC up{rank_of(ou2,g) or '-'} dn{rank_of(od2,g) or '-'}")
