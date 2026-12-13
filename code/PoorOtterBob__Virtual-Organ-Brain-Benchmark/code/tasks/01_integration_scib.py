"""Live parts-weighted collector for all 13 new 2025-2026 zero-shot models (Table 3 & Table 4)."""
import glob, json, os
import pandas as pd

MODELS = [
    ("CellGemma-E4B",        "CellGemma-E4B+Harmony",        "ccellgemma",     "ccellgemma",     None),
    ("scGPT-spatial",        "scGPT-spatial+Harmony",        "cscgpt_spatial", "cscgpt_spatial", None),
    ("SToFM",                "SToFM+Harmony",                "cstofm",         "cstofm",         None),
    ("sCellTransformer",     "sCellTransformer+Harmony",     "csct",           "csct",           None),
    ("BrainBeacon",          "BrainBeacon+Harmony",          "cbrainbeacon",   "cbrainbeacon",   None),
    ("BMFM-RNA-BERT-110M",   "BMFM-RNA-BERT-110M+Harmony",   "cbmfm_bert",     "cbmfm_bert",     "ann_bmfm_bert"),
    ("BMFM-RNA-LLaMA-47M",   "BMFM-RNA-LLaMA-47M+Harmony",   "cbmfm_llama",    "cbmfm_llama",    "ann_bmfm_llama"),
    ("CellFM-800M",          "CellFM-800M+Harmony",          "ccellfm",        "ccellfm",        None),
    ("GeneCompass",          "GeneCompass+Harmony",          "cgenecompass",   "cgenecompass",   None),
    ("C2S-Pythia-410M",      "C2S-Pythia-410M+Harmony",      "cc2s",           "cc2s",           None),
    ("TranscriptFormer",     "TranscriptFormer+Harmony",     "ctranscriptformer",       "ctranscriptformer",       None),
    ("scLDM-Census-270M",    "scLDM-Census-270M+Harmony",    "cscldm",         "cscldm",         None),
    ("AIDO.Cell-100M",       "AIDO.Cell-100M+Harmony",       "caido",          "caido",          None),
    ("CellFM-80M",           "CellFM-80M+Harmony",           "ccellfm80m",     "ccellfm80m",     None),
    ("Tahoe-x1-70M",         "Tahoe-x1-70M+Harmony",         "ctahoex1_70m",   "ctahoex1_70m",   None),
    ("Tahoe-x1-1B",          "Tahoe-x1-1B+Harmony",          "ctahoex1_1b",    "ctahoex1_1b",    None),
    ("Tahoe-x1-3B",          "Tahoe-x1-3B+Harmony",          "ctahoex1_3b",    "ctahoex1_3b",    None),
    ("GenePT",               "GenePT+Harmony",               "cgenept",        "cgenept",        None),
    ("xVERSE",               "xVERSE+Harmony",               "cxverse",        "cxverse",        None),
    ("GB.Cell-3M",           "GB.Cell-3M+Harmony",           "cgbcell_3m",     "cgbcell_3m",     None),
    ("GB.Cell-10M",          "GB.Cell-10M+Harmony",          "cgbcell_10m",    "cgbcell_10m",    None),
    ("C2S-Pythia-1B",        "C2S-Pythia-1B+Harmony",        "cc2s_1b",        "cc2s_1b",        None),
    ("Geneformer-V2-104M",   "Geneformer-V2-104M+Harmony",   "cgeneformer104m","cgeneformer104m",None),
    ("CellVQ",               "CellVQ+Harmony",               "ccellvq",        "ccellvq",        None),
    ("Precious3GPT",         "Precious3GPT+Harmony",         "cp3gpt",         "cp3gpt",         None),
    ("scTour",               "scTour",                       "csctour",        "csctour",        None),
    ("UCE-4L",               "UCE-4L+Harmony",               "cuce4l",         "cuce4l",         None),
    ("scPRINT-v1",           "scPRINT-v1+Harmony",           "cscprint1",      "cscprint1",      None),
    ("scBERT",               "scBERT+Harmony",               "cscbert",        "cscbert",        None),
    ("CellPLM",              "CellPLM+Harmony",              "ccellplm",       "ccellplm",       None),
]

O = "/data2/brainwm/bench_final/"

def read_int(coh, stem, disp):
    cand = sorted(glob.glob(f"{O}zs_int_{coh}_{stem}")) + sorted(glob.glob(f"{O}zs_int_{coh}_{stem}_[0-9]"))
    tot = {"Integration bio": 0.0, "Integration batch": 0.0, "Integration total": 0.0}
    parts = 0
    for d in cand:
        sc = d + "/summary.csv"
        rj = d + "/results.json"
        if not os.path.exists(sc):
            continue
        s = pd.read_csv(sc, index_col=0)
        if disp in s.index:
            disp_use = disp
        else:
            last = s.index[-1]
            if last != "PCA (unintegrated)" and not last.startswith("LogReg") and not last.startswith("XGBoost"):
                disp_use = last
            else:
                continue
        p = json.load(open(rj)).get("integration_subsets", {}).get("parts", 1) if os.path.exists(rj) else 1
        for k in tot:
            tot[k] += float(s.loc[disp_use, k]) * p
        parts += p
    if parts == 0:
        return None
    return (tot["Integration bio"] / parts, tot["Integration batch"] / parts, tot["Integration total"] / parts, parts)

hdr = f"{'Model':<22s} | {'BGI Raw (B/Bt/T, p)':<26s} | {'BGI +Harm (B/Bt/T, p)':<26s} | {'MER Raw (B/Bt/T)':<20s} | {'MER +Harm (B/Bt/T)':<20s}"
print("=== TABLE 3 PROGRESS (17 NEW 2025-2026 MODELS) ===")
print(hdr)
print("-" * len(hdr))
for draw, dharm, mstem, bstem, _ in MODELS:
    h_mstem = "h_" + mstem[1:] if mstem.startswith("c") else "h_" + mstem
    h_bstem = "h_" + bstem[1:] if bstem.startswith("c") else "h_" + bstem
    br = read_int("bgi", bstem, draw)
    bh = read_int("bgi", h_bstem, dharm)
    mr = read_int("mer", mstem, draw)
    mh = read_int("mer", h_mstem, dharm)
    fmt_b = lambda x: f"{x[0]:.3f}/{x[1]:.3f}/{x[2]:.3f} ({x[3]}p)" if x else "---"
    fmt_m = lambda x: f"{x[0]:.3f}/{x[1]:.3f}/{x[2]:.3f}" if x else "---"
    print(f"{draw:<22s} | {fmt_b(br):<26s} | {fmt_b(bh):<26s} | {fmt_m(mr):<20s} | {fmt_m(mh):<20s}")

print("\n=== TABLE 4 PROGRESS (NEW STRICT OPEN-VOCAB ANNOTATORS) ===")
for draw, _, _, _, astem in MODELS:
    if not astem:
        continue
    for coh in ("bgi", "mer"):
        sc = f"{O}zs_ann_{coh}_{astem}/summary.csv"
        if os.path.exists(sc):
            s = pd.read_csv(sc, index_col=0)
            r = s.iloc[0]
            print(f"{draw:<22s} [{coh.upper()}] Acc={r['Cell type fine acc']:.4f} Prec={r['Cell type fine precision']:.4f} Rec={r['Cell type fine recall']:.4f} MF1={r['Cell type fine macro-F1']:.4f} WF1={r['Cell type fine weighted-F1']:.4f}")
        else:
            print(f"{draw:<22s} [{coh.upper()}] pending")
