#!/usr/bin/env python3
"""
VOB-Bench (Virtual Organ-Brain Benchmark) Aggregate Zero-Shot Medal Scorer.

Tally rule across all 9 strictly zero-shot benchmark tables (Tables 4-12),
open-weight Foundation Models only (one primary entry per model per table):
  - 1st place (\\rkone, red):   +3 pts
  - 2nd place (\\rktwo, blue):  +2 pts
  - 3rd place (\\rkthree, green): +1 pt
"""
import argparse
import json
import os
import re
from collections import defaultdict

TABLES = [
    "tab_integration.tex",
    "tab_annotation.tex",
    "tab_biomarker.tex",
    "tab_anatomy.tex",
    "tab_spatial_tissue.tex",
    "tab_trajectory.tex",
    "tab_col_interp.tex",
    "tab_col_extrap.tex",
    "tab_ccc_grn.tex",
]

NON_FM_EXACT = {
    "pca", "harmony", "scvi", "log-norm", "gene mean", "knn", "tangram", "gimvi",
    "celltypist", "mapmycells", "sctab", "sctype", "oracle", "random", "spage",
}


def canonicalize(raw: str):
    lm = re.search(r"\\instlogo\{([^}]+)\}", raw)
    logo = lm.group(1) if lm else None
    s = re.sub(r"\\rowcolor\{[^}]+\}", "", raw)
    s = re.sub(r"\\textcolor\{[^}]+\}", "", s)
    s = re.sub(r"\\instlogo\{[^}]+\}", "", s)
    s = re.sub(r"\\cite\{[^}]+\}", "", s)
    s = re.sub(r"\\textbf\{([^}]+)\}", r"\1", s)
    s = re.sub(r"\\emph\{([^}]+)\}", r"\1", s)
    s = re.sub(r"\\texttt\{([^}]+)\}", r"\1", s)
    s = re.sub(r"\\textsuperscript\{[^}]+\}", "", s)
    s = re.sub(r"\$[^$]+\$", "", s)
    s = re.sub(r"\\[a-zA-Z]+\s*", "", s)
    s = s.replace("{", "").replace("}", "").replace("~", " ").strip()
    s = re.sub(r"\s+", " ", s)
    s = re.sub(r"\s*[*†‡§]+$", "", s).strip()

    low = s.lower()
    if any(low.startswith(nf) for nf in NON_FM_EXACT):
        return None, None
    if "novabrain" in low:
        if "raw" in low and "+h" not in low and "harmony" not in low:
            return "NovaBrain_RAW_SECONDARY", "ours"
        return "NovaBrain", "ours"

    rules = [
        ("bmfm-rna (bert", "BMFM-RNA (BERT-110M)"),
        ("bmfm-rna (llama", "BMFM-RNA (LLaMA-47M)"),
        ("tahoe-x1 (3b", "Tahoe-x1 (3B)"),
        ("tahoe-x1 (1b", "Tahoe-x1 (1B)"),
        ("tahoe-x1 (70m", "Tahoe-x1 (70M)"),
        ("stack (large", "Stack (Large)"),
        ("stack (base", "Stack (Base)"),
        ("scgpt-spatial", "scGPT-spatial"),
        ("scgpt (human", "scGPT (Human)"),
        ("scgpt (brain", "scGPT (Brain)"),
        ("scfoundation", "scFoundation"),
        ("scelltransformer", "sCellTransformer"),
        ("novae (brain", "Novae (Brain)"),
        ("novae (human", "Novae (Human)"),
        ("sccello", "scCello"),
        ("state", "State"),
        ("scprint-2", "scPRINT-2"),
        ("brainbeacon", "BrainBeacon"),
        ("transcriptformer", "TranscriptFormer"),
        ("cellwhisperer", "CellWhisperer"),
        ("stofm", "SToFM"),
        ("uce (33l", "UCE (33L)"),
        ("uce (4l", "UCE (4L)"),
        ("tgpt", "tGPT"),
        ("scimilarity", "SCimilarity"),
        ("scconcept", "scConcept"),
    ]
    for pref, canon in rules:
        if low.startswith(pref):
            return canon, logo
    return s, logo


def tally(tex_dir: str):
    scores = defaultdict(lambda: [0, 0, 0, 0])
    logos = {}
    for tf in TABLES:
        p = os.path.join(tex_dir, tf)
        if not os.path.exists(p):
            continue
        table_seen_nb = False
        nb_raw_pts = None
        for line in open(p):
            if "&" not in line or "\\\\" not in line:
                continue
            if "\\rkone" not in line and "\\rktwo" not in line and "\\rkthree" not in line:
                continue
            col0 = line.split("&")[0]
            name, logo = canonicalize(col0)
            if not name:
                continue
            n1 = len(re.findall(r"\\rkone\{", line))
            n2 = len(re.findall(r"\\rktwo\{", line))
            n3 = len(re.findall(r"\\rkthree\{", line))
            pts = 3 * n1 + 2 * n2 + 1 * n3
            if name == "NovaBrain_RAW_SECONDARY":
                nb_raw_pts = (pts, n1, n2, n3)
                continue
            if name == "NovaBrain":
                table_seen_nb = True
            scores[name][0] += pts
            scores[name][1] += n1
            scores[name][2] += n2
            scores[name][3] += n3
            if logo and name not in logos:
                logos[name] = logo
        if not table_seen_nb and nb_raw_pts:
            for k in range(4):
                scores["NovaBrain"][k] += nb_raw_pts[k]
            logos["NovaBrain"] = "ours"

    ranked = sorted(scores.items(), key=lambda x: (-x[1][0], -x[1][1], -x[1][2], x[0]))
    return [
        {"rank": i, "model": m, "score": pts, "first": n1, "second": n2, "third": n3, "logo": logos.get(m, "")}
        for i, (m, (pts, n1, n2, n3)) in enumerate(ranked, 1)
    ]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tex-dir", required=True, help="Directory containing NovaBrain tab_*.tex files")
    ap.add_argument("--out-json", default="", help="Optional path to save JSON leaderboard")
    args = ap.parse_args()
    rows = tally(args.tex_dir)
    for r in rows:
        print(f"{r['rank']:2d}. {r['model']:22s} | {r['score']:3d} pts (1st={r['first']:2d}, 2nd={r['second']:2d}, 3rd={r['third']:2d})")
    if args.out_json:
        with open(args.out_json, "w") as f:
            json.dump(rows, f, indent=2)


if __name__ == "__main__":
    main()
