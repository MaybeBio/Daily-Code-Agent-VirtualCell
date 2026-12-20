"""Packet C (Finn): functional theme coverage of a submission, from a fixed theme list.

    python src/73_theme_coverage.py out/submission.csv out/variants/submission_S2.csv [...]

Themes: ref/ibd_themes.csv (theme, symbol, basis). Seven themes from the Sub 2 plan's open question
(epithelial barrier, autophagy/NOD2, IL-23/Th17, TNF/NF-kB, JAK-STAT, trafficking, fibrosis/ECM)
plus innate/complement, which the Sub 2 rationale notes use. Lists were written from IBD biology
(GWAS loci, approved / trial drug targets, core pathway members) before counting, not fitted to
our list. A gene may sit in more than one theme (e.g. STAT3, TYK2, JAK2 in IL-23/Th17 and JAK-STAT).
Prints, per theme: genes in each submission, count, and the change between the first and the rest.
"""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]


def load(path: str) -> list[str]:
    df = pd.read_csv(path)
    col = "gene" if "gene" in df.columns else "symbol"
    return df[col].astype(str).tolist()


def main(paths: list[str]) -> pd.DataFrame:
    th = pd.read_csv(ROOT / "ref/ibd_themes.csv")
    subs = {Path(p).stem: load(p) for p in paths}
    rows = []
    for theme, g in th.groupby("theme", sort=False):
        r = {"theme": theme, "n_theme_genes": len(g)}
        for name, genes in subs.items():
            hit = [s for s in genes if s in set(g.symbol)]
            r[f"{name}_n"] = len(hit)
            r[f"{name}_genes"] = " ".join(hit)
        rows.append(r)
    out = pd.DataFrame(rows)
    names = list(subs)
    pd.set_option("display.width", 250, "display.max_colwidth", 120)
    print(out[["theme", "n_theme_genes"] + [f"{n}_n" for n in names]].to_string(index=False))
    for theme_row in rows:
        print(f"\n{theme_row['theme']}:")
        for n in names:
            print(f"  {n:32s} {theme_row[f'{n}_genes']}")
        if len(names) > 1:
            a, b = set(theme_row[f"{names[0]}_genes"].split()), set(theme_row[f"{names[-1]}_genes"].split())
            print(f"  + {sorted(b - a)}   - {sorted(a - b)}")
    return out


if __name__ == "__main__":
    main(sys.argv[1:] or ["out/submission.csv", "out/variants/submission_S2.csv"])
