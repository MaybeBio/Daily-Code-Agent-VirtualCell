"""Schmidt et al. 2022 Science (PMID 35113687) pooled CRISPRa/CRISPRi cytokine screens: author MAGeCK gene-level
statistics as curated by BioGRID ORCS (dataset 712, screens 2421-2427; extracted from
https://downloads.thebiogrid.org/Download/BioGRID-ORCS/Latest-Release/BIOGRID-ORCS-ALL-homo_sapiens-LATEST.screens.tar.gz,
release 2.0.18) -> data/processed/independent/schmidt2022_screen_{cytokine}_{crispra|crispri}[_cd4supp].csv

lfc = MAGeCK gene log2FC of cytokine-HIGH vs cytokine-LOW sorted bins. CRISPRa: lfc>0 => overexpression raises the
cytokine (positive regulator). CRISPRi: lfc<0 => knock-down lowers the cytokine (positive regulator).
fdr = MAGeCK FDR in the direction of lfc (fdr_pos if lfc>=0 else fdr_neg)."""
from pathlib import Path
import numpy as np, pandas as pd

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data/raw/schmidt_2022/biogrid_orcs"
OUT = ROOT / "data/processed/independent"
SCREENS = {2421: ("il2", "crispra", "", "genome-wide Calabrese CRISPRa, IL-2 sorted, CD4+ T cells, 2 donors"),
           2422: ("ifng", "crispra", "", "genome-wide Calabrese CRISPRa, IFN-g sorted, CD8+ T cells, 2 donors"),
           2423: ("il2", "crispri", "", "genome-wide Dolcetto CRISPRi, IL-2 sorted, CD4+ T cells, 2 donors"),
           2424: ("ifng", "crispri", "", "genome-wide Dolcetto CRISPRi, IFN-g sorted, CD8+ T cells, 2 donors"),
           2425: ("il2", "crispra", "_cd4supp", "supplemental CD4+ CRISPRa screen (GSE190846), IL-2 sorted"),
           2426: ("ifng", "crispra", "_cd4supp", "supplemental CD4+ CRISPRa screen (GSE190846), IFN-g sorted"),
           2427: ("tnfa", "crispra", "", "supplemental CD4+ CRISPRa screen (GSE190846), TNF-a sorted (only TNF-a screen available)")}
idx = pd.read_csv(next(RAW.glob("*INDEX*")), sep="\t")
for sid, (cyt, mod, suf, desc) in SCREENS.items():
    row = idx[idx["#SCREEN_ID"] == sid].iloc[0]
    assert str(row["SOURCE_ID"]) == "35113687" and row["SCORE.5_TYPE"] == "Log2FC" and row["SCORE.2_TYPE"] == "FDR" and row["SCORE.4_TYPE"] == "FDR"
    assert (mod == "crispra") == (row["LIBRARY_TYPE"] == "CRISPRa")
    d = pd.read_csv(next(RAW.glob(f"*SCREEN_{sid}-*")), sep="\t")
    lfc = pd.to_numeric(d["SCORE.5"], errors="coerce"); fp = pd.to_numeric(d["SCORE.2"], errors="coerce"); fn = pd.to_numeric(d["SCORE.4"], errors="coerce")
    o = pd.DataFrame({"gene": d["OFFICIAL_SYMBOL"].astype(str), "entrez_id": d["IDENTIFIER_ID"], "lfc": lfc,
                      "fdr": np.where(lfc >= 0, fp, fn), "fdr_pos": fp, "fdr_neg": fn,
                      "mageck_pos_score": pd.to_numeric(d["SCORE.1"], errors="coerce"),
                      "mageck_neg_score": pd.to_numeric(d["SCORE.3"], errors="coerce"),
                      "orcs_hit": d["HIT"].astype(str),
                      "source": f"Schmidt2022_Science_PMID35113687_{desc}; author MAGeCK via BioGRID ORCS screen {sid}"})
    name = f"schmidt2022_screen_{cyt}_{mod}{suf}.csv"
    o.to_csv(OUT / name, index=False)
    s = o.drop_duplicates("gene").set_index("gene")
    chk = " ".join(f"{g}={s.loc[g, 'lfc']:+.2f}(fdr {s.loc[g, 'fdr']:.1e})" for g in ["VAV1", "CD28", "LCP2", "ZAP70", "CD3E", "MAP4K1"] if g in s.index)
    print(f"{name}: n={len(o)} dup_symbols={int(o.gene.duplicated().sum())} hits={int((o.orcs_hit == 'YES').sum())} | {chk}")
