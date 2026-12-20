"""Folders shared by every step of the transcription factor analysis.

Nothing in the scripts needs editing. Override with environment variables if your layout differs.

    RGC_TF_ROOT    working folder holding data/ (inputs, downloaded by steps 1 to 3) and results/.
                   Default: this folder.
    NVREP_HANDOFF  folder holding RGC_43283633.h5ad and nvrep_rgc_outputs/ (the NV-Rep gene ranking).
                   Default: ../03_gene_ranking
    ARIAL_DIR      folder holding arial.ttf and arialbd.ttf, used if matplotlib does not already see Arial.
                   Default: C:/Windows/Fonts on Windows, /mnt/c/Windows/Fonts elsewhere (WSL).
"""
import os
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = Path(os.environ.get("RGC_TF_ROOT", HERE))
HANDOFF = Path(os.environ.get("NVREP_HANDOFF", HERE.parent / "03_gene_ranking"))
FONT_DIR = Path(os.environ.get("ARIAL_DIR", r"C:\Windows\Fonts" if os.name == "nt" else "/mnt/c/Windows/Fonts"))
RANKING_CSV = HANDOFF / "nvrep_rgc_outputs" / "multi_component_gene_ranking_primary" / "ranking_05_combined_primary_score.csv"
