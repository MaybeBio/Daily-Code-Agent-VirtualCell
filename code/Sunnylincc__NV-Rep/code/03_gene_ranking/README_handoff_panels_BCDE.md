# Panels B–E: collaborator handoff

1. Keep the extracted folder structure intact.
2. Install Python 3.11–3.13, then run:
   python -m pip install -r requirements_panel_BCDE.txt
   python -m jupyter lab
3. Open Reproduce_panels_B_C_D_E.ipynb and choose Restart Kernel and Run All.

The notebook is stored with its outputs cleared. It uses the
saved expression matrix, embedding, decoder weights, and analysis tables.
It does not retrain the upstream NV-Rep or CBM models. Its markdown documents
input provenance, preprocessing, plotting choices, and interpretation limits.

Generated figures (PNG and PDF), plotted values (CSV), decoder metrics, input
SHA-256 checksums, and package versions are in panel_BCDE_reproduction/.
The original plot functions were found in:
  scripts/regenerate_gene_ranking_pptx_bold_panels.py
The notebook is self-contained and does not import that script.

Verified against the supplied figure: panel B rounds to R2=0.38, MSE=0.010;
panel C has the same ten genes; panel D preserves the reference row order;
panel E uses the original Hallmark CBM coefficients. Font/layout can differ
slightly across platforms (Arial falls back to DejaVu Sans).
