"""Genes analysed by the perturbation scripts.

Every gene name used by the scripts in this folder is read from candidate_genes.json (in this folder, or the file
named by the environment variable NVREP_CANDIDATES). The file with the genes of the study will be added on
publication. To run the scripts on other genes, copy candidate_genes.example.json to candidate_genes.json and
edit it. Gene symbols are matched without regard to case.

  candidates                  genes knocked out and overexpressed one by one, and shown in the figures
  focus_gene                  the gene carried through the dose, robustness, attribution and survival analyses
  screen_candidates           genes reported by perturb.py against matched random genes
  overexpression_set          genes overexpressed by screen.py oe
  joint_knockdown_set         genes knocked down together by perturb_sets.py (joint_knockdown_label names the set)
  network_candidates          transcription factors knocked out through the gene regulatory network (oracle_ko.py)
  network_expected_direction  expected sign of the shift for a factor, 1 toward the resilient state, -1 away from it
  network_reported            factors listed by oracle_summary.py
  network_labelled            two factors labelled in fig_method.py
  survival_axis_genes         genes whose expression per RGC type is added to tran_axis.csv
  display_order               order of the genes in make_fig_ko50.py
"""
import json, os

_PATH = os.environ.get("NVREP_CANDIDATES", os.path.join(os.path.dirname(os.path.abspath(__file__)), "candidate_genes.json"))
if not os.path.exists(_PATH):
    raise SystemExit("candidate_genes.json is missing. Copy candidate_genes.example.json to candidate_genes.json "
                     "and enter the genes to analyse (see 05_perturbation/README.md).")
with open(_PATH, encoding="utf-8") as _f:
    CFG = json.load(_f)
FOCUS = CFG["focus_gene"].upper()

def upper(key): return [g.upper() for g in CFG[key]]
def title(key): return [g.capitalize() for g in CFG[key]]
