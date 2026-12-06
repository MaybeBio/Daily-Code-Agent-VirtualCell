"""Export identical ZINB-valid cohorts for the Seurat RPCA baseline."""
import sys
from pathlib import Path

import anndata as ad

BASE = Path("/mnt/data3/STrnaseq/script/SCbatch")
sys.path.insert(0, str(BASE / "revision1_final" / "scripts"))
sys.path.insert(0, str(BASE / "revision2_disentangled" / "src"))
from prepare_real import export_seurat
from real_common import real_input

for cohort in ["validation", "discovery"]:
    a = ad.read_h5ad(real_input(cohort))
    out = BASE / "revision2_disentangled" / "real" / cohort / "seurat_input"
    export_seurat(a, out)
    print(cohort, a.shape, out, flush=True)
