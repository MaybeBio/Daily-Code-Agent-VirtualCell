import os as _os; WORK = _os.environ.get("NVREP_WORK", _os.path.dirname(_os.path.abspath(__file__))); UPLOADS = _os.environ.get("NVREP_UPLOADS", _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "data"))  # configurable paths, see README
"""Build mn_sparse.h5ad (MN raw counts as a float32 CSR matrix, same cells and genes) from the provided MN file.
Usage: python make_mn_sparse.py   (writes mn_sparse.h5ad into the working folder)"""
import numpy as np, scipy.sparse as sp, anndata as ad, pandas as pd
src = ad.read_h5ad(f"{UPLOADS}/NV-Rep-baseline/mn_counts_with_suffix.h5ad copy", backed="r")
X = sp.csr_matrix(src.X[:], dtype=np.float32)
out = ad.AnnData(X, obs=pd.DataFrame(index=src.obs_names.copy()), var=pd.DataFrame(index=src.var_names.copy()))
out.write_h5ad(f"{WORK}/mn_sparse.h5ad"); print(out)
