#!/usr/bin/env python3
"""
Sample Data Generator for Bio-SIA
"""
import os
import numpy as np
import pandas as pd
from anndata import AnnData

def generate_pbmc_sample(output_path="data/pbmc3k.h5ad", n_cells=500, n_genes=200):
    os.makedirs(os.path.dirname(os.path.abspath(output_path)), exist_ok=True)
    np.random.seed(42)
    
    # Simulate count matrix with dropout zero inflation
    X = np.random.negative_binomial(2, 0.25, size=(n_cells, n_genes)).astype(np.float32)
    dropout_mask = np.random.binomial(1, 0.45, size=X.shape)
    X[dropout_mask == 1] = 0.0
    
    # Cell type annotations
    cell_types = np.random.choice(
        ['CD4+ T cells', 'CD14+ Monocytes', 'B cells', 'CD8+ T cells', 'NK cells', 'FCGR3A+ Monocytes'],
        size=n_cells
    )
    
    obs = pd.DataFrame({'cell_type': cell_types}, index=[f"Cell_{i}" for i in range(n_cells)])
    var = pd.DataFrame(index=[f"Gene_{j}" for j in range(n_genes)])
    
    adata = AnnData(X=X, obs=obs, var=var)
    adata.write(output_path)
    print(f"✅ Generated sample PBMC data at: {output_path} ({adata.shape[0]} cells, {adata.shape[1]} genes)")

if __name__ == "__main__":
    generate_pbmc_sample()
