"""
Data Loader Module - scRNA-seq Data Ingestion
"""

import scanpy as sc
import anndata as ad
import numpy as np
import pandas as pd
from typing import Optional, Tuple, Dict
import os

class scRNADataLoader:
    """Load and preprocess single-cell RNA-seq data"""
    
    def __init__(self, verbose: bool = True):
        self.adata = None
        self.raw_counts = None
        self.verbose = verbose
    
    def load_from_file(self, filepath: str) -> ad.AnnData:
        """Load .h5ad, .csv, or .loom file"""
        if not os.path.exists(filepath):
            raise FileNotFoundError(f"File not found: {filepath}")
        
        if filepath.endswith('.h5ad'):
            self.adata = sc.read_h5ad(filepath)
        elif filepath.endswith('.csv'):
            self.adata = sc.read_csv(filepath)
        elif filepath.endswith('.loom'):
            self.adata = sc.read_loom(filepath)
        else:
            raise ValueError("File must be .h5ad, .csv, or .loom")
        
        if self.verbose:
            print(f"✅ Loaded: {self.adata.shape[0]} cells, {self.adata.shape[1]} genes")
            print(f"   Sparsity: {self.get_sparsity():.2%}")
        
        return self.adata
    
    def preprocess(self, min_genes: int = 200, min_cells: int = 3, 
                   target_sum: float = 1e4, log_transform: bool = True):
        """Basic preprocessing pipeline"""
        if self.adata is None:
            raise ValueError("No data loaded. Call load_from_file() first.")
        
        # Store raw counts
        self.raw_counts = self.adata.X.copy()
        
        # Basic filtering
        sc.pp.filter_cells(self.adata, min_genes=min_genes)
        sc.pp.filter_genes(self.adata, min_cells=min_cells)
        
        # Normalize
        sc.pp.normalize_total(self.adata, target_sum=target_sum)
        
        # Log transform
        if log_transform:
            sc.pp.log1p(self.adata)
        
        # Store gene names
        self.adata.var['gene_names'] = self.adata.var_names
        
        if self.verbose:
            print(f"✅ Preprocessed: {self.adata.shape[0]} cells, {self.adata.shape[1]} genes")
            print(f"   Sparsity after preprocessing: {self.get_sparsity():.2%}")
        
        return self.adata
    
    def get_sparsity(self) -> float:
        """Calculate matrix sparsity"""
        if self.adata is None:
            return 0.0
        zeros = np.count_nonzero(self.adata.X == 0)
        total = self.adata.X.size
        return zeros / total
    
    def get_cell_types(self) -> np.ndarray:
        """Get cell type annotations if available"""
        if 'cell_type' in self.adata.obs.columns:
            return self.adata.obs['cell_type'].values
        return None
    
    def get_highly_variable_genes(self, n_top_genes: int = 2000):
        """Identify highly variable genes"""
        sc.pp.highly_variable_genes(self.adata, n_top_genes=n_top_genes)
        return self.adata.var['highly_variable'].values
