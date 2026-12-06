"""
Imputation Module - Actual denoising logic
"""

import numpy as np
import torch
import scanpy as sc
from typing import Optional, Tuple

class ImputationEngine:
    """Core imputation engine for Bio-SIA"""
    
    def __init__(self, model=None, device='cuda'):
        self.model = model
        self.device = device if torch.cuda.is_available() else 'cpu'
    
    def impute(self, adata, method='auto', threshold=0.5):
        """
        Impute dropout zeros using various strategies
        
        Methods:
        - 'auto': Automatic selection based on data sparsity
        - 'knn': K-nearest neighbors imputation
        - 'magic': MAGIC-like diffusion
        - 'model': Neural network imputation
        """
        if method == 'knn':
            return self._impute_knn(adata)
        elif method == 'magic':
            return self._impute_magic(adata)
        elif method == 'model':
            return self._impute_model(adata)
        else:
            return self._impute_auto(adata)
    
    def _impute_knn(self, adata, n_neighbors=15):
        """KNN-based imputation"""
        from sklearn.neighbors import NearestNeighbors
        
        X = adata.X.toarray() if hasattr(adata.X, 'toarray') else adata.X.copy()
        mask = (X > 0).astype(int)
        
        # KNN imputation
        n_neighbors = min(n_neighbors, X.shape[0])
        knn = NearestNeighbors(n_neighbors=n_neighbors)
        knn.fit(X)
        distances, indices = knn.kneighbors(X)
        
        imputed = X.copy()
        for i, idx in enumerate(indices):
            neighbors = X[idx]
            zero_mask = (mask[i] == 0)
            if np.any(zero_mask):
                imputed[i][zero_mask] = neighbors[:, zero_mask].mean(axis=0)
        
        return imputed
    
    def _impute_magic(self, adata):
        """MAGIC-like imputation"""
        try:
            adata_copy = adata.copy()
            sc.external.pp.magic(adata_copy)
            return adata_copy.X
        except Exception:
            print("⚠️ MAGIC not available, falling back to KNN")
            return self._impute_knn(adata)
    
    def _impute_model(self, adata):
        """Neural network imputation using the genomic model"""
        X = adata.X.toarray() if hasattr(adata.X, 'toarray') else adata.X.copy()
        if self.model is None:
            print("⚠️ Model not initialized, falling back to KNN")
            return self._impute_knn(adata)
            
        x_tensor = torch.tensor(X, dtype=torch.float32).to(self.device)
        
        with torch.no_grad():
            imputed = self.model(x_tensor)
            if hasattr(imputed, 'cpu'):
                imputed = imputed.cpu().numpy()
        
        return imputed
    
    def _impute_auto(self, adata):
        """Auto-select best method"""
        X = adata.X.toarray() if hasattr(adata.X, 'toarray') else adata.X
        sparsity = np.count_nonzero(X == 0) / X.size
        
        if sparsity > 0.9 and self.model is not None:
            print(f"📊 High sparsity ({sparsity:.1%}), using neural network")
            return self._impute_model(adata)
        else:
            print(f"📊 Sparsity: ({sparsity:.1%}), using KNN imputation")
            return self._impute_knn(adata)
