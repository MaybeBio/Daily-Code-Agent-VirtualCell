"""
Benchmark Comparison - Compare Bio-SIA vs Baselines
"""

import numpy as np
import scanpy as sc
from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score
import time

class Benchmarker:
    """Compare imputation methods"""
    
    def __init__(self, adata, ground_truth_labels=None):
        self.adata = adata
        if ground_truth_labels is None:
            if 'cell_type' in adata.obs:
                self.ground_truth = adata.obs['cell_type']
            elif 'leiden' in adata.obs:
                self.ground_truth = adata.obs['leiden']
            else:
                self.ground_truth = None
        else:
            self.ground_truth = ground_truth_labels
        self.results = {}
    
    def run_benchmark(self, methods=['knn', 'magic', 'bio_sia']):
        """Run all benchmarks"""
        
        for method in methods:
            print(f"🔬 Benchmarking: {method}")
            start_time = time.time()
            
            imputed = self._run_method(method)
            elapsed = time.time() - start_time
            
            # Cluster imputed data
            try:
                sc.pp.pca(imputed)
                sc.pp.neighbors(imputed)
                sc.tl.leiden(imputed)
            except Exception as e:
                pass
            
            # Compute metrics
            if self.ground_truth is not None and 'leiden' in imputed.obs:
                ari = adjusted_rand_score(self.ground_truth, imputed.obs['leiden'])
                nmi = normalized_mutual_info_score(self.ground_truth, imputed.obs['leiden'])
            else:
                ari = 0.0
                nmi = 0.0
            
            self.results[method] = {
                'ari': float(ari),
                'nmi': float(nmi),
                'time': float(elapsed)
            }
            
            print(f"   ARI: {ari:.4f}, NMI: {nmi:.4f}, Time: {elapsed:.2f}s")
        
        return self.results
    
    def _run_method(self, method):
        """Run specific imputation method"""
        imputed_adata = self.adata.copy()
        if method == 'knn':
            from bio_sia.core.imputation import ImputationEngine
            engine = ImputationEngine()
            imputed_adata.X = engine.impute(imputed_adata, method='knn')
            return imputed_adata
        elif method == 'magic':
            try:
                sc.external.pp.magic(imputed_adata)
            except Exception:
                from bio_sia.core.imputation import ImputationEngine
                engine = ImputationEngine()
                imputed_adata.X = engine.impute(imputed_adata, method='knn')
            return imputed_adata
        else: # bio_sia or auto
            from bio_sia.core.imputation import ImputationEngine
            engine = ImputationEngine()
            imputed_adata.X = engine.impute(imputed_adata, method='auto')
            return imputed_adata
