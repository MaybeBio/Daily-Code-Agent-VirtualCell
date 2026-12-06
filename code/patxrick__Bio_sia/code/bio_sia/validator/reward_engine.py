"""
Verifiable Reward Engine - ARI/NMI/Zero Penalty
"""

import numpy as np
from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score
from sklearn.cluster import KMeans
from typing import Dict, Optional, Tuple
import warnings

class RewardEngine:
    """
    Calculates verifiable rewards for imputation candidates
    R_total = w1 * ARI + w2 * NMI - w3 * ZeroViolation
    """
    
    def __init__(self, weights: Dict[str, float] = None):
        if weights is None:
            self.weights = {'ari': 0.4, 'nmi': 0.4, 'zero_penalty': 0.2}
        else:
            self.weights = weights
    
    def compute_ari(self, ground_truth_labels: np.ndarray, 
                    predicted_labels: np.ndarray) -> float:
        """Adjusted Rand Index"""
        try:
            return adjusted_rand_score(ground_truth_labels, predicted_labels)
        except Exception as e:
            warnings.warn(f"ARI computation failed: {e}")
            return 0.0
    
    def compute_nmi(self, ground_truth_labels: np.ndarray,
                    predicted_labels: np.ndarray) -> float:
        """Normalized Mutual Information"""
        try:
            return normalized_mutual_info_score(ground_truth_labels, predicted_labels)
        except Exception as e:
            warnings.warn(f"NMI computation failed: {e}")
            return 0.0
    
    def compute_zero_violation_penalty(self, imputed_matrix: np.ndarray,
                                       biological_zero_mask: Optional[np.ndarray] = None) -> float:
        """
        Penalize imputing genes that are truly biologically zero
        """
        if biological_zero_mask is None:
            return 0.0
        
        # Count violations where imputed value > 0 but biological zero
        violations = np.sum((imputed_matrix > 0.01) & (biological_zero_mask == 1))
        total_zeros = np.sum(biological_zero_mask == 1)
        
        if total_zeros == 0:
            return 0.0
        
        return violations / total_zeros
    
    def cluster_imputed_data(self, imputed_matrix: np.ndarray, n_clusters: int) -> np.ndarray:
        """Cluster imputed data for evaluation"""
        kmeans = KMeans(n_clusters=n_clusters, random_state=42, n_init=10)
        return kmeans.fit_predict(imputed_matrix)
    
    def compute_reward(self, imputed_matrix: np.ndarray, 
                       ground_truth_labels: np.ndarray,
                       predicted_labels: Optional[np.ndarray] = None,
                       biological_zero_mask: Optional[np.ndarray] = None) -> Dict[str, float]:
        """
        Compute total reward for an imputation candidate
        """
        # If no predicted labels, cluster the imputed data
        if predicted_labels is None:
            n_clusters = len(np.unique(ground_truth_labels))
            predicted_labels = self.cluster_imputed_data(imputed_matrix, n_clusters)
        
        # Compute metrics
        ari = self.compute_ari(ground_truth_labels, predicted_labels)
        nmi = self.compute_nmi(ground_truth_labels, predicted_labels)
        zero_penalty = self.compute_zero_violation_penalty(imputed_matrix, biological_zero_mask)
        
        # Total reward
        reward = (self.weights['ari'] * ari + 
                  self.weights['nmi'] * nmi - 
                  self.weights['zero_penalty'] * zero_penalty)
        
        return {
            'total_reward': reward,
            'ari': ari,
            'nmi': nmi,
            'zero_penalty': zero_penalty,
            'n_clusters': len(np.unique(predicted_labels))
        }
