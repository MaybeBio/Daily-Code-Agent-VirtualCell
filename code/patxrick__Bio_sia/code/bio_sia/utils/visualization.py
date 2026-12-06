"""
Visualization Module - Plot results
"""

import matplotlib.pyplot as plt
import seaborn as sns
import scanpy as sc
import numpy as np

def plot_umap(adata, color='cell_type', title='UMAP', output_path=None):
    """Plot UMAP with cell types"""
    try:
        adata_copy = adata.copy()
        sc.pp.pca(adata_copy)
        sc.pp.neighbors(adata_copy)
        sc.tl.umap(adata_copy)
        color_col = color if color in adata_copy.obs else None
        sc.pl.umap(adata_copy, color=color_col, title=title, show=False)
        out_name = output_path or f'umap_{title.replace(" ", "_")}.png'
        plt.savefig(out_name, dpi=150, bbox_inches='tight')
        plt.close()
        print(f"✅ UMAP saved to {out_name}")
    except Exception as e:
        print(f"⚠️ UMAP plot failed: {e}")

def plot_sparsity_comparison(original, imputed, output_path='sparsity_comparison.png'):
    """Compare sparsity before and after imputation"""
    X_orig = original.X.toarray() if hasattr(original.X, 'toarray') else original.X
    X_imp = imputed.X.toarray() if hasattr(imputed.X, 'toarray') else imputed.X
    
    orig_sparsity = np.count_nonzero(X_orig == 0) / X_orig.size
    imp_sparsity = np.count_nonzero(X_imp == 0) / X_imp.size
    
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.bar(['Original', 'Imputed'], [orig_sparsity, imp_sparsity], color=['#e74c3c', '#2ecc71'])
    ax.set_ylabel('Sparsity')
    ax.set_title('Sparsity Reduction')
    ax.set_ylim([0, 1.0])
    for i, v in enumerate([orig_sparsity, imp_sparsity]):
        ax.text(i, v + 0.02, f"{v:.1%}", ha='center', fontweight='bold')
    plt.savefig(output_path, dpi=150, bbox_inches='tight')
    plt.close()
    print(f"✅ Sparsity: {orig_sparsity:.2%} → {imp_sparsity:.2%}")

def plot_reward_progress(rewards, output_path='reward_progress.png'):
    """Plot reward improvement over iterations"""
    fig, ax = plt.subplots(figsize=(7, 4))
    ax.plot(rewards, marker='o', color='#8e44ad', linewidth=2, markersize=5)
    ax.set_xlabel('Iteration')
    ax.set_ylabel('Total Reward')
    ax.set_title('MC-GRPO Reward Progress')
    ax.grid(True, linestyle='--', alpha=0.6)
    plt.savefig(output_path, dpi=150, bbox_inches='tight')
    plt.close()
    print(f"✅ Reward progress saved to {output_path}")
