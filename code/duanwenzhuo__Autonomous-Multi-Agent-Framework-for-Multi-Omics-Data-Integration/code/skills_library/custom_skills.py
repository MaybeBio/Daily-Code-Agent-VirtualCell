"""
custom_skills.py - 自动合成的技能存储

此文件由SkillSynthesizerSkill自动管理。
新合成的技能将追加到此文件末尾。

文件结构:
1. 导入声明
2. 示例自定义技能
3. 自动合成的技能（追加区域）

手动添加技能指南:
- 继承 AbstractSkill
- 定义 name, description, version
- 定义 input_contract, output_contract
- 实现 execute 方法
"""

import numpy as np
import logging
from typing import Dict, Any, List, Optional

# PREPROCESSING_DEFAULTS 和 resolve_hvg_target 已在 config.py 重构中移除
# 使用常量替代
PREPROCESSING_DEFAULTS = type('Defaults', (), {'hvg_target': 2000})()
def resolve_hvg_target(default=2000): return default

# 从主技能模块导入基类

try:
    from skills import AbstractSkill, SparseMatrixGuard, lazy 
except ImportError:
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).parent.parent))
    from skills import AbstractSkill, SparseMatrixGuard, lazy
# ============================================================
# 示例自定义技能
# ============================================================

class CustomScoreSkill(AbstractSkill):
    """
    示例：计算自定义细胞评分
    
    这是一个手动编写的自定义技能示例，展示如何扩展系统功能。
    """
    
    name = "CustomScoreSkill"
    description = "Calculate custom cell scores based on gene sets"
    version = "1.0.0"
    
    input_contract = ["adata"]
    output_contract = ["adata", "custom_scores"]
    optional_inputs = ["gene_sets"]
    modality_compatibility = ["RNA"]
    
    def execute(self, state: Dict[str, Any]) -> Dict[str, Any]:
        import scanpy as sc
        
        adata = state["adata"]
        gene_sets = state.get("gene_sets", {
            "cell_cycle": ["MKI67", "TOP2A", "CDK1"],
            "stress": ["HSP90AA1", "HSPA1A", "DNAJB1"]
        })
        
        scores = {}
        
        for set_name, genes in gene_sets.items():
            # 过滤存在的基因
            valid_genes = [g for g in genes if g in adata.var_names]
            
            if valid_genes:
                sc.tl.score_genes(adata, valid_genes, score_name=f"score_{set_name}")
                scores[set_name] = adata.obs[f"score_{set_name}"].values
                self.logger.info(f"Computed {set_name} score using {len(valid_genes)} genes")
            else:
                self.logger.warning(f"No valid genes found for {set_name}")
        
        state["adata"] = adata
        state["custom_scores"] = scores
        
        return state

class DoubletDetectionSkill(AbstractSkill):
    """
    双细胞检测技能
    
    使用Scrublet进行双细胞检测。
    """
    
    name = "DoubletDetectionSkill"
    description = "Detect doublets using Scrublet"
    version = "1.0.0"
    
    input_contract = ["adata"]
    output_contract = ["adata", "doublet_scores"]
    optional_inputs = ["expected_doublet_rate"]
    modality_compatibility = ["RNA"]
    
    def execute(self, state: Dict[str, Any]) -> Dict[str, Any]:
        try:
            import scrublet as scr
        except ImportError:
            self.logger.warning("Scrublet not installed, skipping doublet detection")
            state["doublet_scores"] = None
            return state
        
        adata = state["adata"]
        expected_rate = state.get("expected_doublet_rate", 0.06)
        
        # 获取计数矩阵
        if "counts" in adata.layers:
            counts = adata.layers["counts"]
        else:
            counts = adata.X
        
        # 确保是密集矩阵
        if hasattr(counts, 'toarray'):
            counts = counts.toarray()
        
        # 运行Scrublet
        scrub = scr.Scrublet(counts, expected_doublet_rate=expected_rate)
        doublet_scores, predicted_doublets = scrub.scrub_doublets()
        
        adata.obs["doublet_score"] = doublet_scores
        adata.obs["predicted_doublet"] = predicted_doublets
        
        n_doublets = predicted_doublets.sum()
        self.logger.info(f"Detected {n_doublets} potential doublets ({n_doublets/len(predicted_doublets)*100:.1f}%)")
        
        state["adata"] = adata
        state["doublet_scores"] = doublet_scores
        state["n_doublets"] = int(n_doublets)
        
        return state

class CellTypeAnnotationSkill(AbstractSkill):
    """
    细胞类型自动注释技能
    
    基于marker基因进行简单的细胞类型注释。
    """
    
    name = "CellTypeAnnotationSkill"
    description = "Annotate cell types based on marker genes"
    version = "1.0.0"
    
    input_contract = ["adata", "clusters"]
    output_contract = ["adata", "cell_type_annotations"]
    optional_inputs = ["marker_database"]
    modality_compatibility = ["RNA"]
    
    # 默认marker数据库
    DEFAULT_MARKERS = {
        "T_cell": ["CD3D", "CD3E", "CD4", "CD8A"],
        "B_cell": ["CD19", "MS4A1", "CD79A"],
        "NK_cell": ["GNLY", "NKG7", "NCAM1"],
        "Monocyte": ["CD14", "LYZ", "FCGR3A"],
        "Dendritic": ["FCER1A", "CLEC10A"],
        "Platelet": ["PPBP", "PF4"],
        "Erythrocyte": ["HBA1", "HBA2", "HBB"],
    }
    
    def execute(self, state: Dict[str, Any]) -> Dict[str, Any]:
        import scanpy as sc
        import pandas as pd
        
        adata = state["adata"]
        markers = state.get("marker_database", self.DEFAULT_MARKERS)
        cluster_key = "leiden" if "leiden" in adata.obs.columns else "clusters"
        
        if cluster_key not in adata.obs.columns:
            self.logger.warning("No cluster information found")
            state["cell_type_annotations"] = None
            return state
        
        # 计算每个cluster的marker表达
        cluster_annotations = {}
        
        for cluster in adata.obs[cluster_key].unique():
            cluster_mask = adata.obs[cluster_key] == cluster
            cluster_data = adata[cluster_mask]
            
            best_score = 0
            best_type = "Unknown"
            
            for cell_type, marker_genes in markers.items():
                valid_markers = [g for g in marker_genes if g in adata.var_names]
                if not valid_markers:
                    continue
                
                # 计算平均表达
                if hasattr(cluster_data.X, 'toarray'):
                    expr = cluster_data[:, valid_markers].X.toarray()
                else:
                    expr = cluster_data[:, valid_markers].X
                
                score = expr.mean()
                
                if score > best_score:
                    best_score = score
                    best_type = cell_type
            
            cluster_annotations[cluster] = best_type
        
        # 添加注释到adata
        adata.obs["cell_type"] = adata.obs[cluster_key].map(cluster_annotations)
        
        state["adata"] = adata
        state["cell_type_annotations"] = cluster_annotations
        
        self.logger.info(f"Annotated {len(cluster_annotations)} clusters")
        
        return state



class TrajectoryInferenceSkill(AbstractSkill):
    """
    轨迹推断技能
    
    使用PAGA进行轨迹推断。
    """
    
    name = "TrajectoryInferenceSkill"
    description = "Infer cell trajectories using PAGA"
    version = "1.0.0"
    
    input_contract = ["adata", "clusters"]
    output_contract = ["adata", "paga_connectivities"]
    optional_inputs = ["root_cell"]
    modality_compatibility = ["RNA"]
    
    def execute(self, state: Dict[str, Any]) -> Dict[str, Any]:
        import scanpy as sc
        
        adata = state["adata"]
        cluster_key = "leiden" if "leiden" in adata.obs.columns else "clusters"
        
        # 计算PAGA
        sc.tl.paga(adata, groups=cluster_key)
        
        # 提取连接性
        connectivities = adata.uns["paga"]["connectivities"].toarray()
        
        state["adata"] = adata
        state["paga_connectivities"] = connectivities
        
        # 如果指定了root cell，计算伪时间
        if "root_cell" in state and state["root_cell"] is not None:
            adata.uns["iroot"] = state["root_cell"]
            sc.tl.dpt(adata)
            state["pseudotime"] = adata.obs["dpt_pseudotime"].values
        
        self.logger.info("PAGA trajectory inference completed")
        
        return state

class GeneRegulatoryNetworkSkill(AbstractSkill):
    """
    基因调控网络推断技能
    
    简化版GRN推断。
    """
    
    name = "GeneRegulatoryNetworkSkill"
    description = "Infer gene regulatory networks"
    version = "1.0.0"
    
    input_contract = ["adata"]
    output_contract = ["adata", "grn_adjacency"]
    optional_inputs = ["transcription_factors"]
    modality_compatibility = ["RNA"]
    
    def execute(self, state: Dict[str, Any]) -> Dict[str, Any]:
        from scipy.stats import spearmanr
        
        adata = state["adata"]
        
        # 获取高变异基因
        if "highly_variable" in adata.var.columns:
            hvg_mask = adata.var["highly_variable"]
            genes = adata.var_names[hvg_mask].tolist()[:100]  # 限制基因数量
        else:
            genes = adata.var_names[:100].tolist()
        
        # 提取表达矩阵
        if hasattr(adata[:, genes].X, 'toarray'):
            expr = adata[:, genes].X.toarray()
        else:
            expr = adata[:, genes].X
        
        # 计算相关性矩阵
        n_genes = len(genes)
        adjacency = np.zeros((n_genes, n_genes))
        
        for i in range(n_genes):
            for j in range(i + 1, n_genes):
                corr, _ = spearmanr(expr[:, i], expr[:, j])
                if not np.isnan(corr):
                    adjacency[i, j] = corr
                    adjacency[j, i] = corr
        
        # 阈值过滤
        adjacency[np.abs(adjacency) < 0.3] = 0
        
        state["adata"] = adata
        state["grn_adjacency"] = adjacency
        state["grn_genes"] = genes
        
        n_edges = (adjacency != 0).sum() // 2
        self.logger.info(f"GRN constructed with {n_genes} genes and {n_edges} edges")
        
        return state
class TangramMappingSkill(AbstractSkill):
    """Tangram空间映射 - torch 隔离导入版"""
    name = "TangramMappingSkill"
    description = "Map scRNA-seq to spatial (isolated torch)"
    input_contract = ["adata", "adata_spatial"]
    output_contract = ["adata", "tangram_mapping", "adata_spatial"]
    optional_inputs = ["cell_type_key", "num_epochs"]
    modality_compatibility = ["Spatial"]
    
    def execute(self, state: Dict[str, Any]) -> Dict[str, Any]:
        import scanpy as sc
        
        # 使用延迟导入
        torch = lazy.get_torch()
        tg = lazy.get_tangram()
        
        if torch is None or tg is None:
            raise ImportError(
                "PyTorch or Tangram not available. "
                "Install: pip install torch tangram-sc"
            )
        
        adata_sc = state["adata"]
        adata_sp = state["adata_spatial"]
        
        cell_type_key = state.get("cell_type_key", self.config.get("cell_type_key", "cell_type"))
        num_epochs = state.get("num_epochs", self.config.get("num_epochs", 500))
        device = "cuda" if torch.cuda.is_available() else "cpu"
        
        self.logger.info(
            f"Tangram: {adata_sc.n_obs} cells -> {adata_sp.n_obs} spots"
        )
        
        # 找共同基因
        common_genes = list(set(adata_sc.var_names) & set(adata_sp.var_names))
        self.logger.info(f"Common genes: {len(common_genes)}")
        
        if len(common_genes) < 100:
            raise ValueError(f"Too few common genes: {len(common_genes)}")
        
        # 子集数据
        adata_sc_sub = adata_sc[:, common_genes].copy()
        adata_sp_sub = adata_sp[:, common_genes].copy()
        
        # 选择训练基因
        sc.pp.highly_variable_genes(
            adata_sc_sub, 
            n_top_genes=min(resolve_hvg_target(PREPROCESSING_DEFAULTS.hvg_target), len(common_genes)),
            subset=True
        )
        
        training_genes = adata_sc_sub.var_names.tolist()
        self.logger.info(f"Training genes: {len(training_genes)}")
        
        # 运行 Tangram
        tg.pp_adatas(adata_sc_sub, adata_sp_sub, genes=training_genes)
        
        ad_map = tg.map_cells_to_space(
            adata_sc_sub,
            adata_sp_sub,
            mode="cells",
            device=device,
            num_epochs=num_epochs,
            verbose=False
        )
        
        # 投影细胞类型
        if cell_type_key in adata_sc.obs.columns:
            tg.project_cell_annotations(ad_map, adata_sp_sub, annotation=cell_type_key)
            
            # 复制结果
            for col in adata_sp_sub.obs.columns:
                if col.startswith(cell_type_key):
                    adata_sp.obs[col] = adata_sp_sub.obs[col]
        
        state["adata"] = adata_sc
        state["adata_spatial"] = adata_sp
        state["tangram_mapping"] = ad_map
        
        self.logger.info("Tangram completed")
        
        return state
# ============================================================
# 自动合成的技能区域
# 以下内容由 SkillSynthesizerSkill 自动生成和管理
# ============================================================

