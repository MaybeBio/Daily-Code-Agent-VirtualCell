import os
import scanpy as sc
from typing import Dict, Any
import pandas as pd
import json
from openai import OpenAI
import numpy as np

# ============ 直接配置 API ============
OPENAI_API_KEY = "sk-L1TUuj5pxxyBbg1aNiM2t5fQGdbhAOmJtgVufoXiek3KZLnJ"
OPENAI_BASE_URL = "https://api.lmtgpt.top/v1"
LLM_MODEL = "claude-3-7-sonnet-thinking"

# 创建 OpenAI 客户端
client = OpenAI(
    api_key=OPENAI_API_KEY,
    base_url=OPENAI_BASE_URL
)

# ============ 元数据分析函数 ============
def analyze_raw_data(raw_data_path: str) -> Dict[str, Any]:
    """分析原始数据，提取详细的元数据信息"""
    
    print(f"\n[Metadata] Loading raw data from: {raw_data_path}")
    
    if not os.path.exists(raw_data_path):
        print(f"⚠️  Warning: Raw data file not found!")
        return {}
    
    adata = sc.read(raw_data_path)
    print(f"✅ Raw data loaded: {adata.n_obs} cells × {adata.n_vars} genes")
    
    # 提取批次信息
    batch_info = {}
    if 'batch' in adata.obs:
        batch_counts = adata.obs['batch'].value_counts()
        batch_info = {
            'n_batches': len(batch_counts),
            'batch_sizes': batch_counts.to_dict(),
            'batch_balance': {
                'min': int(batch_counts.min()),
                'max': int(batch_counts.max()),
                'imbalance_ratio': float(batch_counts.max() / batch_counts.min())
            }
        }
        print(f"📊 Batch info: {batch_info['n_batches']} batches")
        for batch, count in batch_counts.items():
            print(f"   - {batch}: {count} cells ({count/adata.n_obs*100:.1f}%)")
    
    # 提取细胞类型信息
    celltype_info = {}
    celltype_key = None
    for key in ['final_cell_label', 'cell_type', 'celltype', 'cluster']:
        if key in adata.obs:
            celltype_key = key
            break
    
    if celltype_key:
        celltype_counts = adata.obs[celltype_key].value_counts()
        celltype_info = {
            'n_celltypes': len(celltype_counts),
            'celltype_key': celltype_key,
            'celltype_distribution': celltype_counts.to_dict(),
            'rare_celltypes': [
                ct for ct, count in celltype_counts.items() 
                if count < 50
            ],
            'dominant_celltype': {
                'name': celltype_counts.index[0],
                'count': int(celltype_counts.iloc[0]),
                'percentage': float(celltype_counts.iloc[0] / adata.n_obs * 100)
            }
        }
        print(f"🧬 Cell types: {celltype_info['n_celltypes']} types")
        print(f"   - Rare types (<50 cells): {len(celltype_info['rare_celltypes'])}")
        print(f"   - Dominant type: {celltype_info['dominant_celltype']['name']} "
              f"({celltype_info['dominant_celltype']['percentage']:.1f}%)")
    
    # 计算数据稀疏性
    if hasattr(adata.X, 'toarray'):
        X_dense = adata.X.toarray()
    else:
        X_dense = adata.X
    
    sparsity = float(np.sum(X_dense == 0) / X_dense.size * 100)
    mean_counts_per_cell = float(np.mean(np.sum(X_dense, axis=1)))
    
    data_quality = {
        'sparsity_percent': sparsity,
        'mean_counts_per_cell': mean_counts_per_cell,
        'median_genes_per_cell': float(np.median(np.sum(X_dense > 0, axis=1))),
        'total_counts': int(np.sum(X_dense))
    }
    
    print(f"📈 Data quality:")
    print(f"   - Sparsity: {sparsity:.1f}%")
    print(f"   - Mean counts/cell: {mean_counts_per_cell:.1f}")
    print(f"   - Median genes/cell: {data_quality['median_genes_per_cell']:.0f}")
    
    # 检查是否有线粒体基因信息
    mt_info = {}
    if 'pct_counts_mt' in adata.obs:
        mt_info = {
            'mean_mt_percent': float(adata.obs['pct_counts_mt'].mean()),
            'high_mt_cells': int(np.sum(adata.obs['pct_counts_mt'] > 20)),
            'high_mt_percent': float(np.sum(adata.obs['pct_counts_mt'] > 20) / adata.n_obs * 100)
        }
        print(f"🧪 Mitochondrial genes:")
        print(f"   - Mean MT%: {mt_info['mean_mt_percent']:.1f}%")
        print(f"   - High MT cells (>20%): {mt_info['high_mt_cells']} ({mt_info['high_mt_percent']:.1f}%)")
    
    # 汇总元数据
    metadata = {
        'n_cells': adata.n_obs,
        'n_genes': adata.n_vars,
        'modality': 'ATAC_gene_activity',
        'batch_info': batch_info,
        'celltype_info': celltype_info,
        'data_quality': data_quality,
        'mt_info': mt_info,
        'obs_columns': list(adata.obs.columns),
        'var_columns': list(adata.var.columns) if hasattr(adata.var, 'columns') else []
    }
    
    return metadata

# ============ 独立的 Reporter 实现 ============
class StandaloneReporter:
    """独立的 Reporter，不依赖 agents.py"""
    
    def __init__(self):
        self.client = client
        self.model = LLM_MODEL
    
    def _extract_dataset_profile(self, state: Dict[str, Any]) -> Dict[str, Any]:
        """提取数据集概要（现在包含原始元数据）"""
        return state.get("raw_metadata", {})
    
    def _extract_metrics(self, state: Dict[str, Any]) -> Dict[str, Any]:
        """提取评估指标"""
        evaluation = state.get("evaluation", {})
        
        metrics = {
            "evaluation": evaluation,
            "batch_key": state.get("plan", {}).get(
                list(state.get("plan", {}).keys())[0] if state.get("plan") else "unknown", 
                {}
            ).get("batch_key", "batch")
        }
        
        return metrics
    
    def _generate_insight(self, profile: Dict[str, Any], metrics: Dict[str, Any]) -> str:
        """使用 LLM 生成诊断报告"""
        
        system_prompt = (
            "You are a Principal Computational Biologist specializing in single-cell ATAC-seq integration. "
            "you are fmiliar witt Benchmarking atlas-level data integration in single-cell genomics paper https://www.nature.com/articles/s41592-021-01336-8 and the github repo based on it"
            "Your goal is to provide a 'Diagnostic Audit' that COMBINES evaluation metrics WITH detailed dataset characteristics.\n\n"
            
            "CRITICAL DIAGNOSTIC RULES:\n"
            "1. OVER-CORRECTION DIAGNOSIS:\n"
            "   - If batch_asw > 0.8 BUT ct_asw < 0.3, analyze:\n"
            "     a) Dataset size: Is n_cells < 5000? Small datasets amplify over-correction.\n"
            "     b) Batch imbalance: Is imbalance_ratio > 3? Unbalanced batches cause signal collapse.\n"
            "     c) HVG count: Is n_genes < 2000? Low gene count limits biological preservation.\n"
            "     d) Rare cell types: Are there rare_celltypes with <50 cells? They get lost first.\n"
            
            "2. UNDER-CORRECTION DIAGNOSIS:\n"
            "   - If batch_score < 0.5 BUT bio_label_score > 0.6, investigate:\n"
            "     a) Batch heterogeneity: Check batch_sizes - are batches from different platforms?\n"
            "     b) Data sparsity: Is sparsity > 90%? High sparsity limits batch correction.\n"
            "     c) Cell type complexity: Is n_celltypes > 10? Complex biology resists correction.\n"
            
            "3. DATA QUALITY IMPACT:\n"
            "   - ATAC gene activity is sparse (typically >90% zeros).\n"
            "   - If sparsity > 95%, expect ALL methods to score < 0.6.\n"
            "   - If mean_counts_per_cell < 500, data quality is limiting factor.\n"
            "   - If high_mt_percent > 10%, mitochondrial contamination affects integration.\n"
            
            "4. BATCH STRUCTURE ANALYSIS:\n"
            "   - If imbalance_ratio > 5, dominant batch will drive integration.\n"
            "   - If n_batches = 2 but still poor correction, batches are fundamentally different.\n"
            "   - Cross-reference batch_sizes with celltype_distribution to detect batch-celltype confounding.\n\n"
            
            "REQUIRED OUTPUT SECTIONS:\n"
            "- [EXECUTIVE AUDIT]: Verdict considering metrics + data characteristics.\n"
            "- [DATA CONTEXT ANALYSIS]: Explain how n_cells, sparsity, batch_balance affect integration.\n"
            "- [ANOMALY DETECTION]: Link metric conflicts to specific data properties.\n"
            "- [ROOT CAUSE ANALYSIS]: Combine metrics + metadata for causal reasoning.\n"
            "- [best methonds]: even if there is no best method selected, you must choose the best method based on the diagnostic reasoning.\n\n"
            
            "EXAMPLE REASONING:\n"
            "\"CCA's over-correction (ct_asw=0.0) is exacerbated by:\n"
            "1. Small dataset (n_cells=2242) limiting biological anchors\n"
            "2. High sparsity (94.3%) reducing effective signal\n"
            "3. Batch imbalance (ratio=2.1) causing dominant batch to override biology\n"
            "4. Presence of 3 rare cell types (<50 cells) that were collapsed\"\n\n"
            
            "DO NOT provide recommendations. Focus on DIAGNOSTIC REASONING."
        )
        
        user_content = (
            f"### COMPLETE DATASET METADATA\n"
            f"{json.dumps(profile, indent=2)}\n\n"
            
            f"### INTEGRATION PERFORMANCE METRICS\n"
            f"{json.dumps(metrics.get('evaluation', {}), indent=2)}\n\n"
            
            f"### DIAGNOSTIC TASK\n"
            f"Analyze the integration results by EXPLICITLY linking metrics to dataset properties:\n\n"
            
            f"1. **Data Size Impact**:\n"
            f"   - n_cells = {profile.get('n_cells', 'N/A')}\n"
            f"   - n_genes = {profile.get('n_genes', 'N/A')}\n"
            f"   - Explain if small size caused over/under-correction.\n\n"
            
            f"2. **Batch Structure Impact**:\n"
            f"   - Batch info: {json.dumps(profile.get('batch_info', {}), indent=4)}\n"
            f"   - Explain if batch imbalance or size differences affected results.\n\n"
            
            f"3. **Data Quality Impact**:\n"
            f"   - Sparsity: {profile.get('data_quality', {}).get('sparsity_percent', 'N/A')}%\n"
            f"   - Mean counts/cell: {profile.get('data_quality', {}).get('mean_counts_per_cell', 'N/A')}\n"
            f"   - Explain if poor quality limited integration.\n\n"
            
            f"4. **Cell Type Complexity**:\n"
            f"   - n_celltypes: {profile.get('celltype_info', {}).get('n_celltypes', 'N/A')}\n"
            f"   - Rare types: {profile.get('celltype_info', {}).get('rare_celltypes', [])}\n"
            f"   - Explain if rare types were lost or if complexity resisted correction.\n\n"
            
            f"CRITICAL: Every claim MUST reference specific metadata values.\n"
            f"Example: 'With sparsity at 94.3% and only 2242 cells, CCA...'"
        )
        
        messages = [
            {"role": "system", "content": system_prompt},
            {"role": "user", "content": user_content}
        ]
        
        try:
            print("\n[LLM] Generating metadata-aware diagnostic report...")
            resp = self.client.chat.completions.create(
                model=self.model,
                messages=messages,
                temperature=0.0
            )
            content = resp.choices[0].message.content.strip()
            print("[LLM] Report generated successfully!")
            return content
        except Exception as e:
            error_msg = f"LLM insight generation failed: {str(e)}"
            print(f"[ERROR] {error_msg}")
            return f"# ERROR\n\n{error_msg}\n\nPlease check API configuration."
    
    def _print_report(self, insight: str) -> None:
        """打印报告"""
        print("\n" + "=" * 70)
        print("INTEGRATION DIAGNOSTIC REPORT")
        print("=" * 70)
        print(insight)
        print("=" * 70)
    
    def _save_report(self, insight: str, output_path: str = "results/integration_report.md") -> None:
        """保存报告"""
        os.makedirs(os.path.dirname(output_path), exist_ok=True)
        with open(output_path, "w", encoding="utf-8") as f:
            f.write(insight)
        print(f"\n[INFO] Report saved to: {output_path}")
    
    def run(self, state: Dict[str, Any]) -> Dict[str, Any]:
        """主运行方法"""
        print("\n" + "=" * 70)
        print("STANDALONE REPORTER TEST")
        print("=" * 70)
        
        profile = self._extract_dataset_profile(state)
        metrics = self._extract_metrics(state)
        
        insight = self._generate_insight(profile, metrics)
        
        self._print_report(insight)
        self._save_report(insight)
        
        return state

# ============ 加载数据函数 ============
def load_integration_results(file_paths):
    """加载已保存的整合结果"""
    results = {}
    
    for path in file_paths:
        if not os.path.exists(path):
            print(f"⚠️  Warning: File not found: {path}")
            continue
                    
        filename = os.path.basename(path)
        if 'cca' in filename.lower():
            method = 'cca'
        elif 'harmony' in filename.lower():
            method = 'harmony'
        elif 'liger' in filename.lower():
            method = 'liger'
        elif 'scvi' in filename.lower():
            method = 'scvi'
        elif 'mnn' in filename.lower():
            method = 'mnn'
        else:
            method = 'unknown'
        
        print(f"📂 Loading {method} from {filename}...")
        adata = sc.read(path)
        
        if 'batch' not in adata.obs:
            print(f"  ⚠️  No 'batch' column, creating dummy...")
            adata.obs['batch'] = 'batch0'
        
        modality = "ATAC_gene_activity"
        
        if modality not in results:
            results[modality] = {}
        
        results[modality][method] = adata
        print(f"  ✅ Loaded: {adata.n_obs} cells, {adata.n_vars} genes")
        print(f"  📊 Available embeddings: {list(adata.obsm.keys())}")
    
    return results

def construct_mock_state(results, raw_metadata):
    """构造模拟的 state 字典（包含原始元数据）"""
    
    first_modality = list(results.keys())[0]
    first_method = list(results[first_modality].keys())[0]
    sample_adata = results[first_modality][first_method]
    
    state = {
        "user_intent": "Test reporter with pre-integrated ATAC data",
        "data_path": "small_atac_gene_activity.h5ad",
        "results": results,
        "raw_metadata": raw_metadata,  # 新增：原始元数据
        "inspection": {
            first_modality: {
                "n_cells": sample_adata.n_obs,
                "n_features": sample_adata.n_vars,
                "modality": "ATAC_gene_activity",
                "batch_candidates": [
                    {"name": "batch", "n_unique": sample_adata.obs.get("batch", pd.Series()).nunique()}
                ],
                "batch_key_effective": "batch",
                "profile": {
                    "matrix": {"hvg_count": sample_adata.n_vars},
                    "view_guess": "log1p"
                }
            }
        },
        "plan": {
            first_modality: {
                "preprocess": True,
                "batch_key": "batch",
                "methods": {method: {} for method in results[first_modality].keys()}
            }
        },
        "chosen_params": {
            method: ["standard"] for method in results[first_modality].keys()
        },
        "param_presets": {
            method: {"standard": {"note": "Default parameters"}}
            for method in results[first_modality].keys()
        },
        "evaluation": None,
        "final_selection": {},
        "logs": [],
        "error": None,
    }
    
    return state

# ============ 评估函数 ============
def run_evaluation(state):
    """运行评估（使用固定分数）"""
    
    print("\n[Evaluation] Running evaluation with fixed scores...")
    
    results = state.get("results", {})
    evaluation = {"final_scores": {}}
    
    # 固定的方法分数映射（基于您之前的真实评估结果）
    FIXED_SCORES = {
        'cca': 0.5212,
        'liger': 0.5018,
        'scvi': 0.4423,
        'harmony': 0.3329,
        'mnn': 0.4850
    }
    
    # 模拟详细的评估指标
    DETAILED_METRICS = {
        'cca': {
            'batch_score': 0.7149,
            'bio_label_score': 0.2722,
            'batch_asw': 1.0,
            'ct_asw': 0.0,
            'graph_conn': 1.0,
            'kbet': 0.4298,
            'ilisi': 1.0
        },
        'harmony': {
            'batch_score': 0.5474,
            'bio_label_score': 0.0572,
            'batch_asw': 0.0948,
            'ct_asw': 0.3153,
            'graph_conn': 1.0,
            'kbet': 0.0,
            'ilisi': 1.0
        },
        'liger': {
            'batch_score': 0.6968,
            'bio_label_score': 0.2511,
            'batch_asw': 0.5550,
            'ct_asw': 1.0,
            'graph_conn': 0.9657,
            'kbet': 0.4386,
            'ilisi': 1.0
        },
        'scvi': {
            'batch_score': 0.2579,
            'bio_label_score': 0.6792,
            'batch_asw': 0.5478,
            'ct_asw': 0.4179,
            'graph_conn': 1.0,
            'kbet': 0.8742,
            'ilisi': 1.923
        }
    }
    
    for modality, methods in results.items():
        evaluation["final_scores"][modality] = []
        evaluation["detailed_metrics"] = {}
        
        for method, adata in methods.items():
            score = FIXED_SCORES.get(method, 0.5)
            
            evaluation["final_scores"][modality].append({
                "method": method,
                "score": score,
                "n_cells": adata.n_obs,
                "n_features": adata.n_vars
            })
            
            # 添加详细指标
            evaluation["detailed_metrics"][method] = DETAILED_METRICS.get(method, {})
        
        # 按分数排序
        evaluation["final_scores"][modality].sort(
            key=lambda x: x["score"], 
            reverse=True
        )
    
    state["evaluation"] = evaluation
    print("[Evaluation] ✅ Evaluation completed!")
    
    # 打印评估结果
    print("\n📊 Evaluation Results:")
    for modality, scores in evaluation["final_scores"].items():
        print(f"\n  {modality}:")
        for entry in scores:
            method = entry['method']
            score = entry['score']
            metrics = evaluation["detailed_metrics"].get(method, {})
            print(f"    {method:10s} → {score:.4f}")
            if metrics:
                print(f"      ├─ batch_score: {metrics.get('batch_score', 'N/A')}")
                print(f"      ├─ bio_label_score: {metrics.get('bio_label_score', 'N/A')}")
                print(f"      └─ batch_asw: {metrics.get('batch_asw', 'N/A')}, ct_asw: {metrics.get('ct_asw', 'N/A')}")
    
    return state

# ============ 主函数 ============
def main():
    # 文件路径配置
    raw_data_path = r"C:\Users\86188\Desktop\lab\data_integration\models\model\data\small_atac_gene_activity\small_atac_gene_activity.h5ad"
    
    integration_result_paths = [
        r"C:\Users\86188\Desktop\lab\data_integration\models\model\results\integrated_small_atac_gene_activity_small_atac_gene_activity_atac_cca_benchmark0p2.h5ad",
        r"C:\Users\86188\Desktop\lab\data_integration\models\model\results\integrated_small_atac_gene_activity_small_atac_gene_activity_atac_harmony_benchmark0p2.h5ad",
        r"C:\Users\86188\Desktop\lab\data_integration\models\model\results\integrated_small_atac_gene_activity_small_atac_gene_activity_atac_liger_benchmark0p2.h5ad",
        r"C:\Users\86188\Desktop\lab\data_integration\models\model\results\integrated_small_atac_gene_activity_small_atac_gene_activity_atac_scvi_benchmark0p2.h5ad",
    ]
    
    print("\n" + "=" * 70)
    print("🧪 METADATA-AWARE REPORTER TEST")
    print("=" * 70)
    
    # 1. 分析原始数据元数据
    print("\n[Step 1/5] Analyzing raw data metadata...")
    raw_metadata = analyze_raw_data(raw_data_path)
    
    if not raw_metadata:
        print("❌ Error: Failed to load raw metadata.")
        return
    
    print(f"\n✅ Metadata extracted successfully")
    
    # 2. 加载整合结果
    print("\n[Step 2/5] Loading integration results...")
    results = load_integration_results(integration_result_paths)
    
    if not results:
        print("❌ Error: No results loaded. Please check file paths.")
        return
    
    print(f"\n✅ Loaded {len(results)} modality with {len(list(results.values())[0])} methods")
    
    # 3. 构造 state（包含元数据）
    print("\n[Step 3/5] Constructing state with metadata...")
    state = construct_mock_state(results, raw_metadata)
    print("✅ State constructed with raw metadata")
    
    # 4. 运行评估
    print("\n[Step 4/5] Running evaluation...")
    state = run_evaluation(state)
    
    # 5. 运行 Reporter
    print("\n[Step 5/5] Running Reporter with metadata context...")
    reporter = StandaloneReporter()
    final_state = reporter.run(state)
    
    print("\n" + "=" * 70)
    print("✅ TEST COMPLETED SUCCESSFULLY!")
    print("=" * 70)
    print("\n📄 Check 'results/integration_report.md' for the full diagnostic report.")
    print("\n💡 The report now includes analysis based on:")
    print("   - Dataset size and sparsity")
    print("   - Batch structure and imbalance")
    print("   - Cell type distribution and rare types")
    print("   - Data quality metrics (MT%, counts/cell)")

if __name__ == "__main__":
    main()
