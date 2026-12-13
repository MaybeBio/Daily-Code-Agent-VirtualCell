"""Dataset registry, model tier configs, and experiment presets for scBridge-FM."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any


@dataclass(frozen=True)
class ModelTierConfig:
    name: str
    n_genes: int
    d_model: int
    n_layers: int
    n_heads: int
    ffn_mult: float
    dropout: float
    use_grad_checkpoint: bool
    batch_size: int
    grad_accum: int
    description: str


MODEL_TIERS: dict[str, ModelTierConfig] = {
    "light": ModelTierConfig(
        name="light",
        n_genes=512,
        d_model=128,
        n_layers=4,
        n_heads=4,
        ffn_mult=2.5,
        dropout=0.1,
        use_grad_checkpoint=False,
        batch_size=64,
        grad_accum=1,
        description="轻量级基因基础模型（512 基因 / 4 层，适配 macOS 8GB / Intel / 纯 CPU 秒级推理）",
    ),
    "base": ModelTierConfig(
        name="base",
        n_genes=1024,
        d_model=256,
        n_layers=6,
        n_heads=8,
        ffn_mult=2.5,
        dropout=0.1,
        use_grad_checkpoint=True,
        batch_size=64,
        grad_accum=1,
        description="标准主力模型（1024 基因 / 6 层 BioGraph-ISAB，适配 Apple Silicon 16GB+ MPS 与主流 GPU）",
    ),
    "large": ModelTierConfig(
        name="large",
        n_genes=2048,
        d_model=384,
        n_layers=8,
        n_heads=8,
        ffn_mult=2.5,
        dropout=0.1,
        use_grad_checkpoint=True,
        batch_size=32,
        grad_accum=2,
        description="高能旗舰模型（2048 基因 / 8 层 20.07M 参数，充分释放 RTX 4060 8GB BF16 + 32GB RAM）",
    ),
}


@dataclass(frozen=True)
class RemoteDatasetFile:
    dataset_key: str
    split_role: str  # "train" | "test" | "atlas"
    repo_id: str
    repo_path: str
    local_relpath: str
    sha256: str
    size_bytes: int


DATASET_FILES: list[RemoteDatasetFile] = [
    # 1. Nature Methods scGPT Human Pancreas (Cross-Batch / Cross-Platform)
    RemoteDatasetFile(
        dataset_key="hpancreas",
        split_role="train",
        repo_id="zjh3417/aivc-bench-dataset-scgpt-hpancreas",
        repo_path="data/demo_train.h5ad",
        local_relpath="hpancreas/demo_train.h5ad",
        sha256="7247543fb836e5e786e5247bbae06f9afe58565e9e832d4e9dfb76d14f49828d",
        size_bytes=128110512,
    ),
    RemoteDatasetFile(
        dataset_key="hpancreas",
        split_role="test",
        repo_id="zjh3417/aivc-bench-dataset-scgpt-hpancreas",
        repo_path="data/demo_test.h5ad",
        local_relpath="hpancreas/demo_test.h5ad",
        sha256="abfa3362c66d1581771f5d877ee6c7d525699a4ad8f84118a886fb8c4be94e3e",
        size_bytes=51122476,
    ),
    # 2. Nature Methods scGPT Human Myeloid Immune (Pan-Cancer Cross-Cohort)
    RemoteDatasetFile(
        dataset_key="myeloid",
        split_role="train",
        repo_id="zjh3417/aivc-bench-dataset-scgpt-mye",
        repo_path="data/reference_adata.h5ad",
        local_relpath="myeloid/reference_adata.h5ad",
        sha256="8d35f5259c2377f17acbabcb7b842818b77918557012194187adde6950053462",
        size_bytes=121532404,
    ),
    RemoteDatasetFile(
        dataset_key="myeloid",
        split_role="test",
        repo_id="zjh3417/aivc-bench-dataset-scgpt-mye",
        repo_path="data/query_adata.h5ad",
        local_relpath="myeloid/query_adata.h5ad",
        sha256="69890605d058840ef93cc1920638bdb6b9296a6b80fa98f5f0cff7b33afb6c2c",
        size_bytes=43181802,
    ),
    # 3. Nature Methods scGPT Multiple Sclerosis (Human Brain/CNS Cross-Condition)
    RemoteDatasetFile(
        dataset_key="ms",
        split_role="train",
        repo_id="zjh3417/aivc-bench-dataset-scgpt-ms",
        repo_path="data/c_data.h5ad",
        local_relpath="ms/c_data.h5ad",
        sha256="ff081db156e6faa6956618e67694ed1beab111075759963e7a24a5d98c735f3a",
        size_bytes=20587304,
    ),
    RemoteDatasetFile(
        dataset_key="ms",
        split_role="test",
        repo_id="zjh3417/aivc-bench-dataset-scgpt-ms",
        repo_path="data/filtered_ms_adata.h5ad",
        local_relpath="ms/filtered_ms_adata.h5ad",
        sha256="b7134372c16764b650cc90171471a9125a6100a9f71d0bf091ea2f33430a54cb",
        size_bytes=47111560,
    ),
    # 4. Human Lung Atlas (Multi-Batch Organ Corpus for Pan-Organ Pretraining + Cross-Batch)
    RemoteDatasetFile(
        dataset_key="lung",
        split_role="atlas",
        repo_id="zjh3417/aivc-bench-dataset-cellfm-lung",
        repo_path="data/Lung.h5ad",
        local_relpath="lung/Lung.h5ad",
        sha256="93166609dd72c869bccd718a4f620a56ca5a6e23f6f3c432befad21d1aab0f27",
        size_bytes=47525568,
    ),
    # 5. Human PBMC 10K (Extra Immune Atlas for Pan-Organ Pretraining)
    RemoteDatasetFile(
        dataset_key="pbmc10k",
        split_role="atlas",
        repo_id="zjh3417/aivc-bench-dataset-pbmc-10k",
        repo_path="data/PBMC_10K.h5ad",
        local_relpath="pbmc10k/PBMC_10K.h5ad",
        sha256="8806f199b15a5b948c0c22e96b080d3728f3c2f707d17768a1fa7b1e438a072f",
        size_bytes=50541476,
    ),
]

HF_MIRROR_ENDPOINTS: tuple[str, ...] = (
    "https://hf-mirror.com",
    "https://huggingface.co",
)

BENCHMARK_METADATA: dict[str, dict[str, Any]] = {
    "hpancreas": {
        "display_name": "Human Pancreas (跨平台胰腺单细胞图谱)",
        "tissue": "Human Pancreas",
        "description": "融合多个测序平台与研究队列的人类胰岛及外分泌单细胞基准（scGPT / scIB 经典任务）",
    },
    "myeloid": {
        "display_name": "Pan-Cancer Myeloid (跨癌种髓系免疫图谱)",
        "tissue": "Human Immune / Myeloid",
        "description": "跨肿瘤队列髓系免疫亚群参考集至未见癌种查询集迁移基准（scGPT 经典任务）",
    },
    "ms": {
        "display_name": "Multiple Sclerosis CNS (健康→多发性硬化脑图谱)",
        "tissue": "Human Brain / CNS",
        "description": "健康对照样本训练至多发性硬化病变脑组织跨状态迁移基准（scGPT 经典任务）",
    },
    "lung": {
        "display_name": "Human Lung Atlas (人类肺部多批次图谱)",
        "tissue": "Human Lung",
        "description": "多中心人类肺组织上皮与免疫细胞单细胞图谱",
    },
    "pbmc10k": {
        "display_name": "Human PBMC 10K (人类外周血免疫图谱)",
        "tissue": "Human PBMC",
        "description": "人类外周血单个核细胞免疫谱，用于多器官自监督预训练扩展",
    },
}
