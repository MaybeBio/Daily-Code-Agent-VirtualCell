

Chemical Perturbation Modeling in CellFM combines the power of foundational cell representations with optimal transport theory to predict cellular responses to drug treatments. This approach enhances CellOT (Cellular Optimal Transport) with CellFM's sophisticated gene embedding capabilities, enabling accurate prediction of how cells respond to chemical perturbations at the transcriptomic level.

## Architecture Overview

The chemical perturbation framework integrates two major components: CellFM for gene expression representation and CellOT for optimal transport-based trajectory prediction. The architecture follows a two-stage process where CellFM first learns drug-specific cellular representations, which are then used by CellOT to model the transformation from control to perturbed states.

```mermaid
graph TB
    A[Input: Single-cell RNA-seq Data] --> B[CellFM Fine-tuning]
    B --> C[Drug-specific Embeddings]
    C --> D[CellOT Transport Model]
    D --> E[Perturbation Prediction]
    
    F[Control Cells] --> D
    G[Treated Cells] --> D
    
    H[Config Files] --> B
    H --> D
    
    subgraph "Stage 1: Representation Learning"
        B
        C
    end
    
    subgraph "Stage 2: Transport Prediction"
        D
        E
    end
```

## Implementation Pipeline

The workflow consists of three sequential steps that transform raw single-cell data into accurate perturbation predictions:

### Step 1: Data Preparation
The process begins with the sciplex dataset, which contains single-cell RNA-seq data across multiple drug treatments. The dataset is loaded and filtered for the specific drug of interest [readme.md](tutorials/ChemicalPerturbation/readme.md#L7-L9).

### Step 2: CellFM Fine-tuning
CellFM is fine-tuned on drug-specific data to learn perturbation-aware representations. The fine-tuning process uses a specialized architecture with:

- **CellwiseDecoder2**: Handles gene-specific decoding with attention mechanisms [finetune_sciplex.py](tutorials/ChemicalPerturbation/finetune_sciplex.py#L34-L83)
- **Backbone Network**: Main encoder-decoder architecture for cellular representation learning [finetune_sciplex.py](tutorials/ChemicalPerturbation/finetune_sciplex.py#L84-L265)

The training configuration includes:
- Learning rate: 1e-5 for fine-tuning [finetune_sciplex.py](tutorials/ChemicalPerturbation/finetune_sciplex.py#L374)
- Batch size: 32 cells [finetune_sciplex.py](tutorials/ChemicalPerturbation/finetune_sciplex.py#L357)
- Mask ratio: 0.4 for robust learning [finetune_sciplex.py](tutorials/ChemicalPerturbation/finetune_sciplex.py#L356)

### Step 3: CellOT Integration
The fine-tuned CellFM embeddings are integrated into CellOT for optimal transport-based prediction:

```bash
CUDA_VISIBLE_DEVICES=0 python train.py --outdir ./results/scrna-sciplex3/drug-trametinib/model-cellot-cellfm --config ./configs/tasks/sciplex3.yaml --config ./configs/models/cellot_cellfm.yaml --config.data.target trametinib --config.data.cellfm_emb 1
```

[readme.md](tutorials/ChemicalPerturbation/readme.md#L14-L18)

## Model Configuration

### CellOT-CellFM Configuration
The integrated model uses specific hyperparameters optimized for chemical perturbation:

| Parameter | Value | Description |
|-----------|-------|-------------|
| Hidden Units | [512, 512, 512, 512] | Neural network architecture [cellot_cellfm.yaml](tutorials/ChemicalPerturbation/configs/models/cellot_cellfm.yaml#L3) |
| Latent Dimension | 1536 | Embedding space dimension [cellot_cellfm.yaml](tutorials/ChemicalPerturbation/configs/models/cellot_cellfm.yaml#L4) |
| Learning Rate | 0.0001 | Optimizer learning rate [cellot_cellfm.yaml](tutorials/ChemicalPerturbation/configs/models/cellot_cellfm.yaml#L11) |
| Training Iterations | 100,000 | Maximum training steps [cellot_cellfm.yaml](tutorials/ChemicalPerturbation/configs/models/cellot_cellfm.yaml#L16) |

### Task Configuration
The sciplex3 task configuration specifies:
- Data type: single-cell RNA-seq [sciplex3.yaml](tutorials/ChemicalPerturbation/configs/tasks/sciplex3.yaml#L3)
- Source condition: control cells [sciplex3.yaml](tutorials/ChemicalPerturbation/configs/tasks/sciplex3.yaml#L4)
- Target condition: drug-treated cells [sciplex3.yaml](tutorials/ChemicalPerturbation/configs/tasks/sciplex3.yaml#L5)

## Core Components

### CellFM Model Architecture
The CellFM backbone implements a sophisticated encoder-decoder structure:

- **Encoder**: Multi-head attention with 48 heads and 1536 dimensions [cellfm.py](tutorials/ChemicalPerturbation/cellot_model/models/cellfm.py#L201-L204)
- **Decoder**: 6-layer transformer with 16 attention heads [cellfm.py](tutorials/ChemicalPerturbation/cellot_model/models/cellfm.py#L205-L208)
- **Configuration**: Comprehensive parameter settings for optimal performance [cellfm.py](tutorials/ChemicalPerturbation/cellot_model/models/cellfm.py#L188-L218)

### CellOT Transport Model
The optimal transport component includes:
- **Generator Network (g)**: Maps between source and target distributions [cellot.py](tutorials/ChemicalPerturbation/cellot_model/models/cellot.py#L103-L110)
- **Potential Network (f)**: Computes transport costs [cellot.py](tutorials/ChemicalPerturbation/cellot_model/models/cellot.py#L127-L133)
- **Distance Computation**: Wasserstein-2 distance for optimal transport [cellot.py](tutorials/ChemicalPerturbation/cellot_model/models/cellot.py#L134-L153)

## Model Loading and Integration

The system provides seamless integration between CellFM and CellOT through the `load_cellfm_model` function:

```python
def load_cellfm_model(drug):
    cfg = Config()
    gene_info_path = '../../csv/expand_gene_info.csv'
    gene_info = pd.read_csv(gene_info_path, index_col=0, header=0)
    geneset = {j:i+1 for i,j in enumerate(gene_info.index)}
    model = backbone(len(geneset), cfg)
    check_point_path = f'./checkpoint/sciplex_{drug}.ckpt'
    para = ms.load_checkpoint(check_point_path)
    ms.load_param_into_net(model, para)
    return model, geneset
```

[cellfm.py](tutorials/ChemicalPerturbation/cellot_model/models/cellfm.py#L221-L231)

## Evaluation Framework

The evaluation system supports comprehensive assessment of perturbation predictions:

- **Settings**: Both IID (in-distribution) and OOD (out-of-distribution) evaluation [evaluate.py](tutorials/ChemicalPerturbation/evaluate.py#L27-L29)
- **Metrics**: Multiple evaluation criteria including correlation and MMD loss [evaluate.py](tutorials/ChemicalPerturbation/evaluate.py#L43-L60)
- **Scalability**: Evaluation across different cell numbers (100 to 1500 cells) [evaluate.py](tutorials/ChemicalPerturbation/evaluate.py#L20-L21)

> [!TIP]
> The integration of CellFM embeddings with CellOT creates a powerful framework for chemical perturbation modeling, combining the strengths of representation learning with optimal transport theory to achieve state-of-the-art performance in predicting cellular responses to drug treatments.

## Training Process

The training pipeline orchestrates the entire workflow:

1. **Configuration Loading**: Parses YAML configurations for model and task parameters [train.py](tutorials/ChemicalPerturbation/train.py#L22-L30)
2. **Model Selection**: Automatically selects appropriate training function based on model type [train.py](tutorials/ChemicalPerturbation/train.py#L32-L44)
3. **Execution**: Runs training with comprehensive error handling and status tracking [train.py](tutorials/ChemicalPerturbation/train.py#L50-L70)

> [!TIP]
> The modular design allows for easy extension to new drugs and datasets, with the fine-tuning process adapting CellFM's foundational knowledge to specific perturbation contexts while maintaining generalization capabilities.

## Next Steps

For comprehensive understanding of the chemical perturbation capabilities, explore these related topics:

- **[Perturbation Response Analysis](14-perturbation-response-analysis)**: Broader context of perturbation modeling
- **[CellFM Core Model Design](5-cellfm-core-model-design)**: Deep dive into the foundational architecture
- **[Training Configuration and Hyperparameters](8-training-configuration-and-hyperparameters)**: Detailed training optimization strategies