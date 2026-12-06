# System Architecture

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [README.md](README.md)
- [model.py](model.py)

</details>



## Purpose and Scope

This document describes the high-level architecture of the UniCure foundation model system, including the integration of multimodal foundation models, core architectural components, and the overall system design principles. It covers the structural organization of models, data flow patterns, and training infrastructure design.

For detailed implementation specifics of individual components, see [Core Components](#4). For practical usage instructions, see [Usage Guide](#5). For training procedures and workflows, see [Training Infrastructure](#4.3).

## Overall System Architecture

The UniCure system implements a hierarchical multimodal foundation model architecture that integrates biological and chemical knowledge for predicting transcriptomic drug responses.

### Core System Design

```mermaid
graph TB
    subgraph "Foundation_Models" ["Foundation Models"]
        UCE["UCE\n(Universal Cell Embedding)\nOmics Foundation Model"]
        UniMol["Uni-mol\nChemical Foundation Model"]
    end
    
    subgraph "UniCure_Core" ["UniCure Core System"]
        TransformerModel["TransformerModel\n33-layer transformer\nd_model: 1280, nhead: 20"]
        UCE_LoRA["UCE_MHAttenLoRA\nLoRA adaptation layers 23-33"]
        UniCure_Main["UniCure\nSliding-window cross-attention\nFlexPert mechanism"]
    end
    
    subgraph "Fine_Tuned_Variants" ["Fine-tuned Model Variants"]
        UniCureFTsc["UniCureFTsc\nSingle-cell: 978→1923"]
        UniCureFTtahoe["UniCureFTtahoe\nTahoe: 1923→2990"]
        UniCureFT["UniCureFT\nGeneral fine-tuning"]
        UniCureFT2["UniCureFT2\nAlternative variant"]
    end
    
    subgraph "Training_Components" ["Training Components"]
        MMDLoss["MMDLoss\nDistribution matching"]
        WeightedMSELoss["WeightedMSELoss\nGene expression prediction"]
    end
    
    UCE --> UCE_LoRA
    UniMol --> UniCure_Main
    TransformerModel --> UCE_LoRA
    UCE_LoRA --> UniCure_Main
    UniCure_Main --> UniCureFTsc
    UniCureFTsc --> UniCureFTtahoe
    UniCure_Main --> UniCureFT
    UniCure_Main --> UniCureFT2
    
    MMDLoss --> UniCure_Main
    WeightedMSELoss --> UniCure_Main
```

**Sources:** [model.py:71-131](), [model.py:133-255](), [model.py:257-331](), [README.md:6-10]()

## Foundation Model Integration

The system integrates two distinct foundation models through a unified multimodal architecture:

### Biological Foundation (UCE Integration)

```mermaid
graph LR
    subgraph "UCE_Integration" ["UCE Foundation Model Integration"]
        UCE_Pretrained["33l_8ep_1024t_1280.torch\nPre-trained UCE weights"]
        Token_Embeddings["all_tokens.torch\nGene token embeddings"]
        Species_Data["species_chrom.csv\nSpecies chromosome data"]
        
        UCE_MHAttenLoRA["UCE_MHAttenLoRA\nmhatten_lora.py\nLoRA adaptation"]
        
        TransformerModel_Base["TransformerModel\n33 layers, d_model=1280"]
    end
    
    subgraph "Chemical_Integration" ["Chemical Foundation Integration"]
        UniMol_Embeddings["Uni-mol\nDrug embeddings\n512-dimensional"]
    end
    
    UCE_Pretrained --> UCE_MHAttenLoRA
    Token_Embeddings --> UCE_MHAttenLoRA
    Species_Data --> UCE_MHAttenLoRA
    TransformerModel_Base --> UCE_MHAttenLoRA
    
    UCE_MHAttenLoRA --> UniCure_System["UniCure\nMultimodal integration"]
    UniMol_Embeddings --> UniCure_System
```

**Sources:** [README.md:70-78](), [model.py:142](), [model.py:211-217]()

## Core Architectural Components

### FlexPert Sliding-Window Cross-Attention

The `UniCure` class implements the FlexPert mechanism through sliding-window cross-attention for flexible drug-cell interaction modeling:

| Component | Configuration | Purpose |
|-----------|---------------|---------|
| `drug_window_size` | 32 | Drug embedding window size |
| `drug_slide_step` | 16 | Drug window sliding step |
| `cell_window_size` | 32 | Cell embedding window size |
| `cell_slide_step` | 16 | Cell window sliding step |
| `hidden_dim` | 64 | Cross-attention hidden dimension |

```mermaid
graph TB
    subgraph "FlexPert_Architecture" ["FlexPert Cross-Attention Architecture"]
        Cell_Embeddings["cell_emb\n1280-dimensional\nUCE output"]
        Drug_Embeddings["drug_emb\n512-dimensional\nUni-mol output"]
        
        Cell_Windows["cell_sw_embed\nSlidding windows\nkernel_size=(1,32)\nstride=(1,16)"]
        Drug_Windows["drug_sw_embed\nSliding windows\nkernel_size=(1,32)\nstride=(1,16)"]
        
        Query_Map["query_map\nLinear(32, 64)\nQ = cell"]
        Key_Map["key_map\nLinear(32, 64)\nK = drug"]
        Value_Map["value_map\nLinear(32, 64)\nV = drug"]
        
        Cross_Attention["Cross-Attention\nsoftmax(Q·K^T/√d)·V"]
        Fusion_Decoder["fusion_decoder\nLinear layers"]
        Final_Decoder["decoder\nLinear(hidden_dim*windows, output_size)"]
    end
    
    Cell_Embeddings --> Cell_Windows
    Drug_Embeddings --> Drug_Windows
    
    Cell_Windows --> Query_Map
    Drug_Windows --> Key_Map
    Drug_Windows --> Value_Map
    
    Query_Map --> Cross_Attention
    Key_Map --> Cross_Attention
    Value_Map --> Cross_Attention
    
    Cross_Attention --> Fusion_Decoder
    Fusion_Decoder --> Final_Decoder
```

**Sources:** [model.py:133-255](), [model.py:219-244](), [README.md:7]()

## Model Hierarchy

The system implements a hierarchical model structure with base models and specialized fine-tuned variants:

### Base Model Architecture

```mermaid
graph TD
    subgraph "Base_Architecture" ["Base Model Architecture"]
        TransformerModel_Core["TransformerModel\ntoken_dim → d_model: 1280\nnhead: 20, nlayers: 33\ndropout: 0.05"]
        
        Encoder_Block["encoder\nLinear(token_dim, d_model)\nGELU + LayerNorm"]
        
        Transformer_Stack["transformer_encoder\nTransformerEncoderLayer × 33"]
        
        Decoder_Block["decoder\nfull_block chains\n→ output_dim"]
        
        Binary_Decoder["binary_decoder\nLinear(output_dim + 1280, 1)\nFor binary predictions"]
    end
    
    subgraph "UniCure_Integration" ["UniCure Integration Layer"]
        UniCure_Model["UniCure\nMultimodal integration\nFlexPert mechanism"]
    end
    
    subgraph "Fine_Tuned_Models" ["Fine-tuned Variants"]
        FTsc["UniCureFTsc\n978 → 1923 genes\nSingle-cell adaptation"]
        FTtahoe["UniCureFTtahoe\n1923 → 2990 genes\nTahoe dataset adaptation"]
        FT["UniCureFT\nResidual adaptation\nα-weighted combination"]
        FT2["UniCureFT2\nDirect adaptation\nSimple fine-tuning"]
    end
    
    TransformerModel_Core --> UniCure_Model
    UniCure_Model --> FTsc
    FTsc --> FTtahoe
    UniCure_Model --> FT
    UniCure_Model --> FT2
```

**Sources:** [model.py:71-131](), [model.py:257-293](), [model.py:295-331]()

## Training Pipeline Architecture

The system implements a two-stage training pipeline with distinct modeling phases:

### Two-Stage Training Design

```mermaid
flowchart TD
    subgraph "Stage_1" ["Stage 1: Original State Modeling"]
        ESM2_Embeddings["ESM2 Embeddings\nProtein sequence embeddings"]
        Control_Data["Control Data\nBaseline cellular states"]
        Original_State_Training["train_original_state_model\nBaseline model training"]
        Original_State_Model["Original State Model\nCellular baseline representation"]
    end
    
    subgraph "Stage_2" ["Stage 2: Perturbation Modeling"]
        Cell_Drug_Embeddings["Cell + Drug Embeddings\nMultimodal input"]
        Perturbation_Training["train_perturbation_model\nFlexPert cross-attention"]
        MMD_Constraint["MMDLoss + Euclidean\nDistribution matching"]
        Perturbation_Model["Perturbation Model\nDrug response prediction"]
    end
    
    subgraph "Fine_Tuning_Chain" ["Sequential Fine-tuning"]
        Lincs2020["LINCS 2020\nBase training dataset"]
        Sciplex3["SciPlex3\nDomain-specific fine-tuning"]
        Sciplex4_Tahoe["SciPlex4 + Tahoe\nHigh-resolution adaptation"]
    end
    
    subgraph "Evaluation_Framework" ["Testing Framework"]
        Test_Perturbation["test_perturbation_model\nSingle perturbation testing"]
        Test_Multi["test_Multiperturbation_model\nMultiple perturbation testing"]
        Metrics["Evaluation Metrics\nPearson correlation, MSE"]
    end
    
    ESM2_Embeddings --> Original_State_Training
    Control_Data --> Original_State_Training
    Original_State_Training --> Original_State_Model
    
    Original_State_Model --> Cell_Drug_Embeddings
    Cell_Drug_Embeddings --> Perturbation_Training
    Perturbation_Training --> MMD_Constraint
    MMD_Constraint --> Perturbation_Model
    
    Perturbation_Model --> Lincs2020
    Lincs2020 --> Sciplex3
    Sciplex3 --> Sciplex4_Tahoe
    
    Perturbation_Model --> Test_Perturbation
    Sciplex4_Tahoe --> Test_Perturbation
    Test_Perturbation --> Test_Multi
    Test_Multi --> Metrics
```

**Sources:** [README.md:10](), Based on two-stage training approach described in system overview

## Data Flow Architecture

The system processes biological and chemical data through a structured pipeline from raw inputs to model predictions:

### End-to-End Data Processing

```mermaid
flowchart LR
    subgraph "Raw_Data_Sources" ["Raw Data Sources"]
        LINCS_Data["LINCS Dataset\n1.8M+ perturbation profiles\n22k compounds, 166 cell types"]
        SciPlex_Data["SciPlex Dataset\nSingle-cell perturbations"]
        PTC_Data["PTC Dataset\nTahoe cohort data"]
    end
    
    subgraph "Data_Processing" ["Data Processing Pipeline"]
        Preprocessing["preprocessing.py\nESM2 embeddings\nCell sentences\nDrug embeddings"]
        
        CellDrugDataset["CellDrugDataset\ndataloader.py\nStandard cell-drug pairs"]
        TahoeCellDrugDataset["TahoeCellDrugDataset\ndataloader.py\nTahoe-specific data"]
        MultiDrugDataset["MultiDrugDataset\ndataloader.py\nMultiple perturbations"]
    end
    
    subgraph "Model_Processing" ["Model Processing"]
        UCE_Processing["UCE_MHAttenLoRA\nBiological embedding\ngeneration"]
        UniMol_Processing["Uni-mol Integration\nChemical embedding\nprocessing"]
        UniCure_Forward["UniCure.forward()\nMultimodal integration\nFlexPert attention"]
    end
    
    subgraph "Output_Generation" ["Output Generation"]
        Gene_Predictions["Gene Expression\nPredictions\n978/1923/2990 genes"]
        Embeddings["Cell Embeddings\n1280-dimensional"]
        Attention_Weights["Attention Weights\nDrug-cell interactions"]
    end
    
    LINCS_Data --> Preprocessing
    SciPlex_Data --> Preprocessing
    PTC_Data --> Preprocessing
    
    Preprocessing --> CellDrugDataset
    Preprocessing --> TahoeCellDrugDataset
    Preprocessing --> MultiDrugDataset
    
    CellDrugDataset --> UCE_Processing
    TahoeCellDrugDataset --> UCE_Processing
    MultiDrugDataset --> UCE_Processing
    
    UCE_Processing --> UniCure_Forward
    UniMol_Processing --> UniCure_Forward
    
    UniCure_Forward --> Gene_Predictions
    UniCure_Forward --> Embeddings
    UniCure_Forward --> Attention_Weights
```

**Sources:** [README.md:55-67](), [model.py:246-254](), Inferred from data pipeline structure

## Parameter-Efficient Architecture Design

The system employs LoRA (Low-Rank Adaptation) for parameter-efficient fine-tuning, targeting specific transformer layers:

| Component | Target Layers | Parameters | Purpose |
|-----------|---------------|------------|---------|
| `UCE_MHAttenLoRA` | Layers 23-33 | Low-rank matrices | Efficient UCE adaptation |
| `LoRA` rank | 4-16 | Configurable | Balance efficiency/expressiveness |
| `alpha` scaling | 1-32 | Configurable | LoRA contribution scaling |

The architecture preserves pre-trained foundation model knowledge while enabling task-specific adaptation through minimal parameter updates.

**Sources:** [README.md:8](), [model.py:142](), Based on LoRA implementation patterns

---