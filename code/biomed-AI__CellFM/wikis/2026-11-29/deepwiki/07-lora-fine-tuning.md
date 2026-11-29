# LoRA Fine-tuning

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [__pycache__/lora.cpython-39.pyc](__pycache__/lora.cpython-39.pyc)

</details>



Low-Rank Adaptation (LoRA) is a parameter-efficient fine-tuning technique implemented in CellFM that allows for adaptation of the pre-trained foundation model to specific tasks with significantly fewer trainable parameters. This page explains how LoRA works in CellFM, how to use it, and when it's beneficial for different applications.

## Overview of LoRA in CellFM

LoRA enables efficient fine-tuning by freezing the majority of the model parameters and adding small trainable "update matrices" that are applied through a low-rank decomposition. In CellFM, LoRA is primarily applied to the retention layers in the model backbone, which represent the most parameter-heavy components of the architecture.

```mermaid
flowchart TB
    subgraph "CellFM Architecture with LoRA"
        Input["Input Data<br>(Gene Expression)"] --> Embedding["Gene Embedding Layer"]
        Embedding --> ValueEncoder["Value Encoder"]
        
        subgraph "Retention Layers"
            ValueEncoder --> RetLayer["Retention Layer 1"]
            RetLayer --> RetLayer2["Retention Layer 2"]
            RetLayer2 --> RetLayerN["Retention Layer N"]
            
            subgraph "LoRA Implementation" 
                LoRA["lora_block"] -.-> RetLayer
                LoRA -.-> RetLayer2
                LoRA -.-> RetLayerN
            end
        end
        
        RetLayerN --> Output["Classification Head<br>or Downstream Task"]
    end
```

Sources: [readme.md:61-62](), [tutorials/CellAnnotation/CellAnnotation_finetune.ipynb:414-415](), [tutorials/CellAnnotation/CellAnnotation_finetune.ipynb:474-475]()

## LoRA Block Implementation

The core of CellFM's LoRA implementation is the `lora_block` class, which provides a low-rank approximation of weight updates. Instead of updating the entire weight matrix during fine-tuning, LoRA uses two smaller matrices that, when multiplied together, approximate the weight update.

```mermaid
flowchart LR
    subgraph "lora_block"
        Input["x<br>Input Features"] --> A["A Matrix<br>(Down-projection)"]
        A --> B["B Matrix<br>(Up-projection)"]
        B --> Scale["Scale by alpha"]
        Scale --> Output["LoRA Output"]
        
        Original["Original Weights<br>(Frozen)"] --> Sum(("+"))
        Output --> Sum
        Sum --> FinalOutput["Final Output"]
    end
    
    style A fill:#f9f9f9
    style B fill:#f9f9f9
    style Original fill:#f9f9f9
    style Scale fill:#f9f9f9
```

Sources: [__pycache__/lora.cpython-39.pyc]()

The `lora_block` has the following key components:

- **A**: A down-projection matrix that reduces the dimensionality from input dimensions to hidden dimensions (LoRA rank)
- **B**: An up-projection matrix that projects back from hidden dimensions to output dimensions
- **Alpha**: A scaling factor applied to the output of the LoRA block
- **Matrix Multiplication**: Combines the outputs of A and B to form the low-rank update

## How to Use LoRA in CellFM

CellFM provides straightforward options for enabling LoRA during fine-tuning:

### Command-line Usage

When fine-tuning with the training script, you can enable LoRA by specifying the `--lora` parameter:

```
python train.py --data HumanPBMC --batch 4 --epoch 5 --load_pretrain --lora 32
```

The value provided to `--lora` (e.g., 32) represents the hidden dimension or rank of the LoRA block. Higher values provide more expressive power but require more parameters.

### In Code Usage

When using CellFM in notebooks or custom code, you can enable LoRA by setting the appropriate configuration parameter:

```python
# Configure LoRA with rank 32 or 64
cfg = Config()
cfg.lora = 32  # Common values are 0 (disabled), 32, or 64

# When LoRA is enabled, freeze all parameters except LoRA matrices
if cfg.lora > 0:
    freeze_module(model.extractor, ["lora"])
```

Sources: [readme.md:56-62](), [tutorials/CellAnnotation/CellAnnotation_finetune.ipynb:424-425](), [tutorials/CellAnnotation/CellAnnotation_finetune.ipynb:474-475]()

## Parameter Efficiency with LoRA

One of the key advantages of LoRA is significant parameter efficiency during fine-tuning. The table below illustrates the difference in trainable parameters between full fine-tuning and LoRA:

| Fine-tuning Method | Trainable Parameters | Memory Usage | Training Speed |
|--------------------|---------------------|--------------|----------------|
| Full Fine-tuning   | All parameters      | High         | Slower         |
| LoRA (rank=32)     | ~0.1% of parameters | Low          | Faster         |
| LoRA (rank=64)     | ~0.2% of parameters | Low          | Faster         |

This parameter efficiency is particularly important when fine-tuning CellFM for specific downstream tasks with limited computational resources.

## LoRA Technical Implementation

In CellFM, the LoRA implementation consists of a specialized neural network block that updates weights through low-rank matrices:

1. For a layer with weight matrix W, instead of updating W directly, LoRA adds a low-rank update ΔW = AB where:
   - A is a matrix with dimensions (output_dim × rank)
   - B is a matrix with dimensions (rank × input_dim)
   - rank << min(output_dim, input_dim)

2. During forward pass, the computation becomes:
   - y = x(W + αAB) = xW + αx(AB)
   - where α is a scaling factor

3. In the code implementation, this is achieved through the `update_weight` and `construct` methods:
   - `update_weight`: Computes the effective weight update
   - `construct`: Applies the LoRA transformation during forward pass

```mermaid
flowchart TD
    subgraph "LoRA Fine-tuning Process"
        Original["Original CellFM Model"] --> Freeze["Freeze Original Parameters"]
        Freeze --> AddLoRA["Add LoRA Modules<br>to Retention Layers"]
        AddLoRA --> Train["Train Only LoRA Parameters"]
        Train --> Deploy["Deploy Model with<br>Original + LoRA Weights"]
    end
```

Sources: [__pycache__/lora.cpython-39.pyc](), [tutorials/CellAnnotation/CellAnnotation_finetune.ipynb:474-475]()

## When to Use LoRA Fine-tuning

LoRA fine-tuning is particularly beneficial in the following scenarios:

1. **Limited computational resources**: When you don't have access to high-end GPUs or TPUs
2. **Quick adaptation**: When you need to rapidly adapt CellFM to a new dataset or task
3. **Multiple specialized models**: When maintaining multiple fine-tuned versions of CellFM for different tasks
4. **Avoiding catastrophic forgetting**: When you want to retain the general knowledge from pre-training while adapting to specific tasks

### Selecting LoRA Rank

The choice of LoRA rank affects the trade-off between parameter efficiency and model expressivity:

- **Rank 32**: Suitable for most fine-tuning tasks, provides a good balance between efficiency and expressivity
- **Rank 64**: More expressive, suitable for complex tasks or when rank 32 doesn't achieve desired performance
- **Rank 0**: Disables LoRA, reverting to full fine-tuning

Sources: [tutorials/CellAnnotation/CellAnnotation_finetune.ipynb:424](), [readme.md:61-62]()

## Application Examples

CellFM with LoRA fine-tuning has been demonstrated across various applications:

### Cell Type Annotation

LoRA enables efficient fine-tuning of CellFM for cell type annotation, allowing rapid adaptation to new tissue types or datasets. By freezing the main backbone parameters and only updating LoRA matrices, the model maintains general gene expression understanding while learning tissue-specific patterns.

### Gene Function Prediction

For gene function prediction tasks, LoRA fine-tuning can be used to adapt CellFM to specific function categories or ontologies, balancing the general understanding of gene relationships with task-specific requirements.

Sources: [tutorials/CellAnnotation/CellAnnotation_finetune.ipynb:412-415]()

## Conclusion

LoRA fine-tuning provides an efficient and effective way to adapt the CellFM foundation model to specific tasks and datasets. By significantly reducing the number of trainable parameters, LoRA enables fine-tuning on resource-constrained hardware while maintaining performance comparable to full fine-tuning. This approach is particularly valuable in the single-cell transcriptomics domain, where adapting to new cell types, tissues, or experimental conditions is frequently necessary.

For information about the full training process, see [Training CellFM](#4).

---