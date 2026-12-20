

The GET model must bridge two fundamentally different genomic signals—**discrete motif hits** from DNA sequence and **continuous ATAC-seq accessibility** from chromatin state—into a unified representation that the downstream Transformer can consume. This page explains the two modules responsible for that bridge: **RegionEmbed**, which projects pooled motif features into a shared embedding space, and **ATACSplitPool**, which fuses ATAC signal with motif features through a convolution-and-pool attention mechanism before region embedding. Together, they transform per-base-pair motif scanner output and per-base-pair ATAC tracks into per-region token vectors—the "words" the Transformer reads.

## From Base-Pair Features to Region Tokens: The Big Picture

The Motif Scanner (covered in [Motif Scanner and PWM Encoding](4-motif-scanner-and-pwm-encoding)) produces a tensor of shape `(B, total_length, motif_dim)` where each position along `total_length` corresponds to a base pair and `motif_dim` is the number of motif channels (default 639). Similarly, the ATAC signal arrives as `(B, total_length)`. Both are stretched across all peaks concatenated end-to-end, with padding between peaks. The Region Embedding and ATAC Attention pipeline must accomplish three things: (1) split this long concatenated sequence back into individual peak regions, (2) fuse ATAC information with motif information within each region, and (3) produce fixed-dimension region tokens. The following diagram shows where these modules sit in the overall forward pass:

```mermaid
flowchart TD
    A["Motif Scanner Output<br/>(B, total_len, 639)"] --> B["ATACSplitPool"]
    C["ATAC Signal<br/>(B, total_len)"] --> B
    B -->|"forward_x<br/>Pure motif pooling"| D["x_region<br/>(B, N_peaks, 639)"]
    B -->|"forward_joint<br/>Motif + ATAC fusion"| E["joint_region<br/>(B, N_peaks, 161)"]
    D --> F["Concatenate<br/>(B, N_peaks, 800)"]
    E --> F
    F --> G["RegionEmbed<br/>Linear(800 → 768)"]
    G --> H["Region Embeddings<br/>(B, N_peaks, 768)"]
    H --> I["Transformer Encoder"]
```

Sources: [modules.py](get_model/model/modules.py#L82-L107), [modules.py](get_model/model/modules.py#L814-L892), [model.py](get_model/model/model.py#L316-L352)

## SplitPool: The Primitive for Per-Region Aggregation

Before understanding the ATAC-augmented variant, it is essential to understand the simpler **SplitPool** module it builds upon. SplitPool solves a core logistical problem: the input tensor concatenates all peaks of a sample along the length dimension, and each sample may have a different number of peaks with different lengths. The module must split, pool, and reassemble these into a uniform `(B, max_n_peaks, dim)` tensor.

The splitting logic relies on `chunk_size` (or `peak_split`), which is a flat list of lengths for every peak across every sample in the batch, plus sentinel zeros between samples. `torch.split` divides the flattened `(total_length × dim)` tensor into per-peak chunks. Each chunk is then pooled (mean or max) into a single vector. The reassembly uses a cumulative-sum index trick: `torch.cumsum(n_peaks + 1, 0)` computes boundaries between samples (the `+1` accounts for the inter-sample zero padding), and padding is applied so every sample reaches `max_n_peaks`.

```python
# Simplified core of SplitPool.forward
chunk_list = torch.split(x.reshape(-1, embed_dim), chunk_size, dim=0)
chunk_list = torch.vstack([pool(chunk) for chunk in chunk_list])

pool_idx = torch.cumsum(n_peaks + 1, 0)       # sample boundaries
pool_start = torch.cat([torch.tensor([0]), pool_idx[:-1]])
pool_end = pool_idx - 1

x = torch.stack([torch.cat([chunk_list[pool_start[i]:pool_end[i]],
             torch.zeros(max_n_peaks - n_peaks[i], embed_dim)]) 
             for i in range(batch_size)])
```

> [!TIP]
> The `+1` in `cumsum(n_peaks + 1)` is critical—it accounts for the zero-length sentinel chunk inserted between consecutive samples in the `chunk_size` list. Without it, sample boundaries would be off by one.

Sources: [modules.py](get_model/model/modules.py#L467-L571)

## ATACSplitPool: Fusing Chromatin Accessibility with Motif Features

**ATACSplitPool** extends SplitPool with a parallel ATAC processing and joint fusion pathway. It is the module referenced as `atac_attention` throughout the model configurations. The name reflects its function: ATAC signal is used as an **attention-like modulator** that re-weights and augments the motif representation through learned convolution filters.

### Configuration Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `pool_method` | str | `'mean'` | Aggregation method per peak (`'mean'` or `'max'`) |
| `motif_dim` | int | `639` | Number of motif channels from the scanner |
| `atac_kernel_num` | int | `161` | Output channels of ATAC 1D convolution |
| `joint_kernel_num` | int | `161` | Output channels of joint (motif+ATAC) convolution |
| `atac_kernel_size` | int | `3` | Kernel size for ATAC Conv1d |
| `joint_kernel_size` | int | `3` | Kernel size for joint Conv1d |
| `final_bn` | bool | `False` | Whether to apply batch normalization after concatenation |
| `binary_atac` | bool | `False` | Binarize ATAC signal (0/1) instead of log-transform |

Sources: [modules.py](get_model/model/modules.py#L814-L837)

### Architecture: Dual-Path Fusion

ATACSplitPool runs **two parallel pathways** and concatenates their outputs:

1. **The pure motif path** (`forward_x`): Identical to SplitPool—simply pools the motif scanner output per peak, producing `x_region` of shape `(B, N_peaks, 639)`.

2. **The joint motif+ATAC path** (`forward_joint`): This is where the ATAC attention mechanism lives. It proceeds through the following stages:

```mermaid
flowchart LR
    subgraph "Patch-Level Processing"
        A["Motif features<br/>(B, 639, L)"] -->|"MaxPool1d(25)"| B["x_pooled<br/>(B, 639, L/25)"]
        C["ATAC signal<br/>(B, 1, L)"] -->|"log10(x+1)<br/>or binarize"| D["Normalized ATAC"]
        D -->|"MaxPool1d(25)"| E["atac_pooled<br/>(B, 1, L/25)"]
        E -->|"Conv1d(1→161, k=3)"| F["ATAC features<br/>(B, 161, L/25)"]
        F -->|"BN + ReLU"| G["Activated ATAC"]
    end
    subgraph "Joint Fusion"
        B --> H["Concat<br/>(B, 800, L/25)"]
        G --> H
        H -->|"Conv1d(800→161, k=3)"| I["Joint features"]
        I -->|"BN + ReLU"| J["(B, 161, L/25)"]
    end
    subgraph "Region Pooling"
        J -->|"Transpose +<br/>SplitPool"| K["joint_region<br/>(B, N_peaks, 161)"]
    end
```

The joint path first **downsamples both signals by a factor of 25** using `MaxPool1d(25, stride=25)`, converting base-pair resolution into ~25bp "patches." The ATAC signal is then processed through its own Conv1d layer (1 → 161 channels), batch-normalized, and ReLU-activated. This learned ATAC representation is concatenated channel-wise with the downsampled motif features (639 + 161 = 800 channels) and passed through a joint Conv1d (800 → 161 channels), producing a compact fused representation. Finally, this patch-level representation is split-and-pooled per peak region exactly as in SplitPool, but using `patch_peak_split` (each peak's length divided by 25).

### ATAC Signal Preprocessing

ATACSplitPool offers two preprocessing strategies for the raw ATAC signal, controlled by the `binary_atac` flag:

- **Continuous mode** (default): `atac = torch.log10(atac + 1)` — log10 compression preserves the quantitative accessibility gradient while reducing dynamic range.
- **Binary mode**: `atac = (atac > 0).float()` — reduces ATAC to a binary open/closed signal, discarding magnitude information.

After joint fusion and region pooling, the joint output undergoes an additional `log2(x + 1)` compression before concatenation with the pure motif path. This double-compression strategy (log10 on input, log2 on output) stabilizes training by preventing the ATAC-derived features from dominating the concatenated representation.

Sources: [modules.py](get_model/model/modules.py#L839-L974)

### Final Output: Concatenation

The `forward` method concatenates the two pathways along the feature dimension:

```python
x_region = self.forward_x(x, peak_split, n_peaks, max_n_peaks)      # (B, N, 639)
joint_region = self.forward_joint(x, atac, peak_split, n_peaks, max_n_peaks)  # (B, N, 161)
joint_region = torch.log2(joint_region + 1)
x = torch.cat([x_region, joint_region], dim=2).contiguous()         # (B, N, 800)
```

The resulting 800-dimensional vector (639 motif + 161 joint) is the input to RegionEmbed. If `final_bn=True`, a `BatchNorm1d` is applied across the full 800 channels before returning.

Sources: [modules.py](get_model/model/modules.py#L865-L892)

## ATACSplitPoolMaxNorm: Adaptive Normalization Variant

A variant called **ATACSplitPoolMaxNorm** replaces the log-transform preprocessing with **max normalization** and adds running-max tracking for both pathways:

```python
# ATAC preprocessing: normalize by per-sample max instead of log-transform
atac = atac / (atac.max(1, keepdim=True)[0] + 1e-5)

# After pooling, normalize each feature by its running maximum
with torch.no_grad():
    self.running_max = torch.max(self.running_max,
        torch.max(x_region.view(-1, motif_dim), dim=0).values)
    self.running_max_joint = torch.max(self.running_max_joint,
        torch.max(joint_region.view(-1, joint_dim), dim=0).values)

x_region = x_region / (self.running_max.unsqueeze(0).unsqueeze(0) + 1e-5)
joint_region = joint_region / (self.running_max_joint.unsqueeze(0).unsqueeze(0) + 1e-5)
```

The `running_max` buffers are registered as persistent buffers (not parameters), meaning they are saved with model state but not updated by gradient descent. They track the global feature-wise maximum seen so far across training, enabling stable normalization without requiring a precomputed statistics pass. This variant is used in `GETPretrainMaxNorm` and `GETFinetuneMaxNorm` model configurations.

| Feature | ATACSplitPool | ATACSplitPoolMaxNorm |
|---------|---------------|----------------------|
| ATAC preprocessing | `log10(x+1)` | Per-sample max normalization |
| Feature normalization | None (or `final_bn`) | Running-max division |
| Output compression | `log2(x+1)` on joint path | None |
| State tracking | Stateless | `running_max`, `running_max_joint` buffers |
| Best for | General pretraining/fine-tuning | Scenarios with highly variable ATAC dynamic range |

Sources: [modules.py](get_model/model/modules.py#L977-L1026)

## RegionEmbed: Projecting to the Transformer's Latent Space

After ATACSplitPool produces the 800-dimensional region vectors, **RegionEmbed** projects them into the Transformer's embedding dimension (default 768). This is intentionally minimal—a single `nn.Linear` layer with no activation:

```python
class RegionEmbed(BaseModule):
    def __init__(self, cfg: RegionEmbedConfig):
        super().__init__(cfg)
        self.embed = nn.Linear(cfg.num_features, cfg.embed_dim)

    def forward(self, x, **kwargs):
        x = self.embed(x)
        return x
```

| Parameter | Default | Description |
|-----------|---------|-------------|
| `num_features` | `800` | Input dimension (639 motif + 161 joint) |
| `embed_dim` | `768` | Output dimension, must match Transformer's `hidden_size` |

The simplicity is deliberate. All representational power resides in the upstream ATACSplitPool fusion and the downstream Transformer encoder. RegionEmbed serves as a **linear adapter** that ensures dimensional compatibility while preserving the information structure built by the ATAC attention pathway. The `num_features` value must equal `motif_dim + joint_kernel_num` (default 639 + 161 = 800); a mismatch will raise a shape error at runtime.

> [!TIP]
> When using the `GETRegionPretrain` or `GETRegionFinetune` model variants—which bypass the Motif Scanner and ATACSplitPool entirely and accept pre-computed `region_motif` tensors directly—`num_features` should match the dimensionality of the external motif features (e.g., 283 for region-level motif counts), not the default 800.

Sources: [modules.py](get_model/model/modules.py#L82-L107)

## Integration in Model Forward Passes

The two modules always appear together in the same sequence. In `GETPretrain` and `GETFinetune`, the forward pass chains them as:

```python
x = self.motif_scanner(sample_peak_sequence, motif_mean_std)       # (B, total_len, 639)
x_original = self.atac_attention(x, sample_track, chunk_size,      # (B, N_peaks, 800)
                                  n_peaks, max_n_peaks)
x = self.region_embed(x_original)                                   # (B, N_peaks, 768)
```

The `x_original` (pre-embedding) representation is preserved for the **masked prediction pretraining objective**: the model must reconstruct `x_original` from the Transformer's masked output. In `GETFinetuneGBM`, `x_original` is also fed to an `ATACHead` that predicts per-region ATAC signal as an auxiliary task, creating a multi-task learning signal that reinforces the quality of the ATAC attention fusion.

Sources: [model.py](get_model/model/model.py#L340-L352), [model.py](get_model/model/model.py#L422-L430), [model.py](get_model/model/model.py#L461-L470)

## What Comes Next

With region tokens in hand, the next stage is the Transformer encoder that models inter-region relationships. The [Transformer Encoder with Flash Attention](6-transformer-encoder-with-flash-attention) page covers how these 768-dimensional region embeddings are processed through multi-head self-attention layers. For the pretraining objective that uses `x_original` as a reconstruction target, see [Pretraining with Masked Prediction](8-pretraining-with-masked-prediction). For configuration details on tuning `atac_kernel_num`, `joint_kernel_num`, and related hyperparameters, consult [Model Config YAML Reference](14-model-config-yaml-reference).