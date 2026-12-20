

The **Motif Scanner** is the sequence-level entry point of the GET framework — a biologically-informed Conv1d layer whose weights are initialized from curated Position Weight Matrices (PWMs) rather than random noise. It transforms raw one-hot DNA sequences into a per-position motif activity map, converting a 4-channel nucleotide signal into a hundreds-dimensional transcription factor binding representation. This design encodes decades of motif biology directly into the model's first computational layer, ensuring that downstream attention and prediction modules operate on features that are immediately interpretable as transcription factor binding scores.

## From MEME Files to Convolutional Kernels

The pipeline begins with `parse_meme_file`, which reads MEME-format PWM files and reshapes them into convolution-ready tensors. Each motif in the MEME file is a probability matrix of shape `(width, 4)` — one row per position, one column per nucleotide (A, C, G, T). The parser performs three critical transformations: **normalization by width**, **zero-padding to length 29**, and **stacking into a batch tensor**.

```python
# The normalization step: divide each row by motif width
current_motif["letter_prob_matrix"] /= current_motif["width"]
# The padding step: motifs shorter than 29bp get zero-padded
if current_motif["width"] < 29:
    current_motif["letter_prob_matrix"] = np.concatenate(
        (current_motif["letter_prob_matrix"], np.zeros((29 - current_motif["width"], 4))), axis=0)
```

The width-29 padding is significant: it matches the Conv1d kernel size, ensuring that every motif — regardless of its natural length — occupies the same spatial footprint in the convolution. The width-based normalization (`/= width`) converts per-position probabilities into a form that sums to 1 across the entire motif rather than per-position, which subtly changes the scaling properties when these matrices serve as convolution filters. The final output is a tensor of shape `(num_motifs, 29, 4)` and a list of motif names, ready for direct assignment as Conv1d weights.

Sources: [motif.py](get_model/model/motif.py#L4-L42)

## MotifScanner Architecture

The `MotifScanner` class wraps a `Conv1d → ReLU` sequential module with PWM-initialized weights. Its architecture is deceptively simple but encodes substantial biological structure:

```
Input:  (B, L, 4)   — one-hot DNA sequence across L positions
  ↓ permute to (B, 4, L) for Conv1d
Conv1d(4, num_kernel, kernel_size=29, padding='same')
  ↓
ReLU
  ↓ permute back to (B, L, num_kernel)
[Optional: reverse complement fusion]
[Optional: z-score normalization]
ReLU
  ↓
Output: (B, L, D)   — per-position motif binding activity
```

The Conv1d with `padding='same'` produces an output of the same spatial length as the input, meaning every nucleotide position gets a full motif scan. With kernel size 29, each output position represents the evidence for all motifs centered within a ±14bp window — a biologically appropriate receptive field for transcription factor binding.

Sources: [modules.py](get_model/model/modules.py#L129-L217)

## Reverse Complement Handling

DNA is double-stranded, and transcription factors can bind on either strand. The MotifScanner handles this by constructing **reverse complement kernels** from the forward PWMs and combining the scan results. The reverse complement of a PWM is computed by reversing both axes — flipping the sequence order and swapping the nucleotide identities:

```python
motifs_rev = motifs[:, ::-1, ::-1].copy()  # reverse both position and nucleotide axes
```

Two fusion strategies are available, controlled by `include_reverse_complement` and `bidirectional_except_ctcf`:

| Strategy | Config Flags | Kernel Count | Output Fusion | Output Dims |
|---|---|---|---|---|
| Unidirectional | `include_reverse_complement=False` | 637 | None | 637 |
| Standard bidirectional | `include_reverse_complement=True` | 637 × 2 = 1274 | `fwd + rev` per motif | 637 |
| CTCF-aware bidirectional | `include_reverse_complement=True` + `bidirectional_except_ctcf=True` | 637 × 2 = 1274 | `fwd + rev` for non-CTCF; separate CTCF_fwd, CTCF_rev appended | **639** |

The CTCF-aware mode is particularly important because CTCF is a **directional** transcription factor with distinct forward and reverse strand binding profiles that have different functional consequences in chromatin looping. By keeping CTCF forward and reverse scans as separate channels (appended at indices 637 and 638), the model can learn strand-specific CTCF effects while still aggregating other motifs bidirectionally.

> [!TIP]
> The CTCF index (77) is hardcoded in the forward pass, reflecting its position in the curated motif collection. If you change the PWM source file, verify that CTCF still resides at this index.

Sources: [modules.py](get_model/model/modules.py#L143-L217)

## PWM Loading and Weight Initialization

The `load_pwm_as_kernel` method orchestrates the full initialization pipeline. It downloads the consensus PWM collection from the Altius Institute's motif-clustering repository if not already cached locally, then calls `parse_meme_file` to extract the matrices:

```python
def load_pwm_as_kernel(self, pwm_path="https://resources.altius.org/~jvierstra/projects/motif-clustering-v2.1beta/consensus_pwms.meme", include_reverse_complement=True):
    # Download to local data/ directory if not present
    if not os.path.exists(f"{data_dir}/consensus_pwms.meme"):
        os.system(f"wget {pwm_path} -O {data_dir}/consensus_pwms.meme")
    motifs, motif_names = parse_meme_file(f"{data_dir}/consensus_pwms.meme")
    motifs_rev = motifs[:, ::-1, ::-1].copy()  # reverse complement
    motifs = torch.cat([motifs, motifs_rev], dim=0)  # stack fwd + rev
    return motifs.permute(0, 2, 1).float(), motif_names  # shape: (num_motifs*2, 4, 29)
```

The permutation from `(N, 29, 4)` to `(N, 4, 29)` aligns the tensor with PyTorch's Conv1d weight convention `(out_channels, in_channels, kernel_size)`. After construction, the PWM tensor is assigned directly to the Conv1d weight:

```python
if self.motif_prior:
    assert motifs.shape == self.motif[0].weight.shape
    self.motif[0].weight.data = motifs
```

This assertion is a critical sanity check — any mismatch between the parsed PWM count and the expected kernel count will raise an error before training begins.

Sources: [modules.py](get_model/model/modules.py#L177-L175)

## Learnable vs. Frozen Modes

The `learnable` flag controls whether the motif scanner weights participate in gradient updates:

| Mode | Config | Weight Gradient | Use Case |
|---|---|---|---|
| **Frozen (default)** | `learnable=False` | `requires_grad=False` | Preserves biological PWM fidelity; motif scores remain interpretable |
| **Learnable** | `learnable=True` | `requires_grad=True` | Allows PWMs to adapt to the training data; may improve accuracy at the cost of interpretability |

When frozen, the motif scanner functions as a **deterministic feature extractor** — its output is purely a function of the input sequence and the curated PWMs, which makes it possible to attribute downstream predictions directly to specific transcription factor binding events. When learnable, the Conv1d weights can deviate from their PWM initialization, effectively learning novel or refined motif representations from the data.

Sources: [modules.py](get_model/model/modules.py#L174-L175)

## Per-Position Z-Score Normalization

When `motif_prior=True`, the scanner supports optional z-score normalization via the `motif_mean_std` parameter passed at forward time. This normalization standardizes motif activation scores across different motifs, preventing motifs with naturally higher raw scores from dominating:

```python
def normalize_motif(self, x, motif_mean_std):
    return (x - motif_mean_std[:, 0, :].unsqueeze(1)) / motif_mean_std[:, 1, :].unsqueeze(1)
```

The `motif_mean_std` tensor has shape `(B, 2, D)` where dimension 1 indexes the running mean (index 0) and running standard deviation (index 1) for each of the D motif channels. The unsqueeze on dimension 1 broadcasts across the spatial (L) dimension. This normalization is applied **after** reverse complement fusion but **before** the final ReLU, ensuring that the thresholding behavior of ReLU operates on standardized scores.

Sources: [modules.py](get_model/model/modules.py#L197-L216)

## Configuration Reference

The `MotifScannerConfig` dataclass exposes the following parameters:

| Parameter | Type | Default | Description |
|---|---|---|---|
| `num_motif` | int | 637 | Number of forward-strand motifs from the PWM collection |
| `include_reverse_complement` | bool | True | Whether to add reverse complement kernels |
| `bidirectional_except_ctcf` | bool | False | Keep CTCF forward/reverse as separate channels |
| `motif_prior` | bool | True | Initialize Conv1d weights from PWMs; enables z-score normalization |
| `learnable` | bool | False | Allow gradient updates on the Conv1d weights |
| `has_bias` | bool | True | Enable bias term in the Conv1d layer |
| `freezed` | bool\|str | False | Inherited from BaseConfig; controls parameter freezing |

The effective output dimension depends on the reverse complement strategy: `num_motif` for unidirectional or standard bidirectional, and `num_motif + 2` for CTCF-aware bidirectional. Downstream modules like `ATACSplitPool` reference this via `motif_dim` (default: 639, matching 637 motifs + 2 CTCF channels).

Sources: [modules.py](get_model/model/modules.py#L110-L127)

## Integration into the GET Model Pipeline

The motif scanner is the **first** module invoked in the forward pass of sequence-level GET models. In `GETPretrain` and `GETFinetune`, the call chain begins:

```python
def forward(self, sample_peak_sequence, sample_track, ...):
    x = self.motif_scanner(sample_peak_sequence, motif_mean_std)  # (B, L, D)
    x_original = self.atac_attention(x, sample_track, ...)         # (B, N_peaks, D+joint)
    x = self.region_embed(x_original)                              # (B, N_peaks, embed_dim)
    ...
```

The motif scanner's output — per-position binding scores across all motifs — flows directly into the `ATACSplitPool` module, which fuses motif features with ATAC-seq signal and pools across genomic regions. This means the quality and interpretability of the motif scanner's representation directly affects every downstream computation.

```mermaid
flowchart LR
    A["One-hot DNA<br/>(B, L, 4)"] --> B["MotifScanner<br/>Conv1d(4→num_kernel, k=29) + ReLU"]
    B --> C{"Reverse Complement<br/>Mode?"}
    C -->|Standard| D["fwd + rev fusion<br/>(B, L, 637)"]
    C -->|CTCF-aware| E["fwd+rev + CTCC_fwd + CTCF_rev<br/>(B, L, 639)"]
    D --> F["Z-score normalization<br/>(optional)"]
    E --> F
    F --> G["ReLU + Output<br/>(B, L, D)"]
    G --> H["ATACSplitPool<br/>→ Region Embedding<br/>→ Transformer"]
    
    style A fill:#e8f4f8,stroke:#2196F3
    style B fill:#fff3e0,stroke:#FF9800
    style G fill:#e8f5e9,stroke:#4CAF50
    style H fill:#f3e5f5,stroke:#9C27B0
```

The region-level model variants (`GETRegionPretrain`, `GETRegionFinetune`) bypass the motif scanner entirely — they accept pre-computed `region_motif` features as input, having been aggregated from motif scan results during data preprocessing. This architectural split allows the same transformer backbone to operate on either raw sequences (with the scanner) or pre-extracted motif features.

Sources: [model.py](get_model/model/model.py#L316-L352), [model.py](get_model/model/model.py#L400-L430)

## Data Flow: From Collate to Scanner

The input tensor `sample_peak_sequence` arrives at the motif scanner with shape `(B, R*L, 4)` — a flattened concatenation of R genomic regions, each of length L, in one-hot nucleotide encoding. The collate function handles the assembly, including an optional reverse complement augmentation applied at training time:

```python
def rev_comp(seq, signal, prob=0.5):
    if np.random.rand() < prob:
        return seq, signal
    seq = seq[::-1, ::-1]  # flip both axes for reverse complement
    signal = signal[::-1]
    return seq, signal
```

This data augmentation randomly flips sequences to their reverse complement with 50% probability, doubling the effective training set and ensuring the model sees both strand orientations — complementing the motif scanner's explicit reverse complement handling at the kernel level.

> [!TIP]
> The collate-level reverse complement augmentation and the motif scanner's reverse complement kernel fusion serve complementary roles: the former augments training data diversity, while the latter ensures that every input position is scanned against motifs on both strands regardless of augmentation.

Sources: [collate.py](get_model/dataset/collate.py#L9-L19)

## Next Steps

With the motif scanner producing per-position TF binding representations, the next stage is region-level pooling and ATAC signal integration. Continue to [Region Embedding and ATAC Attention](5-region-embedding-and-atac-attention) to see how motif features are fused with chromatin accessibility data. For the full model forward pass context, see [Architecture Overview](3-architecture-overview).