"""Experiment 7. Reverse-complement equivariant dilated DNA CNN and in-silico mutagenesis (ISM)."""
import numpy as np
import torch
from torch import nn
import torch.nn.functional as F

from .common import batches, fit_binary, logits, tensor
from .data import load_dna

BASES = "ACGT"
RC_INDEX = [3, 2, 1, 0]


def one_hot_dna(seqs):
    """Encode integer DNA [N, L] in {0..3} into float32 one-hot [N, 4, L]."""
    out = np.zeros((len(seqs), 4, seqs.shape[1]), dtype="float32")
    rows = np.arange(len(seqs))[:, None]
    cols = np.arange(seqs.shape[1])[None, :]
    out[rows, seqs, cols] = 1.0
    return out


def rc_one_hot(x):
    """Exact reverse complement of a one-hot DNA tensor [..., 4, L]."""
    return x.flip(-1)[..., RC_INDEX, :]


def canonical_kmers(seqs, k):
    """Count canonical (strand-invariant) k-mers per sequence [N, L]."""
    n, length = seqs.shape
    powers = 4 ** np.arange(k - 1, -1, -1, dtype=np.int64)
    rev_powers = 4 ** np.arange(k, dtype=np.int64)
    # Map every k-mer integer to min(fwd, rc)
    vocab_map = {}
    for code in range(4 ** k):
        digits = [(code // (4 ** (k - 1 - p))) % 4 for p in range(k)]
        rc_code = sum((3 - d) * (4 ** p) for p, d in enumerate(digits))
        canon = min(code, rc_code)
        if canon not in vocab_map:
            vocab_map[canon] = len(vocab_map)
    lookup = np.zeros(4 ** k, dtype=np.int64)
    for code in range(4 ** k):
        digits = [(code // (4 ** (k - 1 - p))) % 4 for p in range(k)]
        rc_code = sum((3 - d) * (4 ** p) for p, d in enumerate(digits))
        lookup[code] = vocab_map[min(code, rc_code)]

    feats = np.zeros((n, len(vocab_map)), dtype="float32")
    windows = np.lib.stride_tricks.sliding_window_view(seqs, k, axis=1)
    codes = (windows * powers).sum(axis=-1)
    mapped = lookup[codes]
    for i in range(n):
        feats[i] = np.bincount(mapped[i], minlength=len(vocab_map)) / (length - k + 1)
    return feats


def _canonical_21mers(seq):
    """Return canonical 21-mer byte strings for fast exact homology filtering."""
    arr = np.asarray(seq, dtype=np.uint8)
    rc_arr = (3 - arr)[::-1]
    n = len(arr)
    out = set()
    for i in range(n - 20):
        f = arr[i:i + 21].tobytes()
        r = rc_arr[n - i - 21:n - i].tobytes()
        out.add(f if f < r else r)
    return out


class RCEquivariantCNN(nn.Module):
    """Dilated 1D ConvNet with optional exact reverse-complement invariance."""

    def __init__(self, channels=32, kernel=7, equivariant=True):
        super().__init__()
        self.equivariant = equivariant
        p1 = kernel // 2
        self.conv1 = nn.Conv1d(4, channels, kernel, padding=p1)
        self.norm1 = nn.GroupNorm(4, channels)
        self.conv2 = nn.Conv1d(channels, channels, 5, padding=4, dilation=2)
        self.norm2 = nn.GroupNorm(4, channels)
        self.conv3 = nn.Conv1d(channels, channels, 5, padding=8, dilation=4)
        self.drop = nn.Dropout(0.15)
        self.head = nn.Linear(channels * 2, 1)

    def _encode(self, x):
        h = F.gelu(self.norm1(self.conv1(x)))
        h = h + F.gelu(self.norm2(self.conv2(h)))
        h = h + F.gelu(self.conv3(h))
        pooled = torch.cat([h.amax(dim=-1), h.mean(dim=-1)], dim=-1)
        return self.head(self.drop(pooled))

    def forward(self, x):
        fwd = self._encode(x)
        if not self.equivariant:
            return fwd
        return 0.5 * (fwd + self._encode(rc_one_hot(x)))


@torch.no_grad()
def ism_profile(model, seqs_oh, device):
    """Compute per-position mean absolute SNV logit shift |f(alt) - f(ref)| (batched across positions)."""
    model.eval()
    x = tensor(seqs_oh, device)
    base = model(x).flatten()  # [N]
    n, _, length = x.shape
    ref_base = x.argmax(dim=1)  # [N, L]
    shifts = torch.zeros((n, length), device=device)
    # Vectorize across 8 positions × 4 alleles with zero per-element GPU loops.
    chunk = 8
    eye4 = torch.eye(4, device=device, dtype=x.dtype)  # [4, 4]
    for start in range(0, length, chunk):
        end = min(length, start + chunk)
        p_cnt = end - start
        mut = x[None, None].expand(p_cnt, 4, n, 4, length).clone()
        p_grid = torch.arange(p_cnt, device=device)[:, None]
        pos_idx = torch.arange(start, end, device=device)
        a_grid = torch.arange(4, device=device)[None, :]
        mut[p_grid, a_grid, :, :, pos_idx[:, None]] = eye4[None, :, None, :]
        preds = model(mut.reshape(p_cnt * 4 * n, 4, length)).reshape(p_cnt, 4, n)
        diffs = (preds - base[None, None, :]).abs()
        ref_slice = ref_base[:, pos_idx].T
        non_ref = (torch.arange(4, device=device)[None, :, None] != ref_slice[:, None, :]).float()
        shifts[:, start:end] = (diffs * non_ref).sum(dim=1).T / 3.0
    return shifts.mean(dim=0).cpu().numpy()


def regulatory_dna(c, equivariant="rc_equivariant", kernel=7):
    """Experiment 7. Real E. coli promoter/start-site DNA classification, RC symmetry, and ISM."""
    seqs, labels, blocks = load_dna()
    dev_mask = (blocks % 5) == 2
    tr_seqs, tr_y = seqs[~dev_mask], labels[~dev_mask]
    dv_seqs_raw, dv_y_raw = seqs[dev_mask], labels[dev_mask]

    # Exact canonical 21-mer homology filter across train/dev blocks.
    seen = set()
    for s in tr_seqs:
        seen.update(_canonical_21mers(s))
    keep_dev = np.array([not (_canonical_21mers(s) & seen) for s in dv_seqs_raw], dtype=bool)
    dv_seqs, dv_y = dv_seqs_raw[keep_dev], dv_y_raw[keep_dev]

    # Baseline: strand-invariant canonical 4-mer linear classifier.
    tr_k = canonical_kmers(tr_seqs, 4)
    dv_k = canonical_kmers(dv_seqs, 4)
    km, ks = tr_k.mean(0), tr_k.std(0).clip(1e-5)
    kmer_model = nn.Linear(tr_k.shape[1], 1)
    fit_binary(kmer_model, (tr_k - km) / ks, tr_y, c.device, c.steps(16), c.seed, lr=0.01)
    kmer_pred = (logits(kmer_model, (dv_k - km) / ks, c.device) >= 0) == dv_y
    kmer_bal = float(np.mean([kmer_pred[dv_y == k].mean() for k in (0, 1)]))

    # Randomly orient 50% of train and dev windows to reverse complement (double-stranded reality).
    def orient(arr):
        oh = one_hot_dna(arr)
        flip = c.rng.random(len(arr)) < 0.5
        oh[flip] = oh[flip, :, ::-1][:, RC_INDEX, :]
        return oh

    tr_oh = orient(tr_seqs)
    dv_oh = orient(dv_seqs)

    use_rc = (equivariant == "rc_equivariant")
    model = RCEquivariantCNN(channels=32, kernel=kernel, equivariant=use_rc)
    fit_binary(model, tr_oh, tr_y, c.device, c.steps(22), c.seed, lr=0.0025)

    dv_z = logits(model, dv_oh, c.device)
    cnn_correct = (dv_z >= 0) == dv_y
    cnn_bal = float(np.mean([cnn_correct[dv_y == k].mean() for k in (0, 1)]))

    # Test exact reverse-complement symmetry on held-out windows.
    dv_rc = dv_oh[:, :, ::-1][:, RC_INDEX, :].copy()
    rc_diff = float(np.abs(dv_z - logits(model, dv_rc, c.device)).max())

    # In-Silico Mutagenesis on held-out positive regulatory windows in canonical forward orientation:
    # Positions [46:63] span the Shine-Dalgarno RBS (-14..-6) and start codon (60..62);
    # [0:30] is far upstream flanking DNA.
    pos_canon = one_hot_dna(dv_seqs[dv_y == 1][:32])
    profile = ism_profile(model, pos_canon, c.device)
    core_effect = float(profile[46:63].mean())
    flank_effect = float(profile[0:30].mean())
    ratio = core_effect / max(flank_effect, 1e-6)

    return {
        "train_windows": int(len(tr_seqs)),
        "dev_before_exclusion": int(len(dv_seqs_raw)),
        "dev_after_exclusion": int(len(dv_seqs)),
        "kmer_baseline_accuracy": kmer_bal,
        "cnn_accuracy": cnn_bal,
        "rc_max_logit_diff": rc_diff,
        "ism_core_effect": core_effect,
        "ism_flank_effect": flank_effect,
        "ism_core_to_flank_ratio": float(ratio),
        "ism_peak_position": int(np.argmax(profile)),
    }
