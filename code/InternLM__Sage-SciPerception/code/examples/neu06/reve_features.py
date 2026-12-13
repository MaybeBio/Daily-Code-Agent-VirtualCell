"""Rebuild NEU06 test features: SciTS Fpz-Cz CSV -> 0.3-40 Hz band-pass -> 200 Hz -> REVE-Base, 34 states.

Ported from the historical data engine (`eeg_values`, `reve_states`, `eeg_encoder`). Output is a
safetensors file with `features` [N, 34, 512] float32 in SciTS meta_data order plus an ids JSON.

python reve_features.py --scits <SciTS dir> --reve <reve-base dir> --positions <positions.json> --out <dir>
"""
import argparse
import hashlib
import importlib
import json
import math
from pathlib import Path

import numpy as np
from safetensors.torch import save_file
from scipy.signal import butter, resample_poly, sosfiltfilt
import torch
from transformers import AutoModel

REVE_SHA256 = "8ecc650619598748286c2457f81f5c6bd12e8bb59db44f7b02af1955c44de8fe"
POSITIONS_SHA256 = "f62ca8d7dd4b88e1422ea17348440a41ed0b73b9ff7d12c3b1229492c9b448a5"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def eeg_values(path: Path, fs: int = 100) -> np.ndarray:
    signal = np.loadtxt(path, delimiter=",").reshape(-1)[: 30 * fs]
    signal = sosfiltfilt(butter(4, [0.3, 40], fs=fs, btype="bandpass", output="sos"), signal)
    factor = math.gcd(fs, 200)
    return resample_poly(signal, 200 // factor, fs // factor).astype(np.float32)


def reve_states(model: torch.nn.Module, signal: torch.Tensor, position: torch.Tensor) -> torch.Tensor:
    """Native 1 s patches at 0.9 s steps plus a real end-aligned tail window."""
    signal = signal.float()
    size, stride = model.patch_size, model.patch_size - model.overlap_size
    patches = signal.unfold(2, size, stride)
    starts = torch.arange(patches.shape[2], device=signal.device) * stride
    if int(starts[-1]) + size < signal.shape[-1]:
        patches = torch.cat([patches, signal[:, :, -size:].unsqueeze(2)], dim=2)
        starts = torch.cat([starts, starts.new_tensor([signal.shape[-1] - size])])
    batch, channels, count, _ = patches.shape
    spatial = position[:, :, None, :].expand(batch, channels, count, 3)
    times = (starts.to(position) / stride).view(1, 1, count, 1).expand(batch, channels, count, 1)
    coordinates = torch.cat([spatial, times], dim=-1).reshape(batch, channels * count, 4)
    positional = model.ln(model.fourier4d(coordinates) + model.mlp4d(coordinates))
    hidden = model.to_patch_embedding(patches).reshape(batch, channels * count, model.embed_dim) + positional
    hidden = model.transformer(hidden, False).reshape(batch, channels, count, model.embed_dim)
    return model.final_layer(hidden)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scits", type=Path, required=True, help="SciTS directory holding meta_data.jsonl")
    parser.add_argument("--meta", type=Path, help="meta_data.jsonl (default: <scits>/meta_data.jsonl)")
    parser.add_argument("--reve", type=Path, required=True)
    parser.add_argument("--positions", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    for path, expected in ((args.reve / "model.safetensors", REVE_SHA256), (args.positions, POSITIONS_SHA256)):
        if sha256(path) != expected:
            raise ValueError(f"{path} does not match the released encoder input {expected}")
    model = AutoModel.from_pretrained(args.reve, trust_remote_code=True, local_files_only=True)
    implementation = importlib.import_module(type(model).__module__)
    for module in model.modules():
        if type(module).__name__ == "Attention":
            module.attend = implementation.ClassicalAttention(module.heads, use_sdpa=True)
            module.use_flash = False
    model = model.float().requires_grad_(False).eval()
    table = json.loads(args.positions.read_text())
    position = torch.tensor(np.mean([table["FPZ"], table["CZ"]], axis=0), dtype=torch.float32)[None, None]

    rows = [json.loads(line) for line in (args.meta or args.scits / "meta_data.jsonl").open()]
    rows = [row for row in rows if "NEU06" in row["task_id"]]
    ids, states = [], []
    with torch.inference_mode():
        for row in rows:
            signal = torch.from_numpy(eeg_values(args.scits / row["input_ts"]["path"].lstrip("/")))[None, None]
            states.append(reve_states(model, signal, position)[0, 0].float())
            ids.append(f"NEU06:{row['id']}")
    features = torch.stack(states).contiguous()
    args.out.mkdir(parents=True, exist_ok=True)
    save_file({"features": features}, str(args.out / "features.safetensors"))
    (args.out / "features.json").write_text(json.dumps({
        "eval_ids": ids, "shape": list(features.shape), "dtype": "float32",
        "encoder": {"repo": "brain-bzh/reve-base", "sha256": REVE_SHA256,
                    "positions_repo": "brain-bzh/reve-positions", "positions_sha256": POSITIONS_SHA256,
                    "electrodes": ["FPZ", "CZ"]},
        "preprocessing": "SciTS 100 Hz CSV, first 30 s; 4th-order 0.3-40 Hz Butterworth sosfiltfilt; 100->200 Hz "
                         "resample_poly; REVE 1 s patches at 0.9 s steps plus end-aligned tail (34 states)",
        "versions": {"torch": torch.__version__, "numpy": np.__version__},
    }, indent=2) + "\n")
    print(json.dumps({"rows": len(ids), "shape": list(features.shape)}))


if __name__ == "__main__":
    main()
