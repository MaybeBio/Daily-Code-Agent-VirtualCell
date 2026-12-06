"""Standalone H&E patch embedding extraction for HEST-1k slides using timm foundation models."""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import List
import numpy as np
import torch
from torch.utils.data import DataLoader, Dataset
from tqdm import tqdm

from marf.config import ALL_COHORTS


class PatchH5Dataset(Dataset):
    """Reads cropped RGB histology patches from a HEST-1k ``patches/<slide>.h5`` file."""

    def __init__(self, h5_path: Path, transform):
        import h5py

        self.h5_path = h5_path
        self.transform = transform
        with h5py.File(h5_path, "r") as hf:
            self.length = int(hf["img"].shape[0])

    def __len__(self) -> int:
        return self.length

    def __getitem__(self, idx: int) -> torch.Tensor:
        import h5py
        from PIL import Image

        with h5py.File(self.h5_path, "r") as hf:
            arr = hf["img"][idx]
        image = Image.fromarray(arr.astype(np.uint8))
        return self.transform(image)


def build_encoder(encoder: str, weights_path: Path | None, device: torch.device):
    import timm
    from torchvision import transforms

    normalize = transforms.Normalize(mean=(0.485, 0.456, 0.406), std=(0.229, 0.224, 0.225))
    tfm = transforms.Compose([transforms.Resize(224), transforms.CenterCrop(224), transforms.ToTensor(), normalize])

    if encoder == "uni_v1_official":
        model = timm.create_model(
            "vit_large_patch16_224",
            img_size=224,
            patch_size=16,
            init_values=1e-5,
            num_classes=0,
            dynamic_img_size=True,
        )
        if weights_path is None or not weights_path.is_file():
            raise FileNotFoundError(
                "UNI weights not found. Download MahmoodLab/UNI pytorch_model.bin via scripts/download_data.py."
            )
        state = torch.load(weights_path, map_location="cpu", weights_only=True)
        model.load_state_dict(state, strict=True)
    elif encoder == "gigapath":
        model = timm.create_model("hf_hub:prov-gigapath/prov-gigapath", pretrained=(weights_path is None))
        if weights_path is not None and weights_path.is_file():
            state = torch.load(weights_path, map_location="cpu", weights_only=True)
            model.load_state_dict(state, strict=True)
    elif encoder == "resnet50_trunc":
        model = timm.create_model("resnet50", pretrained=True, num_classes=0)
    else:
        raise ValueError(f"Unsupported encoder '{encoder}'")

    model.eval().to(device)
    return model, tfm


@torch.no_grad()
def extract_slide(
    patch_h5: Path,
    out_h5: Path,
    model: torch.nn.Module,
    transform,
    device: torch.device,
    batch_size: int,
    num_workers: int,
) -> None:
    import h5py

    if out_h5.is_file():
        return

    with h5py.File(patch_h5, "r") as hf:
        barcode_key = "barcode" if "barcode" in hf else "barcodes"
        barcodes = hf[barcode_key][:]
        coords = hf["coords"][:]

    ds = PatchH5Dataset(patch_h5, transform=transform)
    loader = DataLoader(ds, batch_size=batch_size, shuffle=False, num_workers=num_workers)

    chunks: List[np.ndarray] = []
    for imgs in loader:
        feats = model(imgs.to(device))
        chunks.append(feats.float().cpu().numpy())
    embeddings = np.concatenate(chunks, axis=0)

    out_h5.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(out_h5, "w") as hf:
        hf.create_dataset("barcodes", data=barcodes)
        hf.create_dataset("coords", data=coords)
        hf.create_dataset("embeddings", data=embeddings.astype(np.float32))


def main() -> None:
    parser = argparse.ArgumentParser(description="Extract pathology foundation embeddings for HEST-1k cohorts.")
    parser.add_argument("--source-root", type=Path, default=Path("data/hest"))
    parser.add_argument("--embed-root", type=Path, default=Path("data/embeddings"))
    parser.add_argument("--cohorts", nargs="+", default=["LUNG"], help="Cohort names or 'all'")
    parser.add_argument("--encoder", type=str, default="uni_v1_official", choices=["uni_v1_official", "gigapath", "resnet50_trunc"])
    parser.add_argument("--weights", type=Path, default=Path("weights/uni/pytorch_model.bin"))
    parser.add_argument("--batch-size", type=int, default=128)
    parser.add_argument("--num-workers", type=int, default=4)
    parser.add_argument("--device", type=str, default="cuda:0")
    args = parser.parse_args()

    device = torch.device(args.device if torch.cuda.is_available() else "cpu")
    model, tfm = build_encoder(args.encoder, args.weights, device)
    cohorts = list(ALL_COHORTS) if args.cohorts == ["all"] else [c.upper() for c in args.cohorts]

    for cohort in cohorts:
        patch_dir = args.source_root / cohort / "patches"
        patch_files = sorted(patch_dir.glob("*.h5"))
        if not patch_files:
            print(f"[WARN] No patch .h5 files found under {patch_dir}")
            continue
        out_dir = args.embed_root / cohort / args.encoder / "fp32"
        for pf in tqdm(patch_files, desc=f"{cohort} ({args.encoder})"):
            extract_slide(
                patch_h5=pf,
                out_h5=out_dir / pf.name,
                model=model,
                transform=tfm,
                device=device,
                batch_size=args.batch_size,
                num_workers=args.num_workers,
            )


if __name__ == "__main__":
    main()
