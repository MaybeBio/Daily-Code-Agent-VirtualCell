"""Download HEST-1k benchmark data and pathology foundation model weights from Hugging Face."""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import List


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Download HEST-1k benchmark cohorts and optional UNI / Prov-GigaPath weights."
    )
    parser.add_argument("--source-root", type=Path, default=Path("data/hest"))
    parser.add_argument("--weights-root", type=Path, default=Path("weights"))
    parser.add_argument(
        "--cohorts",
        nargs="+",
        default=None,
        help="Optional subset of cohorts to fetch (e.g., LUNG HCC). Omit to fetch all cohorts.",
    )
    parser.add_argument(
        "--encoders",
        nargs="*",
        default=["uni"],
        choices=["uni", "gigapath"],
        help="Foundation model checkpoints to download (requires Hugging Face access approval).",
    )
    parser.add_argument("--skip-data", action="store_true", help="Only download encoder weights")
    args = parser.parse_args()

    try:
        from huggingface_hub import hf_hub_download, snapshot_download
    except ImportError as exc:
        raise ImportError(
            "Downloading from Hugging Face requires `huggingface_hub`. "
            "Install it with `pip install huggingface_hub`."
        ) from exc

    if not args.skip_data:
        args.source_root.mkdir(parents=True, exist_ok=True)
        allow_patterns: List[str] | None = None
        if args.cohorts:
            allow_patterns = [f"{c.upper()}/*" for c in args.cohorts]
        print(f"Downloading MahmoodLab/hest-bench -> {args.source_root} ...")
        snapshot_download(
            repo_id="MahmoodLab/hest-bench",
            repo_type="dataset",
            local_dir=str(args.source_root),
            allow_patterns=allow_patterns,
            ignore_patterns=["fm_v1/*"],
        )

    for enc in args.encoders:
        if enc == "uni":
            dst = args.weights_root / "uni"
            dst.mkdir(parents=True, exist_ok=True)
            print(f"Downloading MahmoodLab/UNI -> {dst} ...")
            hf_hub_download(repo_id="MahmoodLab/UNI", filename="pytorch_model.bin", local_dir=str(dst))
        elif enc == "gigapath":
            dst = args.weights_root / "gigapath"
            dst.mkdir(parents=True, exist_ok=True)
            print(f"Downloading prov-gigapath/prov-gigapath -> {dst} ...")
            hf_hub_download(
                repo_id="prov-gigapath/prov-gigapath",
                filename="pytorch_model.bin",
                local_dir=str(dst),
            )

    print("Done.")


if __name__ == "__main__":
    main()
