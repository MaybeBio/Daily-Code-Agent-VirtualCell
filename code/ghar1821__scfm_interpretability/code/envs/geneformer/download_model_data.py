"""Download the Geneformer model checkpoint and gene dictionary files.

envs/geneformer/pyproject.toml installs the `geneformer` package from a plain
git source, which does not fetch git-lfs content -- the gene_median_dictionary,
token_dictionary, and ensembl_mapping_dict .pkl files bundled inside the
installed package are LFS pointer stubs, not real data (see
code/token_embedding/geneformer/tokenise.py's --gene_median_file help text). This script
fetches the real files straight from the Hugging Face Hub instead, which needs
no git-lfs binary at all.

Run this on a login node (needs internet) with an env that has huggingface_hub
installed -- e.g. .venv-geneformer, since huggingface_hub is a dependency here:
    source .venv-geneformer/bin/activate
    python envs/geneformer/download_model_data.py
"""

import argparse
from pathlib import Path

from huggingface_hub import snapshot_download

REPO_ID = "ctheodoris/Geneformer"

# The three dictionary files tokenise.py needs explicitly (bundled copies in
# the pip-installed package are LFS pointer stubs), plus the two model
# checkpoints this pipeline uses. V2-316M is used for K562 and Perez lupus.
# V2-104M_CLcancer is used for Pelka colorectal cancer; it is V2-104M with
# further pretraining on cancer cells. The repo also holds several other
# checkpoint variants -- allow_patterns skips those to avoid the extra download.
ALLOW_PATTERNS = [
    "geneformer/gene_median_dictionary_gc104M.pkl",
    "geneformer/token_dictionary_gc104M.pkl",
    "geneformer/ensembl_mapping_dict_gc104M.pkl",
    "Geneformer-V2-316M/*",
    "Geneformer-V2-104M_CLcancer/*",
]

# A real LFS pointer stub is ~130 bytes; anything under this threshold is
# almost certainly a stub rather than real pickled data.
MIN_EXPECTED_PKL_BYTES = 10_000


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--dest_dir",
        default="/g/data/gz33/beyond_gene_ontology/data/Geneformer",
        help="Local directory to download into.",
    )
    return parser


def main() -> None:
    args = build_arg_parser().parse_args()
    dest_dir = Path(args.dest_dir)

    print(f"Downloading {REPO_ID} (filtered to {len(ALLOW_PATTERNS)} patterns) -> {dest_dir}")
    snapshot_download(repo_id=REPO_ID, local_dir=str(dest_dir), allow_patterns=ALLOW_PATTERNS)

    print("\nVerifying dictionary files are real data, not LFS pointer stubs...")
    pkl_files = sorted((dest_dir / "geneformer").glob("*.pkl"))
    if not pkl_files:
        raise FileNotFoundError(f"No .pkl files found under {dest_dir / 'geneformer'} after download.")

    for pkl_file in pkl_files:
        size = pkl_file.stat().st_size
        if size < MIN_EXPECTED_PKL_BYTES:
            raise ValueError(
                f"{pkl_file} is only {size} bytes -- this looks like an LFS pointer "
                "stub, not real pickled data. The download did not complete correctly."
            )
        print(f"  {pkl_file.name}: {size:,} bytes -- OK")

    print(f"\nDone. Files are under {dest_dir}")


if __name__ == "__main__":
    main()
