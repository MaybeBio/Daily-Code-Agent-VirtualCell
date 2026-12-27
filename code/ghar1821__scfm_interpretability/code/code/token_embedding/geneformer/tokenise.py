"""Tokenise h5ad data with the Geneformer TranscriptomeTokenizer.

Adapted from sae_experiment/scripts/geneformer/tokenise_data.py.

Dataset-agnostic.  All dataset-specific configuration (which obs columns to
carry through and how to rename them) is supplied at the call site via
--obs_map.  The only universal requirement is that obs_names is included so
cells have a stable identifier in the tokenised dataset.

No normalisation or QC filtering is applied; raw counts are tokenised directly.
"""

import argparse
from pathlib import Path

from datasets import load_from_disk
from geneformer import TranscriptomeTokenizer


def parse_obs_map(raw: str) -> dict[str, str]:
    obs_map: dict[str, str] = {}
    if not raw:
        return obs_map
    for item in raw.split(","):
        item = item.strip()
        if not item:
            continue
        key, value = item.split("=", 1) if "=" in item else (item, item)
        obs_map[key.strip()] = value.strip()
    return obs_map


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Tokenise h5ad data with Geneformer TranscriptomeTokenizer."
    )
    parser.add_argument("--dataset_name", required=True, help="Name used for logging.")
    parser.add_argument(
        "--input_folder",
        required=True,
        help="Directory containing the h5ad file(s) to tokenise.",
    )
    parser.add_argument(
        "--output_folder",
        required=True,
        help="Root output folder; a 'tokens/' subdirectory will be created here.",
    )
    parser.add_argument(
        "--output_prefix",
        required=True,
        help="Prefix for the tokenised dataset output directory.",
    )
    parser.add_argument(
        "--nproc",
        type=int,
        default=20,
        help="Number of processes for the tokeniser (default: 20).",
    )
    parser.add_argument(
        "--obs_map",
        required=True,
        help=(
            "Comma-separated obs column mappings to carry into the tokenised dataset. "
            "Format: 'h5ad_col=dataset_col' (or just 'col' to keep the same name). "
            "Must include 'obs_names' for cell identity, and should map the "
            "condition column to 'condition' (what get_token_embds.py reads by default). "
            "Example: 'obs_names=obs_names,gene=condition'."
        ),
    )
    parser.add_argument(
        "--gene_median_file",
        required=True,
        help=(
            "Path to gene_median_dictionary_gc104M.pkl. Passed explicitly rather than "
            "relying on the geneformer package's bundled copy, since that copy is a "
            "git-lfs pointer stub (not real pickle data) when geneformer is installed "
            "from its git source."
        ),
    )
    parser.add_argument(
        "--token_dictionary_file",
        required=True,
        help="Path to token_dictionary_gc104M.pkl. Same git-lfs caveat as --gene_median_file.",
    )
    parser.add_argument(
        "--gene_mapping_file",
        required=True,
        help="Path to ensembl_mapping_dict_gc104M.pkl. Same git-lfs caveat as --gene_median_file.",
    )
    return parser


def main() -> None:
    args = build_arg_parser().parse_args()

    input_folder = Path(args.input_folder)
    if not input_folder.exists():
        raise FileNotFoundError(f"input_folder not found: {input_folder}")

    output_folder = Path(args.output_folder)
    tokens_dir = output_folder / "tokens"

    obs_map = parse_obs_map(args.obs_map)
    if "obs_names" not in obs_map:
        raise ValueError(
            "obs_map must include 'obs_names' so cells have a stable identifier "
            "in the tokenised dataset."
        )

    print(f"Tokenising dataset: {args.dataset_name}", flush=True)
    print(f"obs columns carried through: {obs_map}", flush=True)

    tk = TranscriptomeTokenizer(
        obs_map,
        nproc=args.nproc,
        gene_median_file=Path(args.gene_median_file),
        token_dictionary_file=Path(args.token_dictionary_file),
        gene_mapping_file=Path(args.gene_mapping_file),
    )
    tk.tokenize_data(
        data_directory=input_folder,
        output_directory=tokens_dir,
        output_prefix=args.output_prefix,
        file_format="h5ad",
        # Builds the Arrow dataset incrementally (Dataset.from_generator, split
        # across nproc workers) instead of materialising every cell's token-ID
        # array in memory at once (Dataset.from_dict) — the latter is what was
        # causing the tokenise job to OOM at "Creating dataset." regardless of
        # how much --mem was requested.
        use_generator=True,
    )
    print(f"Tokenisation complete. Saved to: {tokens_dir}", flush=True)

    dataset_path = tokens_dir / f"{args.output_prefix}.dataset"
    ds = load_from_disk(str(dataset_path))
    if len(ds) == 0:
        raise ValueError("Tokeniser produced an empty dataset.")

    print(f"Cells tokenised: {len(ds)}", flush=True)
    print(f"Dataset columns: {ds.column_names}", flush=True)


if __name__ == "__main__":
    main()
