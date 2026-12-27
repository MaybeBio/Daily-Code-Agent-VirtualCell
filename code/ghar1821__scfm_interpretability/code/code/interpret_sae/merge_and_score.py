"""Stage 2: merge Stage 1's per-task totals into one cell activation matrix, then score each group.

The aim of this script is to:
1. Collate and combine all Stage 1 task's per-cell activation score sums and
    active tokens counts into one giant matrix each.
2. Take the feature max computed by each task and combine them (max).
3. Normalise each cells' sum using the "global" feature max computed in step 2.
    Note, this is equivalent to normalising first then summing because the normalisation
    is simply dividing by a constant (the global feature max).
4. For each biological group and feature, pull out the normalised activation score,
    and compute AUROC using those scores as the values.
5. Filter features to keep only those which AUROC >= --auroc_threshold and have at least
    --min_cells of the group's cells with activation > 0.

It runs as a single CPU job once every Stage 1 task has finished.

GROUPS AND THE CONTROL
Each cell belongs to one group, and --control_label denotes the control group.
Every other group is compared against the control.

Perez: each cell's group is the disease label of the donor.
For this, comparisons are repeated for each cell type, e.g., CD4 T for SLE vs CD4 T for healthy,
then NKT for SLE vs NKT for healthy, etc.
This is done by specifying --compare_within and --cell_metadata.

K562: Stage 1 gives each cell its knocked-down gene.
One need to supply --gene_list (perturbation_map.csv) which label each knock-down gene,
e.g. ZC3H13, CBLL1 and METTL14 cells all become m6A_mRNA_methylation.

TODO: This needs to be consolidated, but the change is way too big for now.

OUTPUTS (output_dir/)
  cell_activation_matrix.npy      (n_cells, n_sae_features) float32, normalised mean
                                  activations
  cell_ids.npy                    (n_cells,) cell IDs, matching the matrix rows
  cell_perturbed.npy              (n_cells,) each cell's condition label
  feature_max.npy                 (n_sae_features,) dataset-wide max activation per
                                  feature
  all_perturbed_features_<t>.csv  every group's passing features in one file (plus a
                                  cell_subset column with --compare_within)
  all_auroc_scores.parquet        every feature's AUROC in every comparison: group
                                  (non-alphanumerics replaced by _), cell_subset
                                  (only with --compare_within), feature_idx,
                                  auroc_score
  analysis_per_group/<idx>/       group.txt, auroc_scores.npy, unique_cells.npy,
                                  cell_perturbed.npy,
                                  features_passing_auroc_and_min_cells_<t>.csv,
                                  and cell_subset.txt with --compare_within

TODO: Some file and column names say "perturbed" because every label was once a CRISPRi
target gene. They are kept so existing outputs and the notebooks that read them
keep working.
"""

import argparse
import re
from pathlib import Path

import numpy as np
import pandas as pd

from interpret_sae.auroc import (
    compute_auroc_per_feature,
    count_group_cells_activating_each_feature,
    filter_features_by_auroc,
)

_BATCH_SIZE = 20_000


def _build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Merge Stage 1's per-task totals and score each group against the control."
    )
    parser.add_argument(
        "--output_dir", required=True, help="Pipeline output directory."
    )
    parser.add_argument(
        "--n_jobs", type=int, required=True, help="Number of Stage 1 tasks to merge."
    )
    parser.add_argument(
        "--control_label",
        required=True,
        help=(
            "Group every other group is compared against, e.g. 'non-targeting' "
            "(K562) or 'normal' (Perez)."
        ),
    )
    parser.add_argument(
        "--gene_list",
        default=None,
        help=(
            "Optional CSV with gene_symbol and group columns, mapping each cell's "
            "condition label to a group. Without it, each label is its own group."
        ),
    )
    parser.add_argument(
        "--cell_metadata",
        default=None,
        help="CSV with a cell_id column plus the --compare_within column.",
    )
    parser.add_argument(
        "--compare_within",
        default=None,
        help=(
            "Column of --cell_metadata (e.g. cell_type). Each of its values gets its "
            "own comparison, using only the cells with that value."
        ),
    )
    parser.add_argument(
        "--auroc_threshold",
        type=float,
        default=0.7,
        help="Minimum AUROC to keep a feature (default: 0.7).",
    )
    parser.add_argument(
        "--min_cells",
        type=int,
        default=5,
        help="Minimum number of the group's cells that must activate a feature (default: 5).",
    )
    parser.add_argument(
        "--batch_size",
        type=int,
        default=_BATCH_SIZE,
        help=(
            "Number of cells processed at once. Lower it if the job runs out of "
            f"memory. Default: {_BATCH_SIZE}."
        ),
    )
    return parser


def merge_stage1_tasks_output(activation_parts_dir: Path, n_jobs: int):
    """Add up every Stage 1 task's per-cell totals, matching cells by cell ID.

    Stage 1 splits the token rows without regard to where one cell ends and the
    next begins, so a cell can appear in more than one task.
    Matching by cell ID means that cell's totals from each task are added together.

    Args:
        activation_parts_dir: the activation_parts/ folder that holds Stage 1's
            part_0 to part_{n_jobs - 1} folders.
        n_jobs: how many Stage 1 tasks there were.

    Returns:
        Five arrays, all in the same cell order (sorted by cell ID):
        cell_ids: (cells,) every cell ID seen by any task.
        condition_per_cell: (cells,) each cell's condition label.
        activation_sum_per_cell: (cells, SAE features) float32. Each cell's
            activation score sum over all of its tokens.
        n_active_tokens_per_cell: (cells, SAE features) int32. How many active
            tokens each cell has for each feature.
        max_activation_per_feature: (SAE features,) float32. The largest
            activation of each feature across all tasks.
    """
    part_dirs = [activation_parts_dir / f"part_{k}" for k in range(n_jobs)]
    part_dirs_without_output = [
        part_dir for part_dir in part_dirs if not (part_dir / "cell_ids.npy").exists()
    ]
    if part_dirs_without_output:
        raise FileNotFoundError(
            f"Stage 1 output missing for {len(part_dirs_without_output)} of "
            f"{n_jobs} task(s). The first one missing is {part_dirs_without_output[0]}. "
            "Every Stage 1 task must finish before the merge."
        )

    # The merged cell list is every cell ID seen by any task, sorted.
    cell_ids_per_part = [
        np.load(file=part_dir / "cell_ids.npy", allow_pickle=True)
        for part_dir in part_dirs
    ]
    cell_ids = np.unique(ar=np.concatenate(cell_ids_per_part))
    row_index_per_cell_id = {
        cell_id: row_index for row_index, cell_id in enumerate(cell_ids.tolist())
    }
    print(f"Merging {n_jobs} tasks over {len(cell_ids):,} cells...", flush=True)

    n_sae_features = np.load(file=part_dirs[0] / "feature_max.npy").shape[0]
    # float32 and int32 match what Stage 1 wrote.
    # These are the two largest arrays in the pipeline, so float64 would double
    # the memory this job needs.
    activation_sum_per_cell = np.zeros(
        shape=(len(cell_ids), n_sae_features), dtype=np.float32
    )
    n_active_tokens_per_cell = np.zeros(
        shape=(len(cell_ids), n_sae_features), dtype=np.int32
    )
    max_activation_per_feature = np.zeros(shape=(n_sae_features,), dtype=np.float32)
    condition_per_cell = np.empty(shape=(len(cell_ids),), dtype=object)

    # part_cell_ids reads a part's cell IDs
    for part_dir, part_cell_ids in zip(part_dirs, cell_ids_per_part):
        # work out where should the output for each cell ID in this part go in the merged arrays
        merged_row_indices = np.array(
            [row_index_per_cell_id[cell_id] for cell_id in part_cell_ids.tolist()],
            dtype=np.int64,
        )

        # update each storage array with the part's data.
        activation_sum_per_cell[merged_row_indices] += np.load(
            file=part_dir / "cell_sum.npy"
        )
        n_active_tokens_per_cell[merged_row_indices] += np.load(
            file=part_dir / "cell_count.npy"
        )
        max_activation_per_feature = np.maximum(
            max_activation_per_feature, np.load(file=part_dir / "feature_max.npy")
        )
        # this works based on the assumption that every cell's condition label
        # is the same in every part it appears in.
        condition_per_cell[merged_row_indices] = np.load(
            file=part_dir / "cell_perturbed.npy", allow_pickle=True
        )
        print(f"  merged {part_dir.name}", flush=True)

    return (
        cell_ids,
        condition_per_cell,
        activation_sum_per_cell,
        n_active_tokens_per_cell,
        max_activation_per_feature,
    )


def compute_mean_activation_per_cell(
    activation_sum_per_cell: np.ndarray,
    n_active_tokens_per_cell: np.ndarray,
    max_activation_per_feature: np.ndarray,
    batch_size: int,
) -> np.ndarray:
    """Compute each cell's mean activation score for each feature, after normalising.

    It does two things for each (cell, feature) pair:
    1. Normalise: divide the cell's activation sum by the feature's dataset-wide
       max activation. Every activation of the feature is then between 0 and 1.
    2. Average: divide by the number of the cell's tokens that are active for the
       feature. The mean is over active tokens only, not all of the cell's tokens.

    So the result is (activation sum / feature max) / number of active tokens.
    Dividing the sum by the max gives the same result as dividing each token's
    activation by the max and then summing, because the max is one number per
    feature.
    Feature-cell pair with no active tokens gets 0.
    Assumption: SAE uses ReLU, so activations and a feature's max are never negative.

    Args:
        activation_sum_per_cell: (cells, SAE features) each cell's activation
            score sum over all of its tokens.
        n_active_tokens_per_cell: (cells, SAE features) how many active tokens
            each cell has for each feature.
        max_activation_per_feature: (SAE features,) the largest activation of
            each feature across the whole dataset.
        batch_size: number of cells processed at once.

    Returns:
        (cells, SAE features) float32 normalised mean activation scores, in the
        same row order as the inputs.
    """
    # A feature that never activated anywhere has max 0.
    # Its sums are all 0 too, so dividing by 1 instead keeps them at 0 and
    # avoids dividing by zero.
    max_activation_divisor = np.where(
        max_activation_per_feature > 0, max_activation_per_feature, 1.0
    ).astype(np.float64)

    n_cells = activation_sum_per_cell.shape[0]
    normalised_mean_activation_per_cell = np.empty(
        shape=activation_sum_per_cell.shape, dtype=np.float32
    )
    for batch_start in range(0, n_cells, batch_size):
        batch_end = min(batch_start + batch_size, n_cells)
        batch_scaled_sum = (
            activation_sum_per_cell[batch_start:batch_end] / max_activation_divisor
        )
        # A pair with no active tokens also has a sum of 0.
        # Dividing it by 1 instead of 0 keeps it at 0.
        batch_n_active_tokens = np.maximum(
            n_active_tokens_per_cell[batch_start:batch_end], 1
        )
        normalised_mean_activation_per_cell[batch_start:batch_end] = (
            batch_scaled_sum / batch_n_active_tokens
        ).astype(np.float32)
    return normalised_mean_activation_per_cell


def load_compare_within_labels(
    cell_metadata_path: Path, compare_within: str, cell_ids: np.ndarray
) -> np.ndarray:
    """Look up each cell's --compare_within value (e.g. its cell type) by cell ID.

    Args:
        cell_metadata_path: CSV written by the dataset's preprocessing notebook,
            with a cell_id column plus the compare_within column, one row per cell.
        compare_within: the CSV column to return, e.g. author_cell_type (Perez).
        cell_ids: (cells,) cell IDs, in the order of the cell activation matrix rows.

    Returns:
        (cells,) object array with each cell's compare_within value, in the same
        order as cell_ids.

    Raises:
        KeyError: a cell ID is missing from the CSV. This stops the run rather
            than quietly leaving that cell out of every comparison.
        ValueError: the CSV lists a cell ID more than once.
    """
    # keep_default_na=False reads every ID as the literal string it is, so an ID
    # such as "NA" is not turned into a missing value.
    cell_metadata = pd.read_csv(
        filepath_or_buffer=cell_metadata_path, dtype=str, keep_default_na=False
    )
    if not cell_metadata["cell_id"].is_unique:
        raise ValueError(
            f"{cell_metadata_path} lists at least one cell_id more than once. "
            "There should be exactly one row per cell, so each cell gets one "
            f"{compare_within} value."
        )
    compare_within_label_per_cell_id = dict(
        zip(cell_metadata["cell_id"], cell_metadata[compare_within])
    )
    return np.array(
        [compare_within_label_per_cell_id[cell_id] for cell_id in cell_ids.tolist()],
        dtype=object,
    )


def _assign_group_per_cell(
    condition_per_cell: np.ndarray, gene_list_path: Path | None
) -> tuple[np.ndarray, set]:
    """Find each cell's group, and the set of all groups.

    Without a gene list, each cell's group is its condition label.
    With one, each condition label is replaced by its group from the gene list.

    Args:
        condition_per_cell: (cells,) each cell's condition label from Stage 1.
        gene_list_path: optional CSV with gene_symbol and group columns.

    Returns:
        group_per_cell: (cells,) each cell's group. With a gene list, a cell
            whose label is not in the gene list gets None.
        all_groups: every group, including the control. With a gene list, this
            comes from the gene list, so it can include groups with no cells.
    """
    if gene_list_path is None:
        return condition_per_cell, set(condition_per_cell.tolist())

    gene_list = pd.read_csv(filepath_or_buffer=gene_list_path)
    group_per_gene = dict(zip(gene_list["gene_symbol"], gene_list["group"]))
    group_per_cell = np.array(
        [group_per_gene.get(gene) for gene in condition_per_cell.tolist()],
        dtype=object,
    )
    return group_per_cell, set(gene_list["group"])


def _compare_group_with_control(
    normalised_mean_activation_per_cell: np.ndarray,
    cell_ids: np.ndarray,
    condition_per_cell: np.ndarray,
    is_group_cell: np.ndarray,
    is_control_cell: np.ndarray,
    group: str,
    compare_within_label: str | None,
    comparison_dir: Path,
    auroc_threshold: float,
    min_cells: int,
) -> tuple[pd.DataFrame, pd.DataFrame] | None:
    """Score one group against the control and write the comparison's folder.

    The comparison is skipped when the group or the control has no cells.

    Args:
        normalised_mean_activation_per_cell: (cells, SAE features) normalised
            mean activation scores of every cell.
        cell_ids: (cells,) cell IDs, in the same row order.
        condition_per_cell: (cells,) each cell's condition label, in the same
            row order.
        is_group_cell: (cells,) True for the cells of the group in this comparison.
        is_control_cell: (cells,) True for the control cells in this comparison.
        group: the group's name.
        compare_within_label: the --compare_within value of this comparison
            (e.g. a cell type), or None when comparing across all cells.
        comparison_dir: folder this comparison's files are written to.
        auroc_threshold: minimum AUROC for a feature to pass.
        min_cells: minimum number of the group's cells that must activate a
            feature for it to pass.

    Returns:
        This comparison's AUROC table and passing-features table, for the
        combined files. None when the comparison is skipped.
    """
    comparison_dir.mkdir(parents=True, exist_ok=True)
    (comparison_dir / "group.txt").write_text(data=f"{group}\n")
    comparison_description = f"[{comparison_dir.name}] {group}"
    if compare_within_label is not None:
        (comparison_dir / "cell_subset.txt").write_text(
            data=f"{compare_within_label}\n"
        )
        comparison_description = (
            f"[{comparison_dir.name}] {group} within {compare_within_label}"
        )

    n_group_cells = int(is_group_cell.sum())
    n_control_cells = int(is_control_cell.sum())
    if n_group_cells == 0:
        print(
            f"  {comparison_description}: skipped, because there are no {group} "
            f"cells to compare with the {n_control_cells:,} control cells.",
            flush=True,
        )
        return None
    if n_control_cells == 0:
        print(
            f"  {comparison_description}: skipped, because there are no control "
            f"cells to compare the {n_group_cells:,} {group} cells with.",
            flush=True,
        )
        return None

    is_cell_for_comparison = is_group_cell | is_control_cell
    compared_activations = normalised_mean_activation_per_cell[is_cell_for_comparison]
    # True for this group's cells, False for the control cells.
    is_group_cell_among_compared = is_group_cell[is_cell_for_comparison]

    auroc_per_feature = compute_auroc_per_feature(
        cell_activations=compared_activations,
        in_group=is_group_cell_among_compared,
    )
    high_auroc_features = filter_features_by_auroc(
        auroc_scores=auroc_per_feature, threshold=auroc_threshold
    )
    # Only this group's cells are counted, not the control cells.
    n_active_group_cells_per_feature = count_group_cells_activating_each_feature(
        cell_activations=compared_activations,
        in_group=is_group_cell_among_compared,
        feature_indices=high_auroc_features,
    )
    passing_features = n_active_group_cells_per_feature[
        n_active_group_cells_per_feature["n_non_nt_cells_active"] >= min_cells
    ].reset_index(drop=True)

    np.save(file=comparison_dir / "auroc_scores.npy", arr=auroc_per_feature)
    np.save(
        file=comparison_dir / "unique_cells.npy", arr=cell_ids[is_cell_for_comparison]
    )
    np.save(
        file=comparison_dir / "cell_perturbed.npy",
        arr=condition_per_cell[is_cell_for_comparison],
    )
    passing_features.to_csv(
        path_or_buf=comparison_dir
        / f"features_passing_auroc_and_min_cells_{auroc_threshold}.csv",
        index=False,
    )
    print(
        f"  {comparison_description}: {n_group_cells:,} cells vs "
        f"{n_control_cells:,} control, "
        f"{len(high_auroc_features):,} above AUROC {auroc_threshold}, "
        f"{len(passing_features):,} after min_cells={min_cells}",
        flush=True,
    )

    # Label both tables with the comparison they came from.
    # In the AUROC table, non-alphanumerics in the group name are replaced by _,
    # as the notebooks reading it expect.
    comparison_labels = {"group": group}
    auroc_table_labels = {
        "group": re.sub(pattern=r"[^a-zA-Z0-9]+", repl="_", string=str(group)).strip(
            "_"
        )
    }
    if compare_within_label is not None:
        comparison_labels["cell_subset"] = compare_within_label
        auroc_table_labels["cell_subset"] = compare_within_label
    auroc_table = pd.DataFrame(
        data={
            **auroc_table_labels,
            "feature_idx": np.arange(stop=len(auroc_per_feature), dtype=np.int32),
            "auroc_score": auroc_per_feature.astype(np.float32),
        }
    )
    labelled_passing_features = passing_features.assign(**comparison_labels)[
        [*comparison_labels, *passing_features.columns]
    ]
    return auroc_table, labelled_passing_features


def score_groups(
    normalised_mean_activation_per_cell: np.ndarray,
    cell_ids: np.ndarray,
    condition_per_cell: np.ndarray,
    output_dir: Path,
    auroc_threshold: float,
    min_cells: int,
    control_label: str,
    gene_list_path: Path | None = None,
    compare_within_label_per_cell: np.ndarray | None = None,
) -> None:
    """Compare each group with the control and write the results.

    Each comparison gets its own numbered folder under analysis_per_group/.
    Every comparison's AUROCs and passing features are also written to
    all_auroc_scores.parquet and all_perturbed_features_<threshold>.csv.

    Args:
        normalised_mean_activation_per_cell: (cells, SAE features) normalised
            mean activation scores from compute_mean_activation_per_cell().
        cell_ids: (cells,) cell IDs, in the same row order.
        condition_per_cell: (cells,) each cell's condition label from Stage 1,
            in the same row order.
        output_dir: the layer's output directory. All outputs are written here.
        auroc_threshold: minimum AUROC for a feature to pass in a comparison.
        min_cells: minimum number of the group's cells that must activate a
            feature for it to pass.
        control_label: the group every other group is compared against, e.g.
            non-targeting or normal.
        gene_list_path: optional CSV with gene_symbol and group columns that maps
            each condition label to a group. When None, each condition label is
            its own group.
        compare_within_label_per_cell: optional (cells,) array, in the same row
            order, with each cell's --compare_within value (e.g. its cell type).
            When given, each group is compared with the control once per value,
            using only the cells with that value. When None, each group is
            compared with every control cell.

    Returns:
        None. The results are written to output_dir.
    """
    group_per_cell, all_groups = _assign_group_per_cell(
        condition_per_cell=condition_per_cell, gene_list_path=gene_list_path
    )
    is_control_cell = group_per_cell == control_label
    groups = sorted(group for group in all_groups if group != control_label)
    print(
        f"Comparing {len(groups)} groups with {int(is_control_cell.sum()):,} "
        f"{control_label!r} cells...",
        flush=True,
    )

    analysis_per_group_dir = output_dir / "analysis_per_group"
    comparison_results = []
    for group in groups:
        is_group_cell = group_per_cell == group

        if compare_within_label_per_cell is None:
            # Compare the group's cells with every control cell.
            # Comparison folders are numbered in the order the comparisons run.
            comparison_dir = analysis_per_group_dir / str(len(comparison_results))
            comparison_results.append(
                _compare_group_with_control(
                    normalised_mean_activation_per_cell=normalised_mean_activation_per_cell,
                    cell_ids=cell_ids,
                    condition_per_cell=condition_per_cell,
                    is_group_cell=is_group_cell,
                    is_control_cell=is_control_cell,
                    group=group,
                    compare_within_label=None,
                    comparison_dir=comparison_dir,
                    auroc_threshold=auroc_threshold,
                    min_cells=min_cells,
                )
            )
            continue

        # For each --compare_within value (e.g. cell type), compare the group's
        # cells with that value against the control cells with the same value.
        for compare_within_label in sorted(set(compare_within_label_per_cell.tolist())):
            is_cell_with_this_label = (
                compare_within_label_per_cell == compare_within_label
            )
            comparison_dir = analysis_per_group_dir / str(len(comparison_results))
            comparison_results.append(
                _compare_group_with_control(
                    normalised_mean_activation_per_cell=normalised_mean_activation_per_cell,
                    cell_ids=cell_ids,
                    condition_per_cell=condition_per_cell,
                    is_group_cell=is_group_cell & is_cell_with_this_label,
                    is_control_cell=is_control_cell & is_cell_with_this_label,
                    group=group,
                    compare_within_label=compare_within_label,
                    comparison_dir=comparison_dir,
                    auroc_threshold=auroc_threshold,
                    min_cells=min_cells,
                )
            )

    # Combine the comparisons that were not skipped into one file each.
    auroc_tables = [result[0] for result in comparison_results if result is not None]
    passing_features_tables = [
        result[1] for result in comparison_results if result is not None
    ]
    all_auroc_scores_path = output_dir / "all_auroc_scores.parquet"
    pd.concat(objs=auroc_tables, ignore_index=True).to_parquet(
        path=all_auroc_scores_path, index=False
    )
    all_passing_features_path = (
        output_dir / f"all_perturbed_features_{auroc_threshold}.csv"
    )
    pd.concat(objs=passing_features_tables, ignore_index=True).to_csv(
        path_or_buf=all_passing_features_path, index=False
    )
    print(
        f"Wrote {len(auroc_tables)} of {len(comparison_results)} comparisons to "
        f"{analysis_per_group_dir}, {all_auroc_scores_path} and "
        f"{all_passing_features_path}",
        flush=True,
    )


def main() -> None:
    parser = _build_arg_parser()
    args = parser.parse_args()
    if args.compare_within is not None and args.cell_metadata is None:
        parser.error("--compare_within needs --cell_metadata")
    output_dir = Path(args.output_dir)

    (
        cell_ids,
        condition_per_cell,
        activation_sum_per_cell,
        n_active_tokens_per_cell,
        max_activation_per_feature,
    ) = merge_stage1_tasks_output(
        activation_parts_dir=output_dir / "activation_parts", n_jobs=args.n_jobs
    )

    print("Computing each cell's normalised mean activation scores...", flush=True)
    normalised_mean_activation_per_cell = compute_mean_activation_per_cell(
        activation_sum_per_cell=activation_sum_per_cell,
        n_active_tokens_per_cell=n_active_tokens_per_cell,
        max_activation_per_feature=max_activation_per_feature,
        batch_size=args.batch_size,
    )
    # Free the two large tables before scoring, as only the normalised matrix
    # is needed from here on.
    del activation_sum_per_cell, n_active_tokens_per_cell

    np.save(
        file=output_dir / "cell_activation_matrix.npy",
        arr=normalised_mean_activation_per_cell,
    )
    np.save(file=output_dir / "cell_ids.npy", arr=cell_ids)
    np.save(file=output_dir / "cell_perturbed.npy", arr=condition_per_cell)
    np.save(file=output_dir / "feature_max.npy", arr=max_activation_per_feature)
    print(
        f"  cell_activation_matrix {normalised_mean_activation_per_cell.shape} "
        f"→ {output_dir}",
        flush=True,
    )

    compare_within_label_per_cell = None
    if args.compare_within is not None:
        compare_within_label_per_cell = load_compare_within_labels(
            cell_metadata_path=Path(args.cell_metadata),
            compare_within=args.compare_within,
            cell_ids=cell_ids,
        )

    gene_list_path = None
    if args.gene_list is not None:
        gene_list_path = Path(args.gene_list)

    # This writes every comparison's results to output_dir.
    score_groups(
        normalised_mean_activation_per_cell=normalised_mean_activation_per_cell,
        cell_ids=cell_ids,
        condition_per_cell=condition_per_cell,
        output_dir=output_dir,
        auroc_threshold=args.auroc_threshold,
        min_cells=args.min_cells,
        control_label=args.control_label,
        gene_list_path=gene_list_path,
        compare_within_label_per_cell=compare_within_label_per_cell,
    )


if __name__ == "__main__":
    main()
