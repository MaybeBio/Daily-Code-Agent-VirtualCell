#!/usr/bin/env bash
set -euo pipefail

# Score frozen trajectories. Generate trajectories separately with the documented
# inference recipe; this entry does not change their experimental protocol.
script_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
python_bin="${PYTHON_BIN:-python}"
: "${HESC_JSON_DIR:?Set HESC_JSON_DIR to the validated Fig. 6c raw JSON directory}"
: "${TRAJECTORY_ROOT:?Set TRAJECTORY_ROOT to the frozen cross-dataset trajectories}"
: "${RESULT_ROOT:?Set RESULT_ROOT to a new output directory}"
: "${BENCHMARK_ROOT:?Set BENCHMARK_ROOT to benchmark_GRN}"

"$python_bin" "$script_dir/run_fig06d_query_to_key.py" \
    --benchmark-root "$BENCHMARK_ROOT" \
    --trajectory-root "$TRAJECTORY_ROOT" \
    --hesc-json-dir "$HESC_JSON_DIR" \
    --outdir "$RESULT_ROOT"
