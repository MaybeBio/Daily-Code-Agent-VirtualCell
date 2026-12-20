"""Control-cell loader backed exclusively by measured single-cell transcriptomes.

- `tahoe` (19,720 genes) and `k562` (18,238 genes): upstream `controls_sample.subset.json`
  from `google/cellgemma-e4b` (`6212145`).
- `parse` (18,330 genes): measured human donor PBS CD14+ Monocyte pseudobulk (`Donor4`, `n=64`
  single cells, `525,254` raw UMI normalized to Table M.4 target depth `52,998.0`, natural `log1p`)
  extracted from `slaf-project/Parse-10M` at `research/m0b/real_parse_pbmc_controls.json`.
"""
from __future__ import annotations

import json
import pathlib


def load_control_profile(
    repo_root: pathlib.Path,
    decoder_key: str,
    cell_idx: int = 0,
) -> tuple[str, tuple[str, ...], tuple[float, ...], bool]:
    """Return (cell_identifier, genes_upper, control_expr, is_measured_cell)."""
    root = pathlib.Path(repo_root)
    ref_dir = root / "research/m0a/ref_6212145"
    subset_path = ref_dir / "controls_sample.subset.json"
    if subset_path.is_file():
        data = json.loads(subset_path.read_text(encoding="utf-8"))
        if decoder_key in data:
            entry = data[decoder_key]
            genes = tuple(str(g).upper() for g in entry["genes"])
            cells = entry["cells"]
            chosen = cells[min(cell_idx, len(cells) - 1)]
            expr = tuple(float(v) for v in chosen["expression"])
            cid = str(chosen.get("cell_id", f"{decoder_key}_controls_sample_c{cell_idx}"))
            return cid, genes, expr, True

    if decoder_key == "parse":
        parse_real_path = root / "research/m0b/real_parse_pbmc_controls.json"
        if not parse_real_path.is_file():
            raise FileNotFoundError(
                f"Measured Parse-10M PBS control profile required at {parse_real_path}"
            )
        rec = json.loads(parse_real_path.read_text(encoding="utf-8"))
        genes = tuple(str(g).upper() for g in rec["genes"])
        expr = tuple(float(v) for v in rec["expression"])
        return str(rec["cell_identifier"]), genes, expr, True

    raise KeyError(f"No measured control cell bundle available locally for decoder {decoder_key!r}")
