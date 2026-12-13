"""
Build versioned v2 per-line Tahoe-100M plate5 DMSO_TF control baselines using
Google CellGemma's official Tahoe preprocessing (Tables M.4 & M.11):
  - Same plate5 pass_filter='full' DMSO_TF vehicle cells (shards 444, 445; treated rows excluded)
  - Deterministic cell-selection rule: sort verified barcodes lexicographically, shuffle with
    fixed seed=42 (random.Random(42)), partition into non-overlapping groups of 20 cells
    (discard remainder < 20)
  - For each group of 20 cells: sum raw counts across all 20 cells, scale total summed counts
    to 1,543.0, apply natural log1p(x), then average across groups
  - Align to 19,720 CellGemma tahoe_genes and compute baseline = max(0, ctrl_expr + mean_delta_global)

Preserves all v1 baseline files untouched; writes *_v2.json with pinned SHA-256 digests.
"""
import hashlib
import io
import json
import math
import random
import time
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pyarrow.parquet as pq
from huggingface_hub import HfFileSystem, hf_hub_download

TAHOE_REV = "349e2a55f5538a3e73b32a06c6bdd8e9e87011e8"
TAHOE_DS = "tahoebio/Tahoe-100M"
MODEL_ID = "google/cellgemma-e4b"
NUM_SHARDS = 3388
PLATE5_SHARDS = (444, 445)
TARGET_SAMPLES = {"smp_1973", "smp_1974"}
GROUP_SIZE = 20
SCALE_TARGET = 1543.0
SHUFFLE_SEED = 42

PDAC_LINES = [
    {"cell_context": "PANC-1", "depmap_id": "ACH-000164", "cellosaur_id": "CVCL_0480", "slug": "ach-000164"},
    {"cell_context": "MIA PaCa-2", "depmap_id": "ACH-000601", "cellosaur_id": "CVCL_0428", "slug": "ach-000601"},
    {"cell_context": "AsPC-1", "depmap_id": "ACH-000222", "cellosaur_id": "CVCL_0152", "slug": "ach-000222"},
]


def shard_path(idx: int) -> str:
    return f"datasets/{TAHOE_DS}@{TAHOE_REV}/data/train-{idx:05d}-of-{NUM_SHARDS:05d}.parquet"


def load_gene_token_map() -> dict[int, str]:
    url = f"https://huggingface.co/datasets/{TAHOE_DS}/resolve/{TAHOE_REV}/metadata/gene_metadata.parquet"
    data = urllib.request.urlopen(url, timeout=60).read()
    table = pq.read_table(io.BytesIO(data))
    out: dict[int, str] = {}
    for tid, sym in zip(table["token_id"].to_pylist(), table["gene_symbol"].to_pylist()):
        if tid is not None and sym:
            out[int(tid)] = str(sym).strip().upper()
    return out


def verify_barcodes_pass_filter(barcodes: list[str]) -> set[str]:
    CHUNK = 10
    batches = [barcodes[i : i + CHUNK] for i in range(0, len(barcodes), CHUNK)]

    def _check_batch(batch: list[str]) -> set[str]:
        or_clause = " OR ".join('"BARCODE_SUB_LIB_ID"=\'' + b.replace("'", "") + "'" for b in batch)
        where = f'({or_clause}) AND "pass_filter"=\'full\' AND "drug"=\'DMSO_TF\' AND "plate"=\'plate5\''
        q = urllib.parse.urlencode({
            "dataset": TAHOE_DS,
            "config": "obs_metadata",
            "split": "train",
            "where": where,
            "offset": 0,
            "length": len(batch),
        })
        url = f"https://datasets-server.huggingface.co/filter?{q}"
        for attempt in range(4):
            try:
                req = urllib.request.Request(url, headers={"User-Agent": "VirtualCellAtHome-PDACBaselineV2/1.0"})
                res = json.loads(urllib.request.urlopen(req, timeout=60).read().decode("utf-8"))
                out: set[str] = set()
                for r in res.get("rows") or []:
                    bc = (r.get("row") or r).get("BARCODE_SUB_LIB_ID")
                    if bc:
                        out.add(str(bc))
                return out
            except Exception:
                if attempt == 3:
                    raise
                time.sleep(1.5 * (attempt + 1))
        return set()

    passing: set[str] = set()
    with ThreadPoolExecutor(max_workers=2) as ex:
        for s in ex.map(_check_batch, batches):
            passing |= s
    return passing


def main() -> None:
    data_dir = Path(__file__).resolve().parent.parent / "worker/public/assets/data"
    tahoe_genes = [g.upper() for g in json.loads((data_dir / "tahoe_genes.json").read_text(encoding="utf-8"))]
    gene_to_idx = {g: i for i, g in enumerate(tahoe_genes)}

    md_path = hf_hub_download(MODEL_ID, "decoders/tahoe/mean_delta_global.json", local_files_only=True)
    raw_md = json.loads(Path(md_path).read_text(encoding="utf-8"))
    mean_vec = np.asarray([float(raw_md[g]) for g in tahoe_genes], dtype=np.float32)

    print("1. Loading Tahoe-100M gene_metadata.parquet ...", flush=True)
    token_to_sym = load_gene_token_map()
    print(f"   Loaded {len(token_to_sym):,} gene token mappings.", flush=True)

    print(f"2. Streaming plate5 DMSO_TF shards {PLATE5_SHARDS} ...", flush=True)
    fs = HfFileSystem()
    cvcl_set = {spec["cellosaur_id"] for spec in PDAC_LINES}
    raw_cells_by_cvcl: dict[str, dict[str, tuple[list[int], list[float]]]] = {c: {} for c in cvcl_set}

    for s_idx in PLATE5_SHARDS:
        print(f"   Reading shard {s_idx:04d} ...", flush=True)
        with fs.open(shard_path(s_idx), "rb") as f:
            tbl = pq.read_table(
                f,
                columns=["BARCODE_SUB_LIB_ID", "cell_line_id", "sample", "drug", "plate", "genes", "expressions"],
            )
        for bc, cvcl, smp, drug, plate, g_ids, exprs in zip(
            tbl["BARCODE_SUB_LIB_ID"].to_pylist(),
            tbl["cell_line_id"].to_pylist(),
            tbl["sample"].to_pylist(),
            tbl["drug"].to_pylist(),
            tbl["plate"].to_pylist(),
            tbl["genes"].to_pylist(),
            tbl["expressions"].to_pylist(),
        ):
            if plate != "plate5" or drug != "DMSO_TF" or smp not in TARGET_SAMPLES or cvcl not in cvcl_set:
                continue
            raw_cells_by_cvcl[cvcl][str(bc)] = (g_ids, exprs)

    print("3. Verifying pass_filter='full' & applying Google Tahoe v2 preprocessing (groups of 20 -> sum -> scale 1543 -> log1p) ...", flush=True)
    manifest = []
    for spec in PDAC_LINES:
        cvcl = spec["cellosaur_id"]
        depmap = spec["depmap_id"]
        name = spec["cell_context"]
        cells_map = raw_cells_by_cvcl[cvcl]
        passing_bcs = verify_barcodes_pass_filter(sorted(cells_map.keys()))
        verified_sorted = sorted(passing_bcs)

        # Verify exact barcode identity match with v1!
        v1_path = data_dir / f"tahoe_baseline_{spec['slug']}.json"
        v1_data = json.loads(v1_path.read_text(encoding="utf-8"))
        v1_bc_sha = v1_data.get("barcodes_sha256")
        cur_bc_sha = hashlib.sha256("\n".join(verified_sorted).encode("utf-8")).hexdigest()
        assert cur_bc_sha == v1_bc_sha, f"Barcode set drift vs v1 for {name}: {cur_bc_sha} != {v1_bc_sha}"

        # Deterministic seeded shuffle + partition into full groups of 20
        rng = random.Random(SHUFFLE_SEED)
        shuffled = list(verified_sorted)
        rng.shuffle(shuffled)
        n_groups = len(shuffled) // GROUP_SIZE
        if n_groups == 0:
            raise RuntimeError(f"Fewer than {GROUP_SIZE} verified cells for {name}: {len(shuffled)}")
        groups = [shuffled[g * GROUP_SIZE : (g + 1) * GROUP_SIZE] for g in range(n_groups)]

        group_vectors = []
        for grp in groups:
            sum_vec = np.zeros(len(tahoe_genes), dtype=np.float64)
            total_raw_counts = 0.0
            for bc in grp:
                g_ids, exprs = cells_map[bc]
                for gid, val in zip(g_ids, exprs):
                    v = float(val)
                    if v <= 0.0:
                        continue
                    total_raw_counts += v
                    sym = token_to_sym.get(int(gid))
                    if sym is not None:
                        g_idx = gene_to_idx.get(sym)
                        if g_idx is not None:
                            sum_vec[g_idx] += v
            if total_raw_counts <= 0.0:
                raise RuntimeError(f"Zero total counts in group for {name}")
            scaled = sum_vec * (SCALE_TARGET / total_raw_counts)
            log1p_vec = np.log1p(scaled)
            group_vectors.append(log1p_vec)

        ctrl_expr = np.mean(np.stack(group_vectors, axis=0), axis=0).astype(np.float32)
        baseline = np.maximum(0.0, ctrl_expr + mean_vec)

        ctrl_rounded = [round(float(x), 4) for x in ctrl_expr]
        base_rounded = [round(float(x), 4) for x in baseline]
        used_bcs_in_groups = [bc for grp in groups for bc in grp]
        groups_sha256 = hashlib.sha256(json.dumps(groups, separators=(",", ":")).encode("utf-8")).hexdigest()

        digest_src = json.dumps(
            {"depmap_id": depmap, "n_genes": len(tahoe_genes), "ctrl_expr": ctrl_rounded},
            separators=(",", ":"),
        ).encode("utf-8")
        baseline_sha256 = hashlib.sha256(digest_src).hexdigest()
        baseline_id = f"tahoe-plate5-dmso-{spec['slug']}-v2"

        payload = {
            "dataset": "tahoe",
            "version": "v2",
            "cell_context": name,
            "depmap_id": depmap,
            "cellosaur_id": cvcl,
            "baseline_id": baseline_id,
            "baseline_sha256": baseline_sha256,
            "source_dataset": TAHOE_DS,
            "source_revision": TAHOE_REV,
            "plate": "plate5",
            "control_drug": "DMSO_TF",
            "samples": sorted(TARGET_SAMPLES),
            "shards_used": [shard_path(s) for s in PLATE5_SHARDS],
            "n_cells_pool": len(verified_sorted),
            "n_cells_used": len(used_bcs_in_groups),
            "group_size": GROUP_SIZE,
            "n_groups": n_groups,
            "scale_target": SCALE_TARGET,
            "shuffle_seed": SHUFFLE_SEED,
            "pool_barcodes_sha256": cur_bc_sha,
            "groups_sha256": groups_sha256,
            "groups_barcodes": groups,
            "sampling_rule": (
                f"Identical verified pass_filter='full' DMSO_TF pool as v1 (pool_barcodes_sha256={cur_bc_sha[:12]}), "
                f"sorted lexicographically, shuffled with Python random.Random({SHUFFLE_SEED}), partitioned into "
                f"{n_groups} non-overlapping groups of {GROUP_SIZE} cells (discarding remainder {len(verified_sorted) - len(used_bcs_in_groups)})."
            ),
            "preprocessing": (
                f"Google CellGemma Tahoe preprocessing: sum raw counts per group of {GROUP_SIZE} cells -> "
                f"scale each group total to {SCALE_TARGET:g} -> natural log1p -> mean across {n_groups} groups -> "
                f"aligned to 19,720 CellGemma tahoe_genes -> baseline = max(0, ctrl_expr + mean_delta_global)"
            ),
            "cell_index": 0,
            "cell_id": baseline_id,
            "n_genes": len(tahoe_genes),
            "ctrl_expr": ctrl_rounded,
            "baseline": base_rounded,
        }
        out_path = data_dir / f"tahoe_baseline_{spec['slug']}_v2.json"
        out_path.write_text(json.dumps(payload, separators=(",", ":")), encoding="utf-8")
        nnz = sum(1 for x in ctrl_rounded if x > 0)
        print(
            f"   Wrote {out_path.name} ({out_path.stat().st_size:,} B) | pool={len(verified_sorted)} -> {n_groups}x20={len(used_bcs_in_groups)} cells | nnz={nnz}/19720 | sha256={baseline_sha256[:16]} (matches v1 pool!)",
            flush=True,
        )
        manifest.append({
            "cell_context": name,
            "depmap_id": depmap,
            "cellosaur_id": cvcl,
            "baseline_id": baseline_id,
            "baseline_sha256": baseline_sha256,
            "pool_barcodes_sha256": cur_bc_sha,
            "groups_sha256": groups_sha256,
            "n_cells_pool": len(verified_sorted),
            "n_groups": n_groups,
            "n_cells_used": len(used_bcs_in_groups),
            "nnz_genes": nnz,
            "asset": f"/assets/data/tahoe_baseline_{spec['slug']}_v2.json",
        })

    print("\n=== PDAC V2 BASELINE MANIFEST ===", flush=True)
    print(json.dumps(manifest, indent=2), flush=True)


if __name__ == "__main__":
    main()
