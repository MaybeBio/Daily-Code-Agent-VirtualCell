"""
Build verified per-line Tahoe-100M plate5 DMSO_TF control baselines for:
  - PANC-1     (ACH-000164 / CVCL_0480)
  - MIA PaCa-2 (ACH-000601 / CVCL_0428)
  - AsPC-1     (ACH-000222 / CVCL_0152)

Strictly control-only (DMSO_TF, pass_filter='full', plate5). Treated rows are NEVER included.
Streams deterministic Tahoe-100M plate5 shards (442..445 at pinned revision), verifies every
collected barcode against obs_metadata (`pass_filter='full'`), computes CP10K -> log1p ->
pseudobulk mean aligned to the 19,720 CellGemma tahoe_genes, and writes versioned JSON
baselines with SHA-256 digests under worker/public/assets/data/.
"""
import hashlib
import io
import json
import math
import urllib.parse
import urllib.request
from pathlib import Path

import numpy as np
import pyarrow.parquet as pq
from huggingface_hub import HfFileSystem, hf_hub_download

TAHOE_REV = "349e2a55f5538a3e73b32a06c6bdd8e9e87011e8"
TAHOE_DS = "tahoebio/Tahoe-100M"
MODEL_ID = "google/cellgemma-e4b"
NUM_SHARDS = 3388
PLATE5_SHARDS = (444, 445)

PDAC_LINES = [
    {"cell_context": "PANC-1", "depmap_id": "ACH-000164", "cellosaur_id": "CVCL_0480", "slug": "ach-000164"},
    {"cell_context": "MIA PaCa-2", "depmap_id": "ACH-000601", "cellosaur_id": "CVCL_0428", "slug": "ach-000601"},
    {"cell_context": "AsPC-1", "depmap_id": "ACH-000222", "cellosaur_id": "CVCL_0152", "slug": "ach-000222"},
]
TARGET_SAMPLES = {"smp_1973", "smp_1974"}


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
    """Query Tahoe obs_metadata with gentle concurrency + retry to retain ONLY pass_filter='full' DMSO_TF barcodes."""
    import time
    from concurrent.futures import ThreadPoolExecutor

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
                req = urllib.request.Request(url, headers={"User-Agent": "VirtualCellAtHome-PDACBaselineBuilder/1.0"})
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
    raw_cells_by_cvcl: dict[str, list[tuple[str, list[int], list[float]]]] = {c: [] for c in cvcl_set}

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
            raw_cells_by_cvcl[cvcl].append((str(bc), g_ids, exprs))

    print("3. Verifying pass_filter='full' in obs_metadata & computing CP10K + log1p pseudobulks ...", flush=True)
    manifest = []
    for spec in PDAC_LINES:
        cvcl = spec["cellosaur_id"]
        depmap = spec["depmap_id"]
        name = spec["cell_context"]
        candidates = raw_cells_by_cvcl[cvcl]
        candidate_bcs = [c[0] for c in candidates]
        passing_bcs = verify_barcodes_pass_filter(candidate_bcs)
        print(f"   {name} ({depmap}): {len(passing_bcs)}/{len(candidates)} cells passed obs_metadata pass_filter='full'", flush=True)

        acc = np.zeros(len(tahoe_genes), dtype=np.float64)
        used_bcs: list[str] = []
        for bc, g_ids, exprs in candidates:
            if bc not in passing_bcs:
                continue
            pairs = []
            total_cnt = 0.0
            for gid, val in zip(g_ids, exprs):
                v = float(val)
                if v <= 0.0:
                    continue
                total_cnt += v
                sym = token_to_sym.get(int(gid))
                if sym is not None:
                    g_idx = gene_to_idx.get(sym)
                    if g_idx is not None:
                        pairs.append((g_idx, v))
            if total_cnt <= 0.0 or not pairs:
                continue
            scale = 10000.0 / total_cnt
            for g_idx, v in pairs:
                acc[g_idx] += math.log1p(v * scale)
            used_bcs.append(bc)

        n_used = len(used_bcs)
        if n_used == 0:
            raise RuntimeError(f"Zero QC-passing DMSO_TF cells for {name}")

        ctrl_expr = (acc / float(n_used)).astype(np.float32)
        baseline = np.maximum(0.0, ctrl_expr + mean_vec)
        ctrl_rounded = [round(float(x), 4) for x in ctrl_expr]
        base_rounded = [round(float(x), 4) for x in baseline]
        used_bcs_sorted = sorted(used_bcs)
        barcodes_sha256 = hashlib.sha256("\n".join(used_bcs_sorted).encode("utf-8")).hexdigest()

        digest_src = json.dumps(
            {"depmap_id": depmap, "n_genes": len(tahoe_genes), "ctrl_expr": ctrl_rounded},
            separators=(",", ":"),
        ).encode("utf-8")
        baseline_sha256 = hashlib.sha256(digest_src).hexdigest()
        baseline_id = f"tahoe-plate5-dmso-{spec['slug']}-v1"

        payload = {
            "dataset": "tahoe",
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
            "n_cells_used": n_used,
            "barcodes_sha256": barcodes_sha256,
            "barcodes_sample_first10": used_bcs_sorted[:10],
            "sampling_rule": f"All pass_filter='full' DMSO_TF control cells from Tahoe-100M plate5 shards {list(PLATE5_SHARDS)} (samples smp_1973, smp_1974), verified by BARCODE_SUB_LIB_ID against obs_metadata; treated rows strictly excluded.",
            "preprocessing": "CP10K library-size normalization -> log1p -> pseudobulk mean -> aligned to 19,720 CellGemma tahoe_genes -> baseline = max(0, ctrl_expr + mean_delta_global)",
            "cell_index": 0,
            "cell_id": baseline_id,
            "n_genes": len(tahoe_genes),
            "ctrl_expr": ctrl_rounded,
            "baseline": base_rounded,
        }
        out_path = data_dir / f"tahoe_baseline_{spec['slug']}.json"
        out_path.write_text(json.dumps(payload, separators=(",", ":")), encoding="utf-8")
        nnz = sum(1 for x in ctrl_rounded if x > 0)
        print(
            f"   Wrote {out_path.name} ({out_path.stat().st_size:,} B) | n_cells={n_used} | nnz={nnz}/19720 | sha256={baseline_sha256[:16]}",
            flush=True,
        )
        manifest.append({
            "cell_context": name,
            "depmap_id": depmap,
            "cellosaur_id": cvcl,
            "baseline_id": baseline_id,
            "baseline_sha256": baseline_sha256,
            "barcodes_sha256": barcodes_sha256,
            "n_cells_used": n_used,
            "nnz_genes": nnz,
            "asset": f"/assets/data/tahoe_baseline_{spec['slug']}.json",
        })

    print("\n=== PDAC BASELINE MANIFEST ===", flush=True)
    print(json.dumps(manifest, indent=2), flush=True)


if __name__ == "__main__":
    main()
