"""Extract real human donor PBS CD14+ Monocyte single-cell pseudobulk from slaf-project/Parse-10M.

Downloads individual Lance data files via direct HTTPS /resolve/main/ URLs into /tmp, reads them
offline via pylance's LanceFileReader (zero rustls network calls), aligns to decoder-parse.genes.txt
(18,330 genes) normalized to Table M.4 target depth S = 52,998.0 (log1p), writes
research/m0b/real_parse_pbmc_controls.json, and deletes all temporary /tmp files.
"""
from __future__ import annotations

import json
import math
import pathlib
import shutil
import urllib.request

from lance.file import LanceFileReader

REPO_ROOT = pathlib.Path(__file__).resolve().parents[2]
HF_DATASET_BASE = "https://huggingface.co/datasets/slaf-project/Parse-10M/resolve/main"
HF_API_BASE = "https://huggingface.co/api/datasets/slaf-project/Parse-10M/tree/main"


def _download(rel_path: str, dst: pathlib.Path) -> pathlib.Path:
    dst.parent.mkdir(parents=True, exist_ok=True)
    if not dst.is_file():
        url = f"{HF_DATASET_BASE}/{rel_path}"
        req = urllib.request.Request(url, headers={"User-Agent": "cork-research/0.1"})
        with urllib.request.urlopen(req, timeout=120) as resp:
            dst.write_bytes(resp.read())
    return dst


def _list_tree(subpath: str) -> list[dict]:
    out: list[dict] = []
    url: str | None = f"{HF_API_BASE}/{subpath}"
    while url:
        req = urllib.request.Request(url, headers={"User-Agent": "cork-research/0.1"})
        with urllib.request.urlopen(req, timeout=60) as resp:
            out.extend(json.loads(resp.read()))
            link = resp.headers.get("Link", "")
            nxt = None
            for part in link.split(","):
                if 'rel="next"' in part:
                    nxt = part.split(";")[0].strip().strip("<>")
            url = nxt
    return out


def main() -> None:
    tmp = pathlib.Path("/tmp/cork_parse10m_stage")
    shutil.rmtree(tmp, ignore_errors=True)
    tmp.mkdir(parents=True, exist_ok=True)

    try:
        # 1. Read genes.lance single data file (547 KB)
        g_files = [x["path"] for x in _list_tree("genes.lance/data") if x["path"].endswith(".lance")]
        g_local = _download(g_files[0], tmp / "genes.lance")
        g_tbl = LanceFileReader(str(g_local)).read_all().to_table()
        print("genes schema:", g_tbl.schema.names, "rows:", g_tbl.num_rows, flush=True)

        g_cols = g_tbl.schema.names
        gid_col = "gene_integer_id" if "gene_integer_id" in g_cols else next(c for c in g_cols if "integer" in c.lower())
        gsym_col = "gene_id" if "gene_id" in g_cols else next(c for c in g_cols if c != gid_col and "gene" in c.lower())
        gene_int_to_sym = {
            int(i): str(s).strip().upper()
            for i, s in zip(g_tbl[gid_col].to_pylist(), g_tbl[gsym_col].to_pylist())
            if i is not None and s is not None
        }
        print(f"Loaded {len(gene_int_to_sym)} gene symbols (sample: {list(gene_int_to_sym.items())[:5]})", flush=True)

        # 2. Read PBS CD14 Mono cells from cells.lance shards (including cell_start_index!)
        c_files = [x["path"] for x in _list_tree("cells.lance/data") if x["path"].endswith(".lance")]
        # Pick smallest cells shard first (18 MB) so we find a Donor PBS CD14 Mono cohort immediately!
        c_files_with_sizes = sorted(
            [x for x in _list_tree("cells.lance/data") if x["path"].endswith(".lance")],
            key=lambda item: int(item.get("size", 0)),
        )
        donor_groups: dict[tuple[str, str], list[tuple[int, int]]] = {}

        for ent in c_files_with_sizes:
            cf = ent["path"]
            c_local = _download(cf, tmp / pathlib.Path(cf).name)
            c_reader = LanceFileReader(str(c_local))
            full_t = c_reader.read_all().to_table()
            c_cols = full_t.schema.names
            c_tbl = full_t.select(["cell_integer_id", "cell_start_index", "cytokine", "cell_type", "donor"])
            del full_t
            for cid, cstart, cy, ct, dn in zip(
                c_tbl["cell_integer_id"].to_pylist(),
                c_tbl["cell_start_index"].to_pylist(),
                c_tbl["cytokine"].to_pylist(),
                c_tbl["cell_type"].to_pylist(),
                c_tbl["donor"].to_pylist(),
            ):
                if cy is not None and ct is not None and dn is not None:
                    if str(cy).strip().upper() == "PBS" and "CD14" in str(ct).upper():
                        key = (str(dn).strip(), str(ct).strip())
                        donor_groups.setdefault(key, []).append((int(cid), int(cstart)))
            c_local.unlink(missing_ok=True)
            best_now = max((len(v) for v in donor_groups.values()), default=0)
            print(f"Scanned {pathlib.Path(cf).name}: best PBS CD14 Mono donor cohort = {best_now} cells", flush=True)
            if best_now >= 64:
                break

        if not donor_groups:
            raise RuntimeError("Did not find PBS CD14 Mono cells in cells.lance")

        best_key, best_cells = max(donor_groups.items(), key=lambda kv: len(kv[1]))
        best_cells.sort(key=lambda pair: pair[0])
        # Take 64 contiguous cells by cell_integer_id so they sit in 1 single expression shard!
        selected_pairs = best_cells[:64]
        wanted_cids = {cid for cid, _ in selected_pairs}
        min_cid, max_cid = selected_pairs[0][0], selected_pairs[-1][0]
        min_start = selected_pairs[0][1]
        print(
            f"Chosen cohort {best_key}: {len(selected_pairs)} PBS cells, "
            f"cids={min_cid}..{max_cid}, cell_start_index={min_start}",
            flush=True,
        )

        # 3. Read latest expression.lance manifest and intersect with actual expression.lance/data filenames!
        import re
        valid_expr_map = {
            pathlib.Path(x["path"]).name: x["path"]
            for x in _list_tree("expression.lance/data")
            if x["path"].endswith(".lance")
        }
        ver_entries = [x["path"] for x in _list_tree("expression.lance/_versions") if x["path"].endswith(".manifest")]
        ver_entries.sort()  # lowest inverted u64 = latest version!
        manifest_bytes = _download(ver_entries[0], tmp / "latest_expr.manifest").read_bytes()
        ordered_shards: list[str] = []
        seen_sh: set[str] = set()
        for m in re.finditer(rb"([0-9a-f]{50}\.lance)", manifest_bytes):
            sname = m.group(1).decode("ascii")
            if sname in valid_expr_map and sname not in seen_sh:
                seen_sh.add(sname)
                ordered_shards.append(valid_expr_map[sname])
        print(f"Parsed {len(ordered_shards)}/{len(valid_expr_map)} verified ordered shards from {ver_entries[0]}", flush=True)

        est_idx = max(0, min(len(ordered_shards) - 1, min_start // 10_000_000))

        lo, hi = 0, len(ordered_shards) - 1
        probe_cache: dict[int, tuple[int, int, pathlib.Path]] = {}

        def _probe_shard(idx: int) -> tuple[int, int, pathlib.Path]:
            if idx in probe_cache:
                return probe_cache[idx]
            p = _download(ordered_shards[idx], tmp / f"eshard_{idx}.lance")
            rdr = LanceFileReader(str(p))
            n_r = rdr.metadata().num_rows
            first_cid = int(rdr.read_range(0, 1).to_table()["cell_integer_id"][0].as_py())
            last_cid = int(rdr.read_range(n_r - 1, 1).to_table()["cell_integer_id"][0].as_py())
            print(f"  Probed shard[{idx}]: rows={n_r}, cell_integer_id={first_cid}..{last_cid}", flush=True)
            probe_cache[idx] = (first_cid, last_cid, p)
            return first_cid, last_cid, p

        # Narrow search window using proportional estimate first
        f0, l0, _ = _probe_shard(est_idx)
        if l0 < min_cid:
            lo = est_idx + 1
        elif f0 > max_cid:
            hi = est_idx - 1
        else:
            lo = hi = est_idx

        center_idx = est_idx
        while lo <= hi:
            mid = (lo + hi) // 2
            f_c, l_c, _ = _probe_shard(mid)
            if l_c < min_cid:
                lo = mid + 1
            elif f_c > max_cid:
                hi = mid - 1
            else:
                center_idx = mid
                break

        # Collect matching cells from center_idx (and neighbors center_idx-1, center_idx+1 if spanning boundary)
        scan_indices = [center_idx]
        if center_idx > 0 and probe_cache[center_idx][0] > min_cid:
            scan_indices.insert(0, center_idx - 1)
        if center_idx + 1 < len(ordered_shards) and probe_cache[center_idx][1] < max_cid:
            scan_indices.append(center_idx + 1)

        matched_cids_found: set[int] = set()
        raw_sums: dict[str, float] = {}
        tot_umi = 0.0

        for s_idx in scan_indices:
            _, _, spath = _probe_shard(s_idx)
            etbl = LanceFileReader(str(spath)).read_all().to_table()
            for cv, gv, vv in zip(
                etbl["cell_integer_id"].to_pylist(),
                etbl["gene_integer_id"].to_pylist(),
                etbl["value"].to_pylist(),
            ):
                ic = int(cv)
                if ic not in wanted_cids:
                    continue
                sym = gene_int_to_sym.get(int(gv))
                if sym is None:
                    continue
                fv = float(vv)
                if fv > 0.0:
                    matched_cids_found.add(ic)
                    raw_sums[sym] = raw_sums.get(sym, 0.0) + fv
                    tot_umi += fv

        donor_name, ctype_name = best_key
        matched_cids = sorted(matched_cids_found)
        if not matched_cids or tot_umi <= 0.0:
            raise RuntimeError("Zero UMI matched in located shards")

        parse_genes = [
            g.strip().upper()
            for g in (REPO_ROOT / "research/m0a/vocab/decoder-parse.genes.txt").read_text(encoding="utf-8").splitlines()
            if g.strip()
        ]
        target_depth = 52998.0
        scale = target_depth / tot_umi
        aligned_expr = [round(math.log1p(raw_sums.get(g, 0.0) * scale), 6) for g in parse_genes]
        n_pos = sum(1 for v in aligned_expr if v > 0.0)
        top15 = sorted(zip(parse_genes, aligned_expr), key=lambda kv: kv[1], reverse=True)[:15]
        print(f"SUCCESS: {donor_name} | {ctype_name} | n_cells={len(matched_cids)} | total_umi={tot_umi} | pos_genes={n_pos}", flush=True)
        print("Top 12 expressed genes:", top15[:12], flush=True)

        out_record = {
            "dataset_source": "huggingface.co/datasets/slaf-project/Parse-10M",
            "cell_identifier": f"parse10m_{donor_name}_{ctype_name.replace(' ', '_')}_PBS_n{len(matched_cids)}",
            "donor": donor_name,
            "cell_type": ctype_name,
            "condition": "PBS",
            "aggregated_single_cell_count": len(matched_cids),
            "selected_cell_integer_ids": matched_cids,
            "total_raw_umi": tot_umi,
            "target_library_depth_table_m4": target_depth,
            "positive_gene_count": n_pos,
            "top15_genes": [{"gene": g, "log1p_expr": v} for g, v in top15],
            "genes": parse_genes,
            "expression": aligned_expr,
        }
        out_file = REPO_ROOT / "research/m0b/real_parse_pbmc_controls.json"
        out_file.parent.mkdir(parents=True, exist_ok=True)
        out_file.write_text(json.dumps(out_record), encoding="utf-8")
        print(f"Saved {out_file} ({out_file.stat().st_size / 1e6:.2f} MB)", flush=True)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    main()
