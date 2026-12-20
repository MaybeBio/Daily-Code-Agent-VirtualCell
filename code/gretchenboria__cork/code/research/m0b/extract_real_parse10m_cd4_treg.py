"""Extract real zero-shot human donor PBS Treg & CD4 Memory single-cell pseudobulks from slaf-project/Parse-10M.

Technical Report §M.2.3 guarantees the entire CD4+ T-cell compartment (CD4 Naive, CD4 Memory, Treg)
was 100% held out from CellGemma supervised fine-tuning (zero-shot Unseen Cell Type holdout).
"""
from __future__ import annotations

import json
import math
import pathlib
import re
import shutil
import ssl
import urllib.request

from lance.file import LanceFileReader

REPO_ROOT = pathlib.Path(__file__).resolve().parents[2]
HF_DATASET_BASE = "https://huggingface.co/datasets/slaf-project/Parse-10M/resolve/main"
HF_API_BASE = "https://huggingface.co/api/datasets/slaf-project/Parse-10M/tree/main"


def _download(rel_path: str, dst: pathlib.Path) -> pathlib.Path:
    dst.parent.mkdir(parents=True, exist_ok=True)
    if not dst.is_file():
        url = f"{HF_DATASET_BASE}/{rel_path}"
        req = urllib.request.Request(url, headers={"User-Agent": "cork-research/0.2"})
        with urllib.request.urlopen(req, timeout=120) as resp:
            dst.write_bytes(resp.read())
    return dst


def _list_tree(subpath: str) -> list[dict]:
    out: list[dict] = []
    url: str | None = f"{HF_API_BASE}/{subpath}"
    while url:
        req = urllib.request.Request(url, headers={"User-Agent": "cork-research/0.2"})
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
    tmp = pathlib.Path("/tmp/cork_parse10m_cd4_stage")
    shutil.rmtree(tmp, ignore_errors=True)
    tmp.mkdir(parents=True, exist_ok=True)

    try:
        g_files = [x["path"] for x in _list_tree("genes.lance/data") if x["path"].endswith(".lance")]
        g_local = _download(g_files[0], tmp / "genes.lance")
        g_tbl = LanceFileReader(str(g_local)).read_all().to_table()
        g_cols = g_tbl.schema.names
        gid_col = "gene_integer_id" if "gene_integer_id" in g_cols else next(c for c in g_cols if "integer" in c.lower())
        gsym_col = "gene_id" if "gene_id" in g_cols else next(c for c in g_cols if c != gid_col and "gene" in c.lower())
        gene_int_to_sym = {
            int(i): str(s).strip().upper()
            for i, s in zip(g_tbl[gid_col].to_pylist(), g_tbl[gsym_col].to_pylist())
            if i is not None and s is not None
        }

        c_files_with_sizes = sorted(
            [x for x in _list_tree("cells.lance/data") if x["path"].endswith(".lance")],
            key=lambda item: int(item.get("size", 0)),
        )
        treg_groups: dict[tuple[str, str], list[tuple[int, int]]] = {}
        cd4m_groups: dict[tuple[str, str], list[tuple[int, int]]] = {}

        for ent in c_files_with_sizes:
            cf = ent["path"]
            c_local = _download(cf, tmp / pathlib.Path(cf).name)
            c_tbl = (
                LanceFileReader(str(c_local))
                .read_all()
                .to_table()
                .select(["cell_integer_id", "cell_start_index", "cytokine", "cell_type", "donor"])
            )
            for cid, cstart, cy, ct, dn in zip(
                c_tbl["cell_integer_id"].to_pylist(),
                c_tbl["cell_start_index"].to_pylist(),
                c_tbl["cytokine"].to_pylist(),
                c_tbl["cell_type"].to_pylist(),
                c_tbl["donor"].to_pylist(),
            ):
                if cy is not None and ct is not None and dn is not None:
                    if str(cy).strip().upper() == "PBS":
                        ct_s = str(ct).strip()
                        dn_s = str(dn).strip()
                        if "TREG" in ct_s.upper():
                            treg_groups.setdefault((dn_s, ct_s), []).append((int(cid), int(cstart)))
                        elif "CD4" in ct_s.upper() and "MEM" in ct_s.upper():
                            cd4m_groups.setdefault((dn_s, ct_s), []).append((int(cid), int(cstart)))
            c_local.unlink(missing_ok=True)
            best_treg = max((len(v) for v in treg_groups.values()), default=0)
            best_cd4m = max((len(v) for v in cd4m_groups.values()), default=0)
            print(f"Scanned {pathlib.Path(cf).name}: best PBS Treg={best_treg}, best PBS CD4 Mem={best_cd4m}", flush=True)
            if best_treg >= 80:
                break
            if best_treg >= 40 and ent != c_files_with_sizes[0]:
                break

        # Prefer Treg if >= 24 cells, otherwise CD4 Memory
        if treg_groups and max(len(v) for v in treg_groups.values()) >= 24:
            best_key, best_cells = max(treg_groups.items(), key=lambda kv: len(kv[1]))
        elif cd4m_groups:
            best_key, best_cells = max(cd4m_groups.items(), key=lambda kv: len(kv[1]))
        else:
            raise RuntimeError("No PBS Treg or CD4 Memory cells found in cells.lance")

        best_cells.sort(key=lambda pair: pair[0])
        target_k = min(48, len(best_cells))
        best_win_idx = min(
            range(len(best_cells) - target_k + 1),
            key=lambda i: best_cells[i + target_k - 1][0] - best_cells[i][0],
        )
        selected_pairs = best_cells[best_win_idx : best_win_idx + target_k]
        wanted_cids = {cid for cid, _ in selected_pairs}
        sorted_wanted = sorted(wanted_cids)
        min_cid, max_cid = sorted_wanted[0], sorted_wanted[-1]
        print(
            f"Chosen zero-shot CD4/Treg cohort {best_key}: {len(selected_pairs)} PBS cells "
            f"({min_cid}..{max_cid}, span={max_cid - min_cid})",
            flush=True,
        )

        valid_expr_map = {
            pathlib.Path(x["path"]).name: x["path"]
            for x in _list_tree("expression.lance/data")
            if x["path"].endswith(".lance")
        }
        ver_entries = sorted(x["path"] for x in _list_tree("expression.lance/_versions") if x["path"].endswith(".manifest"))
        manifest_bytes = _download(ver_entries[0], tmp / "latest_expr.manifest").read_bytes()
        ordered_shards: list[str] = []
        seen_sh: set[str] = set()
        for m in re.finditer(rb"([0-9a-f]{50}\.lance)", manifest_bytes):
            sname = m.group(1).decode("ascii")
            if sname in valid_expr_map and sname not in seen_sh:
                seen_sh.add(sname)
                ordered_shards.append(valid_expr_map[sname])

        bounds_cache: dict[int, tuple[int, int]] = {}

        def _download_and_bounds(idx: int) -> tuple[int, int, pathlib.Path]:
            p = _download(ordered_shards[idx], tmp / f"eshard_{idx}.lance")
            rdr = LanceFileReader(str(p))
            n_r = rdr.metadata().num_rows
            first_cid = int(rdr.read_range(0, 1).to_table()["cell_integer_id"][0].as_py())
            last_cid = int(rdr.read_range(n_r - 1, 1).to_table()["cell_integer_id"][0].as_py())
            bounds_cache[idx] = (first_cid, last_cid)
            print(f"  Probed shard[{idx}]: cell_integer_id={first_cid}..{last_cid}", flush=True)
            return first_cid, last_cid, p

        # Binary search for the first shard with last_cid >= min_cid
        lo, hi = 0, len(ordered_shards) - 1
        start_shard = 0
        while lo <= hi:
            mid = (lo + hi) // 2
            if mid in bounds_cache:
                f_c, l_c = bounds_cache[mid]
            else:
                f_c, l_c, p_tmp = _download_and_bounds(mid)
                # Keep on disk only if it overlaps wanted_cids; otherwise free disk immediately
                if not any(f_c <= c <= l_c for c in sorted_wanted):
                    p_tmp.unlink(missing_ok=True)
            if l_c < min_cid:
                lo = mid + 1
            else:
                start_shard = mid
                hi = mid - 1

        matched_cids_found: set[int] = set()
        raw_sums: dict[str, float] = {}
        tot_umi = 0.0

        for s_idx in range(start_shard, len(ordered_shards)):
            f_c, l_c, spath = _download_and_bounds(s_idx)
            if f_c > max_cid:
                spath.unlink(missing_ok=True)
                break
            if any(f_c <= c <= l_c for c in sorted_wanted):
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
            spath.unlink(missing_ok=True)
            if len(matched_cids_found) >= len(wanted_cids):
                break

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
        g_idx = {g: i for i, g in enumerate(parse_genes)}
        treg_markers = {m: aligned_expr[g_idx[m]] for m in ("FOXP3", "IL2RA", "CTLA4", "TIGIT", "IKZF2", "CD4", "IL7R", "TCF7") if m in g_idx}
        print(f"SUCCESS: {donor_name} | {ctype_name} | n_cells={len(matched_cids)} | total_umi={tot_umi} | pos_genes={n_pos}", flush=True)
        print("Zero-shot CD4/Treg lineage markers:", treg_markers, flush=True)

        out_record = {
            "dataset_source": "huggingface.co/datasets/slaf-project/Parse-10M",
            "zero_shot_holdout": True,
            "zero_shot_basis": "CellGemma Technical Report §M.2.3: entire CD4+ T-cell compartment (CD4 Naive, CD4 Memory, Treg) withheld from SFT",
            "cell_identifier": f"parse10m_{donor_name}_{ctype_name.replace(' ', '_')}_PBS_n{len(matched_cids)}",
            "donor": donor_name,
            "cell_type": ctype_name,
            "condition": "PBS",
            "aggregated_single_cell_count": len(matched_cids),
            "selected_cell_integer_ids": matched_cids,
            "total_raw_umi": tot_umi,
            "target_library_depth_table_m4": target_depth,
            "positive_gene_count": n_pos,
            "lineage_markers_log1p": treg_markers,
            "top15_genes": [{"gene": g, "log1p_expr": v} for g, v in top15],
            "genes": parse_genes,
            "expression": aligned_expr,
        }
        out_file = REPO_ROOT / "research/m0b/real_parse_cd4_treg_controls.json"
        out_file.write_text(json.dumps(out_record), encoding="utf-8")
        print(f"Saved {out_file} ({out_file.stat().st_size / 1e6:.2f} MB)", flush=True)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    main()
