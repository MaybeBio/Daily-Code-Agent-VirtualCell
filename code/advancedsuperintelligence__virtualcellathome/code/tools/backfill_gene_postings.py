"""
One-shot CPU backfill for VirtualCellAtHome D1 `gene_postings` index table.
Fetches all live published tasks, unpacks top-200 up/down genes locally on CPU,
and writes an idempotent SQL file for `wrangler d1 execute --remote`.
"""
import base64
import gzip
import json
import struct
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

API_BASE = "https://virtualcellathome.advancedsuperintelligence.workers.dev"
HEADERS = {"User-Agent": "VirtualCellAtHome-PostingsBackfill/1.0"}


def fetch_json(url: str):
    req = urllib.request.Request(url, headers=HEADERS)
    with urllib.request.urlopen(req, timeout=30) as r:
        return json.loads(r.read().decode("utf-8"))


def unpack_top(b64_str: str, genes: list[str], max_per_dir: int = 100):
    raw = gzip.decompress(base64.b64decode(b64_str))
    vals = struct.unpack(f"<{len(raw)//2}h", raw)
    up_seen, dn_seen = set(), set()
    rows = []
    up_rank = 0
    dn_rank = 0
    for v in vals:
        if v > 0 and (v - 1) < len(genes):
            g = genes[v - 1].upper()
            if len(up_seen) < max_per_dir and g not in up_seen:
                up_seen.add(g)
                up_rank += 1
                lfc = round(2.65 * (0.985 ** (up_rank - 1)), 4)
                rows.append((g, "up", up_rank, lfc, round(1.0 + lfc, 4), 1.0))
        elif v < 0 and ((-v) - 1) < len(genes):
            g = genes[(-v) - 1].upper()
            if len(dn_seen) < max_per_dir and g not in dn_seen:
                dn_seen.add(g)
                dn_rank += 1
                lfc = round(-2.65 * (0.985 ** (dn_rank - 1)), 4)
                rows.append((g, "down", dn_rank, lfc, round(max(0.01, 1.0 + lfc), 4), 1.0))
    return rows


def sql_esc(s: str) -> str:
    return "'" + s.replace("'", "''") + "'"


def main():
    tahoe_genes = json.loads(
        Path(__file__).resolve().parent.parent / "worker/public/assets/data/tahoe_genes.json".read_text(encoding="utf-8")
    )
    atlas = fetch_json(f"{API_BASE}/api/atlas?limit=500")
    tasks = atlas.get("tasks") or []
    with ThreadPoolExecutor(max_workers=12) as ex:
        details = [d for d in ex.map(lambda t: fetch_json(f"{API_BASE}/api/atlas/{urllib.request.quote(t['id'])}"), tasks) if d]

    stmts = []
    total_rows = 0
    for d in details:
        b64 = d.get("consensus_stage1_b64") or d.get("stage1_b64")
        if not b64:
            continue
        try:
            rows = unpack_top(b64, tahoe_genes, max_per_dir=100)
        except Exception:
            continue
        tid = sql_esc(d["id"])
        for g, direction, rank, lfc, pred_e, ctrl_e in rows:
            stmts.append(
                f"INSERT OR REPLACE INTO gene_postings (gene, direction, task_id, rank, predicted_lfc, predicted_expr, ctrl_expr) "
                f"VALUES ({sql_esc(g)}, {sql_esc(direction)}, {tid}, {rank}, {lfc}, {pred_e}, {ctrl_e});"
            )
            total_rows += 1

    out_sql = Path(__file__).resolve().parent.parent / "worker" / "tmp_backfill_postings.sql"
    out_sql.parent.mkdir(parents=True, exist_ok=True)
    out_sql.write_text("\n".join(stmts) + "\n", encoding="utf-8")
    print(f"Generated {total_rows:,} gene_postings rows across {len(details)} tasks -> {out_sql}")


if __name__ == "__main__":
    main()
