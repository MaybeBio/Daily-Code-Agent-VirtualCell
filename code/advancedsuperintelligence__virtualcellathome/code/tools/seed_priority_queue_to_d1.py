"""Load manifests/priority_queue_v1.json (20 runnable A549/K562 tasks) into remote D1 via INSERT OR IGNORE."""
import json
from datetime import datetime, timezone
from pathlib import Path


def sql_str(s: str) -> str:
    return "'" + s.replace("'", "''") + "'"


def main():
    manifest = json.loads(
        Path(__file__).resolve().parent.parent / "manifests/priority_queue_v1.json".read_text(encoding="utf-8")
    )
    now = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    stmts = []
    for t in manifest["tasks"]:
        p_json = json.dumps(t["perturbation"], separators=(",", ":"))
        ptype = "combo" if t["perturbation_type"] == "dual_crispr" else t["perturbation_type"]
        stmts.append(
            f"INSERT OR IGNORE INTO tasks "
            f"(id, campaign_id, status, dataset, cell_context, perturbation_type, perturbation_json, "
            f"prompt_sha256, created_at, updated_at) VALUES ("
            f"{sql_str(t['id'])}, {sql_str(t['campaign_id'])}, 'queued', {sql_str(t['dataset'])}, "
            f"{sql_str(t['cell_context'])}, {sql_str(ptype)}, {sql_str(p_json)}, "
            f"{sql_str(t['prompt_sha256'])}, {sql_str(now)}, {sql_str(now)});"
        )
    out = Path(__file__).resolve().parent.parent / "worker/tmp_seed_queue.sql"
    out.write_text("\n".join(stmts) + "\n", encoding="utf-8")
    print(f"Wrote {len(stmts)} INSERT OR IGNORE statements -> {out}")


if __name__ == "__main__":
    main()
