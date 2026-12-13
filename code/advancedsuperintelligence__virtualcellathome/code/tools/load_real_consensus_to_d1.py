"""Load real RTX 4090 CellGemma 3x T=0.7 consensus outputs into remote D1."""
import hashlib
import json
import subprocess
from datetime import datetime, timezone
from pathlib import Path

META = {
    "k562-myc-crispri": {
        "campaign_id": "dual-crispr-k562",
        "dataset": "k562",
        "cell_context": "K562",
        "perturbation_type": "crispr",
        "perturbation": {
            "label": "MYC CRISPRi Knockdown (Real RTX 4090 3x T=0.7)",
            "genes": ["MYC"],
            "class": "Transcription factor / oncogene knockdown",
            "source": "rtx4090-local-calibration",
        },
    },
    "tahoe-panobinostat-a549": {
        "campaign_id": "fda-repurposing-tahoe",
        "dataset": "tahoe",
        "cell_context": "A549",
        "perturbation_type": "drug",
        "perturbation": {
            "label": "Panobinostat (0.5 uM) (Real RTX 4090 3x T=0.7)",
            "drugs": ["Panobinostat"],
            "doses": ["0.5 uM"],
            "smiles": ["Cc1[nH]c2ccccc2c1CCNCc1ccc(/C=C/C(=O)NO)cc1"],
            "class": "Pan-HDAC inhibitor",
            "source": "rtx4090-local-calibration",
        },
    },
    "tahoe-panobinostat-trametinib-a549": {
        "campaign_id": "fda-repurposing-tahoe",
        "dataset": "tahoe",
        "cell_context": "A549",
        "perturbation_type": "combo",
        "perturbation": {
            "label": "Panobinostat (0.5 uM) + Trametinib (0.5 uM) (Real RTX 4090 3x T=0.7)",
            "drugs": ["Panobinostat", "Trametinib"],
            "doses": ["0.5 uM", "0.5 uM"],
            "smiles": [
                "Cc1[nH]c2ccccc2c1CCNCc1ccc(/C=C/C(=O)NO)cc1",
                "CC1=C2C(=C(N(C1=O)C)NC3=C(C=C(C=C3)I)F)C(=O)N(C(=O)N2C4=CC=CC(=C4)NC(=O)C)C5CC5",
            ],
            "class": "HDACi + MEK1/2i combination",
            "source": "rtx4090-local-calibration",
        },
    },
}


def sql_str(s: str) -> str:
    return "'" + s.replace("'", "''") + "'"


def main():
    src = Path(__file__).resolve().parent.parent / "tools/real_rtx4090_consensus.json"
    data = json.loads(src.read_text(encoding="utf-8"))
    now = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    stmts = []

    for item in data["items"]:
        tid = item["task_id"]
        m = META[tid]
        p_json = json.dumps(m["perturbation"], separators=(",", ":"))
        p_sha = hashlib.sha256(f"{m['dataset']}|{m['cell_context']}|{p_json}".encode()).hexdigest()[:16]
        top_up_json = json.dumps(item["top_up"])
        top_dn_json = json.dumps(item["top_down"])
        b64 = item["stage1_int16_gz_b64"]
        stmts.append(
            f"INSERT OR REPLACE INTO tasks "
            f"(id, campaign_id, status, dataset, cell_context, perturbation_type, perturbation_json, "
            f"prompt_sha256, r2_consensus_key, consensus_stage1_b64, mean_rbo, mean_pearson_r, "
            f"top_up_preview, top_down_preview, consensus_at, created_at, updated_at) VALUES ("
            f"{sql_str(tid)}, {sql_str(m['campaign_id'])}, 'consensus_3', {sql_str(m['dataset'])}, "
            f"{sql_str(m['cell_context'])}, {sql_str(m['perturbation_type'])}, {sql_str(p_json)}, "
            f"{sql_str(p_sha)}, {sql_str('consensus/' + m['dataset'] + '/' + tid + '.int16.gz')}, "
            f"{sql_str(b64)}, {item['mean_rbo']}, {item['mean_pearson_r']}, "
            f"{sql_str(top_up_json)}, {sql_str(top_dn_json)}, {sql_str(now)}, {sql_str(now)}, {sql_str(now)});"
        )

    n_items = len(data["items"])
    stmts.append(
        f"INSERT OR REPLACE INTO contributors "
        f"(handle, gpu_model, tasks_submitted, consensus_matches, points, medallion_tier, last_seen_at) VALUES ("
        f"'advancedsuperintelligence', 'NVIDIA GeForce RTX 4090 (24 GB)', {n_items * 3}, {n_items}, {n_items * 25}, 'Bronze', {sql_str(now)});"
    )

    sql_path = Path(__file__).resolve().parent.parent / "worker/tmp_load_real.sql"
    sql_path.write_text("\n".join(stmts) + "\n", encoding="utf-8")
    print(f"Wrote {len(stmts)} SQL statements for {n_items} real RTX 4090 items -> {sql_path}")


if __name__ == "__main__":
    main()
