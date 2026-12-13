"""
Client/Server Contract CI Test for VirtualCellAtHome Worker:
  1. Plural `blocks[]` and singular `block` lease normalization (`POST /api/blocks/lease`)
  2. `dose_um` -> `"<dose> uM"` normalization
  3. Durable `LocalOutbox` enqueue, deduplication, replay, and `mark_sent`
  4. Deterministic `make_attempt_id` idempotency keys
"""
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "client"))
import virtualcell_worker as vw  # noqa: E402


def main() -> None:
    # 1. Plural blocks[] response (without top-level singular `block`)
    plural_resp = {
        "ok": True,
        "lease_id": "blklease_ci_01",
        "catalog_sha256": "deadbeef12345678",
        "blocks": [
            {
                "block_id": "logit-ACH-000681-b001",
                "cell_name": "A549",
                "drugs": [{"drug_name": "Metformin", "smiles": "CN(C)C(=N)NC(=N)N", "dose_um": 0.5, "pubchem_cid": 4091}],
            },
            {
                "block_id": "logit-ACH-000551-b001",
                "cell_name": "K562",
                "drugs": [{"drug_name": "Baclofen", "smiles": "NCC(CC(=O)O)C1=CC=C(Cl)C=C1", "dose_um": 5.0, "pubchem_cid": 2284}],
            },
        ],
    }
    parsed = vw._extract_all_leased_blocks(plural_resp)
    assert len(parsed) == 2, f"Expected 2 leased blocks, got {len(parsed)}"
    assert parsed[0][1] == "logit-ACH-000681-b001" and parsed[0][3] == "A549" and len(parsed[0][4]) == 1
    assert parsed[1][1] == "logit-ACH-000551-b001" and parsed[1][3] == "K562" and len(parsed[1][4]) == 1

    # 2. dose_um normalization
    norm = vw._normalize_drug_task(parsed[1][4][0], "tahoe", "K562")
    assert norm["drug"] == "Baclofen" and norm["dose"] == "5.0 uM", f"Unexpected normalized task: {norm}"

    # 3. Deterministic attempt_id + durable LocalOutbox lifecycle
    att1 = vw.make_attempt_id("gpu-scout", "task-1", "H4sIAAAA")
    att2 = vw.make_attempt_id("gpu-scout", "task-1", "H4sIAAAA")
    att3 = vw.make_attempt_id("gpu-scout", "task-2", "H4sIAAAA")
    assert att1 == att2 and att1 != att3 and att1.startswith("att_")

    with tempfile.TemporaryDirectory() as tmpdir:
        outbox = vw.LocalOutbox(Path(tmpdir) / "outbox.jsonl")
        outbox.enqueue({"attempt_id": att1, "task_id": "task-1", "stage1_b64": "H4sIAAAA"})
        outbox.enqueue({"attempt_id": att1, "task_id": "task-1", "stage1_b64": "H4sIAAAA"})  # dedup
        outbox.enqueue({"attempt_id": att3, "task_id": "task-2", "stage1_b64": "H4sIAAAA"})
        assert len(outbox.pending()) == 2
        outbox.mark_sent({att1})
        rem = outbox.pending()
        assert len(rem) == 1 and rem[0]["attempt_id"] == att3
        outbox.mark_sent({att3})
        assert len(outbox.pending()) == 0

    # 4. Per-line PDAC baseline fail-closed verification on GPU worker
    assets = vw.DatasetAssetCache("google/cellgemma-e4b")
    try:
        assets.build_task_turn({"id": "bad-ctx", "dataset": "tahoe", "cell_context": "PANC-1", "perturbation": {"drug": "Furosemide", "smiles": "C1=COC(=C1)CNC2=CC(=C(C=C2C(=O)O)S(=O)(=O)N)Cl", "dose": "0.5 uM"}})
        raise AssertionError("Worker must fail closed when non-default cell_context lacks baseline_asset")
    except ValueError as exc:
        assert "Refusing to fall back" in str(exc)

    try:
        assets.load_verified_per_line_baseline(
            dataset="tahoe",
            baseline_asset="/assets/data/tahoe_baseline_ach-000164.json",
            expected_baseline_id="tahoe-plate5-dmso-ach-000164-v1",
            expected_sha256="deadbeef00000000",
        )
        raise AssertionError("Worker must fail closed on baseline SHA-256 mismatch")
    except ValueError as exc:
        assert "SHA-256 mismatch" in str(exc)

    # Distinct per-line baselines produce distinct prompts
    turn_p1, _, _ = assets.build_task_turn({
        "id": "t-p1", "dataset": "tahoe", "cell_context": "PANC-1",
        "baseline_id": "tahoe-plate5-dmso-ach-000164-v1",
        "baseline_sha256": "4adfe3017b1fe6545801904eaefabd061ea739cfedb8602193921f8a292040a0",
        "baseline_asset": "/assets/data/tahoe_baseline_ach-000164.json",
        "perturbation": {"drug": "Furosemide", "smiles": "C1=COC(=C1)CNC2=CC(=C(C=C2C(=O)O)S(=O)(=O)N)Cl", "dose": "0.5 uM"},
    })
    turn_m2, _, _ = assets.build_task_turn({
        "id": "t-m2", "dataset": "tahoe", "cell_context": "MIA PaCa-2",
        "baseline_id": "tahoe-plate5-dmso-ach-000601-v1",
        "baseline_sha256": "85e4642c82f1b2b35bdec866a97a26dc512914d7cffc731050984840938d9350",
        "baseline_asset": "/assets/data/tahoe_baseline_ach-000601.json",
        "perturbation": {"drug": "Furosemide", "smiles": "C1=COC(=C1)CNC2=CC(=C(C=C2C(=O)O)S(=O)(=O)N)Cl", "dose": "0.5 uM"},
    })
    assert turn_p1 != turn_m2, "PANC-1 and MIA PaCa-2 prompts must differ (distinct per-line expression baselines)"

    print("[PASS] Client/Server Block Contract, LocalOutbox Idempotency & Fail-Closed Per-Line PDAC Baselines")


if __name__ == "__main__":
    main()
