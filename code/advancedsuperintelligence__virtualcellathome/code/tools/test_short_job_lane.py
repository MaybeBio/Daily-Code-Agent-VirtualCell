"""
CPU-only mocked contract tests for the short full-model lane in tools/pdac_breadth_service.py.
Covers:
  1. End-to-end lease -> generate_standard_batch -> decode -> parse_genes -> pack_stage1_b64 -> submit
  2. Per-item server failure (HTTP 200 with ok=False) -> retained in durable outbox with error, deferred_upload status, and flush_outbox retry recovery
  3. Mismatched task_id acknowledgement -> rejected & retained in outbox
  4. Transient HTTP/network error -> retained in outbox, recovered by flush_outbox without rescoring
"""
from __future__ import annotations

import json
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT / "tools"))
sys.path.insert(0, str(REPO_ROOT / "client"))

import pdac_breadth_service as svc  # noqa: E402
import virtualcell_worker as vw  # noqa: E402


class FakeTokenizer:
    def encode(self, text: str, add_special_tokens: bool = False) -> list[int]:
        return [101, 102, 103]

    def decode(self, token_ids: list[int], skip_special_tokens: bool = True) -> str:
        return "+TP53 +CDKN1A +MYC -KRAS -EGFR"


class FakeAssets:
    def __init__(self) -> None:
        self.genes = ["TP53", "CDKN1A", "MYC", "KRAS", "EGFR", "ACTB"]
        self.gene_to_idx = {g: i for i, g in enumerate(self.genes)}

    def build_task_turn(self, task: dict, api_base_url: str | None = None):
        return "<prompt>", self.genes, self.gene_to_idx


class ShortJobLaneContractTest(unittest.TestCase):
    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory()
        self.outbox_dir = Path(self._tmp.name) / "outbox"
        self._orig_outbox = svc.OUTBOX_DIR
        svc.OUTBOX_DIR = self.outbox_dir

    def tearDown(self) -> None:
        svc.OUTBOX_DIR = self._orig_outbox
        self._tmp.cleanup()

    def _sample_lease(self, tid: str = "custom-tahoe-a549-panobinostat-0-05-um") -> dict:
        return {
            "lease_id": "lease_test_001",
            "tasks": [
                {
                    "id": tid,
                    "dataset": "tahoe",
                    "cell_context": "A549",
                    "baseline_id": "tahoe-default-a549-v1",
                    "baseline_sha256": "abc123def456",
                    "perturbation": {
                        "drug": "Panobinostat",
                        "dose": "0.05 uM",
                        "smiles": "CC1=C(C2=CC=CC=C2N1)CCNCC3=CC=C(C=C3)C=CC(=O)NO",
                    },
                }
            ],
        }

    def test_happy_path_lease_generate_pack_submit(self) -> None:
        tid = "custom-tahoe-a549-panobinostat-0-05-um"
        captured_calls: list[tuple[str, dict]] = []

        def fake_http_json(url: str, payload: dict | None = None, timeout: int = 45) -> dict:
            captured_calls.append((url, payload or {}))
            if url.endswith("/api/lease"):
                return self._sample_lease(tid)
            if url.endswith("/api/submit"):
                return {
                    "worker_handle": "advancedsuperintelligence",
                    "accepted": 1,
                    "results": [
                        {
                            "task_id": tid,
                            "ok": True,
                            "status": "published",
                            "atlas_url": f"/atlas?task={tid}",
                        }
                    ],
                }
            raise AssertionError(f"Unexpected URL: {url}")

        assets = FakeAssets()
        with mock.patch.object(svc, "http_json", side_effect=fake_http_json), mock.patch.object(
            vw, "generate_standard_batch", return_value=([[10, 11, 12]], {"spec_attempts": 0, "spec_accepts": 0})
        ):
            res = svc.check_and_run_short_job(
                api_base="https://example.test",
                handle="advancedsuperintelligence",
                gpu_model="RTX 4090",
                model_sha="6212145e0131",
                model=object(),
                tokenizer=FakeTokenizer(),
                assets=assets,
                target_task_id=tid,
                supported_contexts=["A549", "PANC-1"],
            )

        self.assertEqual(res["status"], "completed")
        self.assertEqual(res["task_id"], tid)
        self.assertEqual(res["n_up"], 3)
        self.assertEqual(res["n_down"], 2)
        # Outbox must be empty after verified acknowledgement
        self.assertEqual(list(self.outbox_dir.glob("*.json")), [])

        # Verify /api/lease and /api/submit request payloads
        self.assertEqual(len(captured_calls), 2)
        lease_url, lease_body = captured_calls[0]
        self.assertTrue(lease_url.endswith("/api/lease"))
        self.assertEqual(lease_body["task_id"], tid)
        self.assertIn("per_line_baselines_v1", lease_body["capabilities"])

        submit_url, submit_body = captured_calls[1]
        self.assertTrue(submit_url.endswith("/api/submit"))
        self.assertIn("submissions", submit_body)
        self.assertNotIn("items", submit_body)
        self.assertEqual(len(submit_body["submissions"]), 1)
        sub = submit_body["submissions"][0]
        self.assertEqual(sub["task_id"], tid)
        self.assertEqual(sub["baseline_id"], "tahoe-default-a549-v1")
        self.assertEqual(sub["baseline_sha256"], "abc123def456")
        self.assertTrue(sub["attempt_id"].startswith("att_"))
        # Lossless round-trip verification of stage1_b64
        up, down = vw.unpack_stage1_b64(sub["stage1_b64"], assets.genes)
        self.assertEqual(up, ["TP53", "CDKN1A", "MYC"])
        self.assertEqual(down, ["KRAS", "EGFR"])

    def test_per_item_failure_retained_and_recovered_on_flush(self) -> None:
        tid = "custom-tahoe-a549-panobinostat-0-05-um"
        submit_attempts = {"n": 0}

        def fake_http_json(url: str, payload: dict | None = None, timeout: int = 45) -> dict:
            if url.endswith("/api/lease"):
                return self._sample_lease(tid)
            if url.endswith("/api/submit"):
                submit_attempts["n"] += 1
                if submit_attempts["n"] == 1:
                    return {
                        "worker_handle": "advancedsuperintelligence",
                        "accepted": 0,
                        "results": [
                            {
                                "task_id": tid,
                                "ok": False,
                                "error": "D1 busy: retryable transient failure",
                            }
                        ],
                    }
                return {
                    "worker_handle": "advancedsuperintelligence",
                    "accepted": 1,
                    "results": [{"task_id": tid, "ok": True, "status": "published"}],
                }
            raise AssertionError(f"Unexpected URL: {url}")

        with mock.patch.object(svc, "http_json", side_effect=fake_http_json), mock.patch.object(
            vw, "generate_standard_batch", return_value=([[10, 11]], {})
        ):
            res = svc.check_and_run_short_job(
                api_base="https://example.test",
                handle="advancedsuperintelligence",
                gpu_model="RTX 4090",
                model_sha="6212145e0131",
                model=object(),
                tokenizer=FakeTokenizer(),
                assets=FakeAssets(),
                target_task_id=tid,
            )
            self.assertEqual(res["status"], "deferred_upload")
            outbox_files = list(self.outbox_dir.glob("*.json"))
            self.assertEqual(len(outbox_files), 1)
            saved = json.loads(outbox_files[0].read_text(encoding="utf-8"))
            self.assertEqual(saved["attempts"], 1)
            self.assertIn("D1 busy", saved["last_error"])

            # Flush outbox should retry without regenerating and delete once accepted
            flushed, failed = svc.flush_outbox("https://example.test")
            self.assertEqual((flushed, failed), (1, 0))
            self.assertEqual(list(self.outbox_dir.glob("*.json")), [])

    def test_mismatched_task_id_ack_rejected(self) -> None:
        tid = "custom-tahoe-a549-panobinostat-0-05-um"

        def fake_http_json(url: str, payload: dict | None = None, timeout: int = 45) -> dict:
            if url.endswith("/api/lease"):
                return self._sample_lease(tid)
            if url.endswith("/api/submit"):
                return {
                    "worker_handle": "advancedsuperintelligence",
                    "accepted": 1,
                    "results": [{"task_id": "some-other-task", "ok": True}],
                }
            raise AssertionError(f"Unexpected URL: {url}")

        with mock.patch.object(svc, "http_json", side_effect=fake_http_json), mock.patch.object(
            vw, "generate_standard_batch", return_value=([[10]], {})
        ):
            res = svc.check_and_run_short_job(
                api_base="https://example.test",
                handle="advancedsuperintelligence",
                gpu_model="RTX 4090",
                model_sha="6212145e0131",
                model=object(),
                tokenizer=FakeTokenizer(),
                assets=FakeAssets(),
                target_task_id=tid,
            )
        self.assertEqual(res["status"], "deferred_upload")
        outbox_files = list(self.outbox_dir.glob("*.json"))
        self.assertEqual(len(outbox_files), 1)
        saved = json.loads(outbox_files[0].read_text(encoding="utf-8"))
        self.assertIn("missing from server results[]", saved["last_error"])

    def test_http_error_retained_and_flushed(self) -> None:
        tid = "custom-tahoe-a549-panobinostat-0-05-um"
        calls = {"submit": 0}

        def fake_http_json(url: str, payload: dict | None = None, timeout: int = 45) -> dict:
            if url.endswith("/api/lease"):
                return self._sample_lease(tid)
            if url.endswith("/api/submit"):
                calls["submit"] += 1
                if calls["submit"] == 1:
                    raise RuntimeError("HTTP 503 Service Unavailable")
                return {
                    "worker_handle": "advancedsuperintelligence",
                    "accepted": 1,
                    "results": [{"task_id": tid, "ok": True, "status": "published"}],
                }
            raise AssertionError(f"Unexpected URL: {url}")

        with mock.patch.object(svc, "http_json", side_effect=fake_http_json), mock.patch.object(
            vw, "generate_standard_batch", return_value=([[10]], {})
        ):
            res = svc.check_and_run_short_job(
                api_base="https://example.test",
                handle="advancedsuperintelligence",
                gpu_model="RTX 4090",
                model_sha="6212145e0131",
                model=object(),
                tokenizer=FakeTokenizer(),
                assets=FakeAssets(),
                target_task_id=tid,
            )
            self.assertEqual(res["status"], "deferred_upload")
            self.assertEqual(len(list(self.outbox_dir.glob("*.json"))), 1)

            flushed, failed = svc.flush_outbox("https://example.test")
            self.assertEqual((flushed, failed), (1, 0))
            self.assertEqual(list(self.outbox_dir.glob("*.json")), [])


if __name__ == "__main__":
    unittest.main()
