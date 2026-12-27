"""Unit tests for leak-free LOGO LoRA fine-tuning utilities."""

import sys
from pathlib import Path

import numpy as np
import torch
import torch.nn as nn

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "work"))

import run_finetuning as rf


def test_lora_init_and_zero_delta():
    lin = nn.Linear(32, 16)
    x = torch.randn(8, 32)
    with torch.no_grad():
        base_out = lin(x).clone()
    lora = rf.LoRALinear(lin, r=8, alpha=16, dropout=0.0)
    # Standard init: B is strictly zero, A is non-zero (Kaiming)
    assert torch.all(lora.lora_B == 0.0)
    assert torch.norm(lora.lora_A).item() > 0.0
    assert not lora.base.weight.requires_grad
    assert lora.lora_A.requires_grad and lora.lora_B.requires_grad
    with torch.no_grad():
        lora_out = lora(x)
    assert torch.allclose(base_out, lora_out, atol=1e-6), "Initial LoRA delta must be zero"
    print("  [PASS] test_lora_init_and_zero_delta")


def test_safe_stratified_split_rare_class():
    # Class 3 has only 1 sample in train_idx; must not crash!
    y = np.array([0] * 50 + [1] * 30 + [2] * 10 + [3] * 1 + [0] * 20)
    train_idx = np.arange(91)
    test_idx = np.arange(91, 111)
    tr, val = rf.safe_stratified_split(train_idx, y, val_frac=0.15, seed=42)
    assert len(set(tr) & set(val)) == 0
    assert len(set(tr) & set(test_idx)) == 0
    assert len(set(val) & set(test_idx)) == 0
    assert len(tr) + len(val) == len(train_idx)
    # Single-sample class 3 stays in inner_train
    assert 3 in y[tr]
    assert 0 in y[val] and 1 in y[val] and 2 in y[val]
    print("  [PASS] test_safe_stratified_split_rare_class")


def test_fastapi_finetuning_endpoints():
    sys.path.insert(0, str(ROOT))
    from fastapi.testclient import TestClient
    from webapp.backend.server import app

    c = TestClient(app)
    r0 = c.get("/api/finetuning/summary")
    assert r0.status_code == 200, r0.text
    d0 = r0.json()
    assert len(d0["rows"]) == 9, f"Expected 9 rows, got {len(d0['rows'])}"

    for ds in ("kang", "pancreas", "lung"):
        r = c.get(f"/api/finetuning/{ds}")
        assert r.status_code == 200, f"{ds}: {r.status_code}"
        body = r.json()
        assert set(body["models"].keys()) == {"geneformer_v1", "geneformer_v2", "cellplm"}
        assert body["scale_story"] is not None, f"missing scale_story on {ds}"
        for mk, rec in body["models"].items():
            assert "mcnemar_vs_best_zs" in rec["comparison"]
            assert len(rec["comparison"]["per_class"]) > 0
            assert "overall_scib" in rec["finetuned"]["scib"]
            assert rec["cost"]["peak_vram_mb"] > 0

    rjs = c.get("/js/tabs/finetuning.js")
    assert rjs.status_code == 200 and "renderFineTuning" in rjs.text
    print("  [PASS] test_fastapi_finetuning_endpoints (9/9 models, 3/3 tissues)")


if __name__ == "__main__":
    test_lora_init_and_zero_delta()
    test_safe_stratified_split_rare_class()
    test_fastapi_finetuning_endpoints()
    print("ALL FINETUNING UNIT & API TESTS PASSED!")
