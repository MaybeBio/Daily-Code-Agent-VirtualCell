"""Unit and integration smoke tests for Page 10 (Statistical Significance)
and Page 11 (Representation Space Similarity).
"""

from __future__ import annotations

import json
import math
import sys
import tempfile
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.stats import binomtest, chi2
from statsmodels.stats.multitest import multipletests

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "work"))
sys.path.insert(0, str(ROOT / "webapp"))

import rep_similarity as rs
import stat_significance as ss


def test_mcnemar_exact_and_chi2():
    # 1. Identical predictions -> p = 1.0
    a = np.array([True, False, True, True, False])
    r0 = ss.mcnemar_pair(a, a)
    assert r0["b"] == 0 and r0["c"] == 0 and r0["p_raw"] == 1.0

    # 2. Small discordant count (b=12, c=2, n_disc=14 < 25) -> exact binomial
    corr_a = np.array([True] * 12 + [False] * 2 + [True] * 20)
    corr_b = np.array([False] * 12 + [True] * 2 + [True] * 20)
    r_small = ss.mcnemar_pair(corr_a, corr_b)
    expected_p = float(binomtest(2, 14, 0.5, alternative="two-sided").pvalue)
    assert r_small["test"] == "exact_binomial"
    assert r_small["b"] == 12 and r_small["c"] == 2
    assert abs(r_small["p_raw"] - expected_p) < 1e-12

    # 3. Large discordant count (b=40, c=10, n_disc=50 >= 25) -> continuity-corrected chi2
    corr_a2 = np.array([True] * 40 + [False] * 10 + [True] * 50)
    corr_b2 = np.array([False] * 40 + [True] * 10 + [True] * 50)
    r_big = ss.mcnemar_pair(corr_a2, corr_b2)
    expected_stat = ((abs(40 - 10) - 1.0) ** 2) / 50.0
    expected_p2 = float(chi2.sf(expected_stat, df=1))
    assert r_big["test"] == "chi2_cc"
    assert abs(r_big["stat"] - expected_stat) < 1e-12
    assert abs(r_big["p_raw"] - expected_p2) < 1e-12

    # 4. Holm-Bonferroni & BH-FDR match statsmodels
    raw = [0.001, 0.04, 0.03, 0.25, 0.008, 0.8]
    for method in ("holm", "fdr_bh"):
        ours = ss.adjust_pvalues(raw, method=method)
        ref = multipletests(raw, method=method)[1].tolist()
        assert np.allclose(ours, ref, atol=1e-12), f"{method} mismatch: {ours} vs {ref}"

    # 5. Built-in Kang matrix symmetry & sign checks
    res = ss.mcnemar_from_builtin("kang", classifier="LogReg", correction="holm", use_cache=False)
    k = len(res["methods"])
    assert k >= 10
    for i in range(k):
        assert res["p_adj_matrix"][i][i] == 1.0
        for j in range(k):
            assert abs(res["p_adj_matrix"][i][j] - res["p_adj_matrix"][j][i]) < 1e-12
            assert res["b_matrix"][i][j] == res["c_matrix"][j][i]
            assert abs(res["acc_diff_matrix"][i][j] + res["acc_diff_matrix"][j][i]) < 1e-9

    # 6. Custom webapp pred_map_json OOF npz round-trip
    with tempfile.TemporaryDirectory() as td:
        p = Path(td) / "oof_preds_test.npz"
        y = np.array(["A"] * 30 + ["B"] * 30)
        p1 = y.copy()
        p2 = y.copy()
        p2[:15] = "B"
        np.savez_compressed(
            p,
            labels=y,
            classes=np.array(["A", "B"]),
            pred__2=p1,
            pred__3=p2,
            pred_map_json=np.array([json.dumps({"M1": {"LogReg": "pred__2"}, "M2": {"LogReg": "pred__3"}})]),
        )
        lbl, preds_map, clfs = ss.load_oof_preds_from_npz(p, "LogReg")
        assert clfs == ["LogReg"]
        m_custom = ss.compute_mcnemar_matrix(lbl, preds_map, correction="holm")
        assert m_custom["p_adj_matrix"][0][1] < 0.001
    print("  [PASS] test_mcnemar_exact_and_chi2")


def test_friedman_nemenyi_and_cd():
    # Exact Demšar q_alpha checks
    assert abs(ss.nemenyi_q_alpha(6, 0.05) - 2.849705) < 1e-4
    assert abs(ss.nemenyi_q_alpha(12, 0.05) - 3.268004) < 1e-4

    # Clique algorithm check
    ranks = [1.2, 2.0, 2.8, 5.5, 6.0]
    cliques = ss.find_cd_cliques(ranks, cd=2.0)
    assert cliques == [[0, 2], [3, 4]], f"Unexpected cliques: {cliques}"

    # All scopes x metrics
    for scope in ("6x6", "3xall"):
        for metric in ("macro_f1", "roc_auc", "overall_scib"):
            r = ss.compute_friedman_nemenyi(scope=scope, metric=metric, classifier="best", alpha=0.05, use_cache=False)
            k = r["k_models"]
            n = r["n_datasets"]
            expected_cd = ss.nemenyi_q_alpha(k, 0.05) * math.sqrt(k * (k + 1) / (6.0 * n))
            assert abs(r["nemenyi"]["cd"] - expected_cd) < 1e-3
            # Verify sorted ranks ascending and clique invariant
            mr = [m["mean_rank"] for m in r["models"]]
            assert mr == sorted(mr)
            for a, b in r["nemenyi"]["cliques"]:
                assert (mr[b] - mr[a]) < r["nemenyi"]["cd"] + 1e-3
            if scope == "3xall":
                assert r["note"] and "N=3" in r["note"]
    print("  [PASS] test_friedman_nemenyi_and_cd")


def test_cka_and_knn_similarity():
    rng = np.random.default_rng(123)
    x = rng.normal(size=(150, 40))
    # Random orthogonal matrix Q
    q, _ = np.linalg.qr(rng.normal(size=(40, 40)))
    x_rot = 7.3 * (x @ q) + rng.normal(size=(1, 40)) * 5.0
    y_indep = rng.normal(size=(150, 80))

    names, cka = rs.compute_linear_cka_matrix({"X": x, "X_rot_scaled": x_rot, "Y": y_indep})
    assert np.allclose(np.diag(cka), 1.0, atol=1e-12)
    assert np.allclose(cka, cka.T, atol=1e-12)
    assert abs(cka[0, 1] - 1.0) < 1e-10, f"Orthogonal+scale invariance failed: {cka[0, 1]}"
    assert 0.0 <= cka[0, 2] <= 1.0

    # Sparse high-dim (>4096 cols) exact match against dense path
    sp = sparse.random(120, 4500, density=0.05, format="csr", random_state=42, dtype=np.float64)
    dense_sp = sp.toarray()
    _, cka_sp = rs.compute_linear_cka_matrix({"S": sp, "D": dense_sp, "Y": x[:120]})
    assert abs(cka_sp[0, 1] - 1.0) < 1e-10, f"Sparse vs dense self-CKA mismatch: {cka_sp[0, 1]}"
    assert abs(cka_sp[0, 2] - cka_sp[1, 2]) < 1e-10, "Sparse vs dense cross-CKA mismatch"

    # k-NN Jaccard checks
    _, jacc = rs.compute_knn_jaccard_matrix({"X": x, "X_copy": x.copy(), "Y": y_indep}, k=15, metric="cosine")
    assert np.allclose(np.diag(jacc), 1.0, atol=1e-12)
    assert np.allclose(jacc, jacc.T, atol=1e-12)
    assert abs(jacc[0, 1] - 1.0) < 1e-12
    assert 0.0 <= jacc[0, 2] <= 1.0

    # Stratified subsampling check
    labels = np.array(["T"] * 500 + ["B"] * 300 + ["Rare"] * 5)
    idx1 = rs.stratified_subsample_indices(labels, len(labels), max_cells=100, seed=42)
    idx2 = rs.stratified_subsample_indices(labels, len(labels), max_cells=100, seed=42)
    assert len(idx1) == 100 and np.array_equal(idx1, idx2)
    assert set(np.unique(labels[idx1])) == {"T", "B", "Rare"}
    print("  [PASS] test_cka_and_knn_similarity")


def test_fastapi_endpoints():
    from fastapi.testclient import TestClient
    from backend.server import app

    client = TestClient(app)

    r_meta = client.get("/api/significance/meta")
    assert r_meta.status_code == 200, r_meta.text
    meta = r_meta.json()
    assert len(meta["builtin_datasets"]) == 6
    assert len(meta["scopes"]) == 3
    assert any(s["value"] == "6xall" for s in meta["scopes"])

    r_fr6 = client.get("/api/significance/friedman?scope=6x6&metric=macro_f1&classifier=best&alpha=0.05")
    assert r_fr6.status_code == 200, r_fr6.text
    d6 = r_fr6.json()
    assert d6["n_datasets"] == 6 and d6["k_models"] == 6

    r_fr3 = client.get("/api/significance/friedman?scope=3xall&metric=macro_f1&classifier=best&alpha=0.05")
    assert r_fr3.status_code == 200, r_fr3.text
    d3 = r_fr3.json()
    assert d3["n_datasets"] == 3 and d3["k_models"] == 12 and d3["note"]

    r_mc = client.get("/api/significance/mcnemar?source=builtin&dataset=kang&classifier=LogReg&correction=holm")
    assert r_mc.status_code == 200, r_mc.text
    mc = r_mc.json()
    assert len(mc["methods"]) == 14 and mc["n_cells"] == 2000

    # Verify static JS files are served cleanly
    for js_path in ("/js/app.js", "/js/tabs/significance.js", "/js/tabs/similarity.js", "/js/tabs/history.js"):
        r_js = client.get(js_path)
        assert r_js.status_code == 200, f"Failed serving {js_path}: {r_js.status_code}"
    print("  [PASS] test_fastapi_endpoints")


if __name__ == "__main__":
    print("Running unit & integration tests...")
    test_mcnemar_exact_and_chi2()
    test_friedman_nemenyi_and_cd()
    test_cka_and_knn_similarity()
    test_fastapi_endpoints()
    print("ALL TESTS PASSED!")
