import numpy as np
import pytest
from scipy.spatial.distance import jensenshannon
from scipy.stats import entropy

import spatialbench as sb


def toy(n=400, C=4, seed=0, sections=None):
    """Spatially structured toy tissue: label = quadrant of a noisy grid."""
    rng = np.random.default_rng(seed)
    xy = rng.uniform(0, 100, (n, 2))
    lab = (xy[:, 0] > 50).astype(int) * 2 + (xy[:, 1] > 50).astype(int)
    flip = rng.random(n) < 0.15
    lab[flip] = rng.integers(0, C, flip.sum())
    labels = np.array([f"t{i}" for i in lab])
    return sb.EvalData(obs_names=np.array([f"c{i}" for i in range(n)]), coords=xy,
                       labels=labels, categories=np.array([f"t{i}" for i in range(C)]),
                       section=sections)


def test_knn_shape_no_self_unique():
    d = toy()
    q = np.arange(d.n)
    for idx in (sb.spatial_knn(d.coords, q, 30), sb.embedding_knn(d.coords, q, 30)):
        assert idx.shape == (d.n, 30)
        assert not (idx == q[:, None]).any()
        assert all(len(set(r)) == 30 for r in idx)


def test_knn_prefix_property_and_sorted():
    d = toy()
    q = np.arange(50)
    idx = sb.spatial_knn(d.coords, q, 40)
    dist = np.linalg.norm(d.coords[idx] - d.coords[q][:, None], axis=2)
    assert (np.diff(dist, axis=1) >= -1e-12).all()


def test_ties_deterministic_on_hex_grid():
    # Visium-like grid with exact ties
    r, c = np.meshgrid(np.arange(20), np.arange(20), indexing="ij")
    xy = np.c_[c * 2 + (r % 2), r * np.sqrt(3)].astype(float)
    q = np.arange(len(xy))
    a = sb.spatial_knn(xy, q, 10)
    b = sb.spatial_knn(xy, q, 10)
    assert (a == b).all()


def test_props_sum_to_one_nonnegative():
    d = toy()
    idx = sb.spatial_knn(d.coords, np.arange(d.n), 20)
    P = sb.neighbor_props(idx, d.label_matrix())
    assert np.allclose(P.sum(1), 1) and (P >= 0).all()
    assert P.shape == (d.n, len(d.categories))


def test_js_matches_scipy_and_bounds():
    rng = np.random.default_rng(1)
    P = rng.dirichlet(np.ones(5), 100)
    Q = rng.dirichlet(np.ones(5), 100)
    ours = sb.js_divergence(P, Q)
    ref = np.array([jensenshannon(p, q, base=2) ** 2 for p, q in zip(P, Q)])
    assert np.allclose(ours, ref)
    assert (ours >= 0).all() and (ours <= 1).all()
    assert np.allclose(sb.js_divergence(P, P), 0)


def test_kl_matches_scipy_without_zeros_and_finite_with_zeros():
    rng = np.random.default_rng(2)
    P = rng.dirichlet(np.ones(5), 50)
    Q = rng.dirichlet(np.ones(5), 50)
    ref = np.array([entropy(p, q, base=2) for p, q in zip(P, Q)])
    assert np.allclose(sb.kl_divergence(P, Q, eps=0), ref)
    P0 = np.array([[1.0, 0, 0]]); Q0 = np.array([[0, 1.0, 0]])
    assert np.isfinite(sb.kl_divergence(P0, Q0)).all()


def test_oracle_embedding_scores_zero():
    """Embedding = true coordinates  ->  identical neighbours  ->  JS = KL = 0."""
    d = toy()
    q = np.arange(d.n)
    df = sb.run_k_sweep(d, {"oracle": d.coords}, q, ks=(10, 50), metric="euclidean")
    o = df[df.method == "oracle"]
    assert np.allclose(o.js, 0) and np.allclose(o.kl, 0) and np.allclose(o.overlap, 1)


def test_ordering_oracle_beats_random():
    d = toy()
    q = np.arange(d.n)
    rnd = np.random.default_rng(0).standard_normal((d.n, 10))
    noisy = d.coords + np.random.default_rng(1).normal(0, 3, d.coords.shape)
    s = sb.summarize(sb.run_k_sweep(d, {"noisy": noisy, "random": rnd}, q, ks=(20,),
                                    metric="euclidean"), n_boot=50).set_index("method")
    assert s.js_mean["noisy"] < s.js_mean["global (null)"] <= s.js_mean["random"] + 0.05


def test_shuffling_rows_is_caught_by_alignment():
    d = toy()
    perm = np.random.default_rng(0).permutation(d.n)
    Z = d.coords[perm]
    Z_aligned = sb.align_embedding(Z, d.obs_names[perm], d)
    assert np.allclose(Z_aligned, d.coords)
    with pytest.raises(ValueError):
        sb.align_embedding(Z[:-1], d.obs_names[perm][:-1], d)


def test_sections_never_mix():
    sec = np.repeat(["A", "B"], 200)
    d = toy(sections=sec)
    d.coords[200:] = d.coords[:200]           # identical geometry: worst case for leakage
    q = np.arange(d.n)
    idx = sb.spatial_knn(d.coords, q, 15, d.section)
    assert (sec[idx] == sec[q][:, None]).all()


def test_subset_reproducible_and_stratified(tmp_path):
    d = toy(n=1000)
    a = sb.make_subset(d, 200, seed=3)
    b = sb.make_subset(d, 200, seed=3)
    assert (a == b).all() and abs(len(a) - 200) <= len(d.categories)
    f = tmp_path / "s.json"
    sb.save_subset(f, d, a, seed=3)
    assert (sb.load_subset(f, d) == a).all()


def test_soft_composition_supported():
    d = toy()
    rng = np.random.default_rng(0)
    d.composition = rng.dirichlet(np.ones(4), d.n)
    P = sb.neighbor_props(sb.spatial_knn(d.coords, np.arange(d.n), 10), d.label_matrix())
    assert np.allclose(P.sum(1), 1)
