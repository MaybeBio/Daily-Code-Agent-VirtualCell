import numpy as np
from novae_lab.synthetic import generate, SyntheticConfig
from novae_lab.graph import mean_operator
from novae_lab.metrics import clustering_metrics


def test_graph_does_not_cross_slides_and_reproducible_counts():
    cfg = SyntheticConfig(side=8, n_genes=64, rare_fraction=.05)
    a, b = generate(cfg), generate(cfg)
    assert np.array_equal(a["counts"], b["counts"])
    u, v = a["edge_index"]
    assert np.all(a["slide"][u] == a["slide"][v])
    assert np.max(np.linalg.norm(a["xy"][u]-a["xy"][v],axis=1)) <= cfg.edge_radius + 1e-5
    assert set(zip(u,v)) == set(zip(v,u))
    assert np.allclose(mean_operator(len(a["X"]),a["edge_index"]).sum(1),1)


def test_metric_oracle_has_permutation_invariance_and_no_fake_rare():
    a = generate(SyntheticConfig(side=8,n_genes=64))
    mapping=np.array([8,2,9,4])
    out=clustering_metrics(a["y"],mapping[a["y"]],a["slide"],a["edge_index"],boundary=a["boundary"])
    assert out["ari"] == 1.
    assert out["rare_f1_oracle_mapping"] == 1.
    assert out["absent_slide_false_positive_rate"] == 0.
    assert out["shared_domain_conditional_jsd"] < 1e-10

