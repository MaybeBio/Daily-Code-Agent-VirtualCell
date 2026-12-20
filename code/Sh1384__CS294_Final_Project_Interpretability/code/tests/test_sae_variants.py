"""Unit tests for the SAE architectures in scsteer.sae_variants (CPU, < 1 min):
    PYTHONPATH=src python -m pytest tests/test_sae_variants.py -q
A small planted-feature problem (the full-size version is scripts/16_sae_planted_validation.py): every
architecture must recover most planted directions at roughly the planted sparsity, and every class must
round-trip through Dictionary.state() / Dictionary.from_state() with identical codes.
"""
import numpy as np
import pytest
import torch

from scsteer.dictionaries import Dictionary
from scsteer.sae_variants import GatedSAE, JumpReLUSAE, ReLUSAE, ThresholdSAE, fit_sae_variant

D, G, P, N_LAT = 24, 32, 0.06, 64
# arch -> (class, sparsity coefficient, min fraction of planted directions recovered at cosine > 0.9, max L0)
# (thresholds sit below what this short run reaches: 1.00 / 0.94 / 0.91 / 1.00; JumpReLU reaches 1.00 with 2.5x the steps)
CASES = dict(l1=(ReLUSAE, 3.0, 0.9, 4.0), batchtopk=(ThresholdSAE, None, 0.7, 4.0),
             jumprelu=(JumpReLUSAE, 4.0, 0.75, 4.0), gated=(GatedSAE, 4.0, 0.9, 4.0))


def planted(n, seed, dirs=None):
    rng = np.random.default_rng(seed)
    if dirs is None:
        dirs = rng.standard_normal((G, D))
        dirs /= np.linalg.norm(dirs, axis=1, keepdims=True)
    S = (rng.random((n, G)) < P) * (0.5 + rng.exponential(1.0, (n, G)))
    return (S @ dirs + 0.05 * rng.standard_normal((n, D))).astype(np.float32), dirs.astype(np.float32)


@pytest.fixture(scope="module")
def data():
    torch.set_num_threads(1)
    X, dirs = planted(20000, 0)
    Xv, _ = planted(5000, 1, dirs)
    return X, Xv, dirs


@pytest.fixture(scope="module")
def fits(data):
    X, Xv, _ = data
    return {arch: fit_sae_variant(X, arch, n_latents=N_LAT, k=2, epochs=40, batch=128, lr=1e-3, seed=0, device="cpu",
                                  X_val=Xv, l1_coef=coef or 1.0, log=lambda *a: None)
            for arch, (_, coef, _, _) in CASES.items()}


@pytest.mark.parametrize("arch", list(CASES))
def test_planted_recovery(arch, fits, data):
    cls, _, min_rec, max_l0 = CASES[arch]
    d = fits[arch]
    assert type(d.sae) is cls
    rec = float(((data[2] @ d.directions.T).max(1) > 0.9).mean())
    print(arch, "recovered", rec, "fvu", d.meta["val_fvu"], "l0", d.meta["val_l0"], "alive", d.meta["val_alive_frac"])
    assert np.allclose(np.linalg.norm(d.directions, axis=1), 1, atol=1e-4)
    assert rec >= min_rec, (arch, rec)
    assert 0.5 < d.meta["val_l0"] <= max_l0, (arch, d.meta["val_l0"])
    assert d.meta["val_fvu"] < 0.45, (arch, d.meta["val_fvu"])


@pytest.mark.parametrize("arch", list(CASES))
def test_state_round_trip(arch, fits, data):
    d = fits[arch]
    st = d.state()
    assert st["sae_kind"] == CASES[arch][0].__name__ and set(st["sae_cfg"]) == {"d_in", "n_latents", "k"}
    d2 = Dictionary.from_state(st)
    assert type(d2.sae) is type(d.sae)
    for k, v in d.sae.state_dict().items():  # thresholds / gate parameters included
        assert torch.equal(v.cpu(), d2.sae.state_dict()[k]), k
    Xv = data[1][:500]
    z, z2 = d.encode(Xv), d2.encode(Xv)
    assert z.shape == (500, N_LAT) and (z >= 0).all() and np.array_equal(z, z2)


def test_learned_tensors_are_registered():
    jr, ga, th = JumpReLUSAE(8, 16, 2), GatedSAE(8, 16, 2), ThresholdSAE(8, 16, 2)
    assert "log_theta" in dict(jr.named_parameters())
    assert {"r_mag", "b_mag", "b_enc"} <= set(dict(ga.named_parameters()))
    assert "theta" in dict(th.named_buffers())


def test_gated_encode_is_final_gated_code():
    torch.manual_seed(0)
    ga = GatedSAE(8, 16, 2)
    with torch.no_grad():
        ga.b_enc.normal_()
        ga.b_mag.normal_()
        ga.r_mag.normal_(std=0.3)
    x = torch.randn(64, 8)
    pg, pm = ga.paths(x)
    z = ga.encode(x)
    assert torch.equal(z, torch.relu(pm) * (pg > 0))
    assert (z[pg <= 0] == 0).all() and not torch.equal(z, ga.pre(x))


def test_jumprelu_threshold_and_ste_gradients():
    torch.manual_seed(0)
    from scsteer.sae_variants import _JumpSTE, _StepSTE
    jr = JumpReLUSAE(8, 16, 2)
    x = torch.randn(256, 8)
    a = jr.preact(x)
    z = jr.encode(x)
    assert torch.equal(z, a * (a > jr.theta)) and (z[a <= jr.theta] == 0).all()
    eps = 0.5
    theta = jr.theta
    _JumpSTE.apply(a, theta, eps).sum().backward(retain_graph=True)
    kern = ((a - theta).abs() < eps / 2).float()
    assert torch.allclose(jr.log_theta.grad, (-(theta / eps) * kern).sum(0) * theta, atol=1e-5)  # chain rule through exp
    jr.log_theta.grad = None
    _StepSTE.apply(a, theta, eps).sum().backward()
    assert torch.allclose(jr.log_theta.grad, (-(1 / eps) * kern).sum(0) * theta, atol=1e-5)
