"""P1.1 — the bagged within-ensemble surrogate (A&D §5.1, D-2, K-3b).

The implementer's own unit tests. They pin P1.1's Verify line: K members fit on
the train fold only, `predict` returns finite mean + finite SD, the ensemble is
deterministic in `seed`, and -- the review's CRITICAL finding (K-3b) -- the
returned `log_papp_sd` is **strictly > 0** on a fixture whose train rows vary,
so a zero-spread degeneration fails. Bagging is what makes U1 robustly non-zero (A&D §5.1): each member fits an
independent bootstrap resample of the train rows, so the members disagree by
construction rather than relying on any incidental seed sensitivity of the
inherited estimator.
"""

from __future__ import annotations

import numpy as np
import pytest

from chipsim_transport.corpus.scaffold import assign_scaffolds
from chipsim_transport.corpus.split import scaffold_split
from chipsim_transport.features.fallback import FallbackArm
from chipsim_transport.surrogate.ensemble import SurrogateEnsemble
from chipsim_transport.surrogate.model import Head, SurrogateError, TransportSurrogate

K = 5
SUBSAMPLE = 0.7


@pytest.fixture
def corpus(permeability_records):
    records = assign_scaffolds(permeability_records)
    block = FallbackArm().featurize(records)
    split = scaffold_split(records, seed=0)
    return records, block, split


def _fit(corpus, *, seed=0, k=K, subsample=SUBSAMPLE):
    records, block, split = corpus
    return SurrogateEnsemble.fit(
        block, records, split, model="gbt", seed=seed, k=k, subsample=subsample
    )


def test_fit_builds_k_members(corpus) -> None:
    ensemble = _fit(corpus)
    assert ensemble.n_members == K


def test_predict_returns_finite_mean_and_sd(corpus) -> None:
    _records, block, _split = corpus
    [pred] = _fit(corpus).predict(block, [block.compound_ids[0]])
    assert np.isfinite(pred.log_papp_mean)
    assert np.isfinite(pred.log_papp_sd)
    assert np.isfinite(pred.efflux_propensity_mean)
    assert np.isfinite(pred.efflux_propensity_sd)
    assert pred.n_members == K


def test_predict_papp_is_linear_of_log_mean(corpus) -> None:
    """A&D §2.1: `papp_cm_s_mean == 10**log_papp_mean` on the ACTUAL predict
    output, not a hand-built fixture. This pins the one conversion site
    (ensemble.predict) that the settable-field change made load-bearing."""
    _records, block, _split = corpus
    preds = _fit(corpus).predict(block, list(block.compound_ids))
    assert preds  # the fixture has compounds
    for p in preds:
        assert p.papp_cm_s_mean == pytest.approx(10.0**p.log_papp_mean)


def test_bagged_sd_is_strictly_positive(corpus) -> None:
    """K-3b: the between-member SD must be a real, non-zero spread."""
    _records, block, _split = corpus
    preds = _fit(corpus).predict(block, list(block.compound_ids))
    # At least the episode compound must show genuine model disagreement; in
    # practice every compound does on a bagged ensemble over varying rows.
    assert max(p.log_papp_sd for p in preds) > 0.0
    assert all(p.log_papp_sd >= 0.0 for p in preds)


def test_ensemble_is_deterministic_in_seed(corpus) -> None:
    _records, block, _split = corpus
    a = _fit(corpus, seed=11).predict(block, list(block.compound_ids))
    b = _fit(corpus, seed=11).predict(block, list(block.compound_ids))
    for pa, pb in zip(a, b, strict=True):
        assert pa.log_papp_mean == pb.log_papp_mean
        assert pa.log_papp_sd == pb.log_papp_sd


def test_fit_refuses_a_synthetic_block(corpus) -> None:
    """§A3: no agent-invented number reaches a prediction.

    The ensemble fit that `reset` runs must refuse a synthetic feature block
    exactly as the landed `score()`/`EvalHarness` does, so synthetic data can
    never be fit into a reported outcome.
    """
    import dataclasses

    from chipsim_transport.eval.harness import SyntheticDataError

    records, block, split = corpus
    synthetic_block = dataclasses.replace(block, synthetic=True)
    with pytest.raises(SyntheticDataError):
        SurrogateEnsemble.fit(
            synthetic_block, records, split, model="gbt", seed=0, k=K, subsample=SUBSAMPLE
        )


def test_fit_refuses_fewer_than_two_members(corpus) -> None:
    records, block, split = corpus
    with pytest.raises(SurrogateError):
        SurrogateEnsemble.fit(block, records, split, model="gbt", seed=0, k=1)


def test_ensemble_predicts_on_held_out_without_fitting_on_it(corpus) -> None:
    """M6/M7: members train on `split.train`; a held-out compound is only predicted."""
    _records, block, split = corpus
    assert split.held_out  # the fixture holds some out
    held = split.held_out[0]
    [pred] = _fit(corpus).predict(block, [held])
    assert np.isfinite(pred.log_papp_mean)


@pytest.fixture
def both_task_corpus(permeability_records, efflux_records):
    """A corpus carrying both heads, so a member can train an efflux head."""
    records = assign_scaffolds([*permeability_records, *efflux_records])
    block = FallbackArm().featurize(records)
    split = scaffold_split(records, seed=0)
    return records, block, split


def test_efflux_abstaining_member_does_not_perturb_efflux_stats(both_task_corpus) -> None:
    """F-U1: an efflux-abstaining member must be excluded from the efflux stats.

    A bootstrap member that drew a single efflux class trains no efflux head and
    `predict` returns a sentinel ``efflux_propensity == 0.0`` for it (model.py).
    That sentinel must NOT be averaged into the reader-facing within-ensemble
    efflux spread (U1): doing so biases ``efflux_propensity_mean`` toward zero and
    turns ``efflux_propensity_sd`` into a measure of abstention rather than model
    disagreement. The invariant: adding an abstaining member leaves the efflux
    mean and SD identical to the ensemble of only the members that modelled efflux.
    """
    records, block, split = both_task_corpus
    perm_only = [r for r in records if r.task != "efflux"]

    # Two members that DID train an efflux head (different seeds -> genuine
    # between-member efflux disagreement, so the SD is non-zero and the test is
    # discriminating), plus one that trained the permeability head only.
    with_a = TransportSurrogate(model="gbt", seed=1, subsample=SUBSAMPLE).fit(block, records, split)
    with_b = TransportSurrogate(model="gbt", seed=3, subsample=SUBSAMPLE).fit(block, records, split)
    without = TransportSurrogate(model="gbt", seed=5, subsample=SUBSAMPLE).fit(
        block, perm_only, split
    )
    assert with_a.has(Head.EFFLUX) and with_b.has(Head.EFFLUX)
    assert not without.has(Head.EFFLUX)

    ids = list(block.compound_ids)
    heads_only = SurrogateEnsemble([with_a, with_b], seed=0).predict(block, ids)
    with_abstainer = SurrogateEnsemble([with_a, with_b, without], seed=0).predict(block, ids)

    # The two head-bearing members genuinely disagree somewhere, so there is a
    # real spread for the abstainer to have distorted.
    assert max(p.efflux_propensity_sd for p in heads_only) > 0.0
    for only, plus in zip(heads_only, with_abstainer, strict=True):
        assert plus.efflux_propensity_mean == pytest.approx(only.efflux_propensity_mean)
        assert plus.efflux_propensity_sd == pytest.approx(only.efflux_propensity_sd)


def test_linear_ensemble_has_strictly_positive_sd(corpus) -> None:
    """F-COV-LINEAR: the `linear` members' spread comes from the record bootstrap.

    Ridge/LogReg ignore `subsample`/`max_features`, so unlike GBT the linear
    members differ ONLY because each fits an independent bootstrap resample of the
    train rows. The strict-SD seal (K-3b) must therefore be asserted on the linear
    path too, where a regression that dropped record resampling would go silently
    zero-spread.
    """
    records, block, split = corpus
    ensemble = SurrogateEnsemble.fit(block, records, split, model="linear", seed=0, k=K)
    preds = ensemble.predict(block, list(block.compound_ids))
    assert max(p.log_papp_sd for p in preds) > 0.0
    assert all(p.log_papp_sd >= 0.0 for p in preds)
