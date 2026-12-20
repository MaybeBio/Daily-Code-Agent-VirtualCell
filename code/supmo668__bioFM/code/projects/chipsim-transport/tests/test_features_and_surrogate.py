"""T7/T8/T9 — feature arms, the split-safe scaler, the surrogate."""

from __future__ import annotations

import numpy as np
import pytest

from chipsim_transport.corpus.scaffold import assign_scaffolds
from chipsim_transport.corpus.split import LeakageError, scaffold_split
from chipsim_transport.features.base import (
    ARM_FALLBACK,
    ArmStatus,
    FeatureBlock,
    FeatureError,
)
from chipsim_transport.features.fallback import DESCRIPTORS, FallbackArm
from chipsim_transport.surrogate.model import (
    MODEL_LINEAR,
    Head,
    SurrogateError,
    TransportSurrogate,
)
from chipsim_transport.surrogate.scaler import Scaler, ScalerError

# --------------------------------------------------------------- FeatureBlock


def test_block_rejects_row_id_misalignment() -> None:
    # A misalignment silently trains the model on the wrong labels.
    with pytest.raises(FeatureError, match="misalignment|feature rows"):
        FeatureBlock(arm="x", compound_ids=("a", "b"), matrix=np.zeros((3, 2)))


def test_block_rejects_duplicate_ids() -> None:
    with pytest.raises(FeatureError, match="duplicate compound ids"):
        FeatureBlock(arm="x", compound_ids=("a", "a"), matrix=np.zeros((2, 2)))


def test_block_rejects_name_column_mismatch() -> None:
    with pytest.raises(FeatureError, match="columns for"):
        FeatureBlock(
            arm="x", compound_ids=("a",), matrix=np.zeros((1, 3)), feature_names=("p", "q")
        )


def test_unavailable_block_requires_a_reason() -> None:
    # The reason is what the report shows the owner instead of a number.
    with pytest.raises(FeatureError, match="without a reason"):
        FeatureBlock(
            arm="lbm",
            compound_ids=(),
            matrix=np.empty((0, 0)),
            status=ArmStatus.UNAVAILABLE,
        )


def test_unavailable_block_carries_no_numbers() -> None:
    block = FeatureBlock.unavailable("lbm", "molab sandbox terminated")
    assert not block.available
    assert block.matrix.size == 0
    assert block.synthetic is False  # never fabricates, never marks itself synthetic


def test_subset_preserves_requested_order() -> None:
    block = FeatureBlock(
        arm="x",
        compound_ids=("a", "b", "c"),
        matrix=np.array([[1.0], [2.0], [3.0]]),
    )
    assert block.subset(["c", "a"]).ravel().tolist() == [3.0, 1.0]


def test_subset_refuses_unknown_compound() -> None:
    block = FeatureBlock(arm="x", compound_ids=("a",), matrix=np.zeros((1, 1)))
    with pytest.raises(FeatureError, match="missing"):
        block.subset(["zzz"])


def test_subset_refuses_an_unavailable_arm() -> None:
    block = FeatureBlock.unavailable("lbm", "no runner")
    with pytest.raises(FeatureError, match="unavailable"):
        block.subset(["a"])


# ------------------------------------------------------------- T7 fallback arm


def test_fallback_arm_features_every_record(permeability_records) -> None:
    block = FallbackArm().featurize(permeability_records)
    assert block.arm == ARM_FALLBACK
    assert block.available
    assert block.matrix.shape == (len(permeability_records), len(DESCRIPTORS))
    assert block.feature_names == DESCRIPTORS


def test_fallback_arm_is_deterministic(permeability_records) -> None:
    a = FallbackArm().featurize(permeability_records)
    b = FallbackArm().featurize(permeability_records)
    np.testing.assert_array_equal(a.matrix, b.matrix)


def test_fallback_arm_produces_finite_values(permeability_records) -> None:
    block = FallbackArm().featurize(permeability_records)
    assert np.isfinite(block.matrix).all()


def test_fallback_arm_refuses_an_unknown_descriptor(permeability_records) -> None:
    # The descriptor list is part of the cached feature contract; it cannot be
    # silently shortened.
    with pytest.raises(FeatureError, match="not available"):
        FallbackArm(descriptors=("NotARealDescriptor",)).featurize(permeability_records)


def test_fallback_arm_refuses_empty_input() -> None:
    with pytest.raises(FeatureError, match="no records"):
        FallbackArm().featurize([])


# ------------------------------------------------------------------ T8 scaler


def test_fitted_scaler_has_no_fit_method() -> None:
    # ml-lens M6, enforced by the type: fitting on held-out is not a mistake to
    # catch at runtime, it is a call that cannot be written.
    fitted = Scaler().fit(np.array([[1.0, 2.0], [3.0, 4.0]]))
    assert not hasattr(fitted, "fit")


def test_scaler_standardises_the_training_fold() -> None:
    train = np.array([[1.0], [3.0]])
    out = Scaler().fit(train).transform(train)
    assert abs(out.mean()) < 1e-12


def test_constant_feature_does_not_produce_nan() -> None:
    train = np.array([[5.0, 1.0], [5.0, 3.0]])
    out = Scaler().fit(train).transform(train)
    assert np.isfinite(out).all()
    assert (out[:, 0] == 0.0).all()


def test_scaler_refuses_empty_training_fold() -> None:
    with pytest.raises(ScalerError, match="empty training fold"):
        Scaler().fit(np.empty((0, 3)))


def test_transform_refuses_wrong_feature_count() -> None:
    fitted = Scaler().fit(np.zeros((2, 3)))
    with pytest.raises(ScalerError, match="fit on 3 features"):
        fitted.transform(np.zeros((2, 5)))


# --------------------------------------------------------------- T9 surrogate


@pytest.fixture
def fitted(permeability_records, efflux_records):
    records = assign_scaffolds([*permeability_records, *efflux_records])
    split = scaffold_split(records, held_out_frac=0.3, val_frac=0.2, seed=0)
    block = FallbackArm().featurize(records)
    return records, split, block


def test_surrogate_trains_and_predicts(fitted) -> None:
    records, split, block = fitted
    trained = TransportSurrogate(model=MODEL_LINEAR, seed=0).fit(block, records, split)
    assert trained.has(Head.PERMEABILITY)
    preds = trained.predict(block, list(split.held_out)[:2])
    assert len(preds) == 2
    assert all(0.0 <= p.efflux_propensity <= 1.0 for p in preds)


def test_prediction_converts_log_papp_to_linear() -> None:
    from chipsim_transport.surrogate.model import SurrogatePrediction

    p = SurrogatePrediction(log_papp=-6.0, efflux_propensity=0.0)
    assert p.papp_cm_s == pytest.approx(1e-6)


def test_surrogate_refuses_an_unavailable_arm(fitted) -> None:
    records, split, _ = fitted
    block = FeatureBlock.unavailable("lbm", "molab sandbox terminated")
    with pytest.raises(SurrogateError, match="fabrication|unavailable"):
        TransportSurrogate().fit(block, records, split)


def test_surrogate_refuses_an_unknown_model_class() -> None:
    with pytest.raises(SurrogateError, match="unknown model"):
        TransportSurrogate(model="transformer")


def test_selection_on_held_out_is_refused(fitted) -> None:
    # ml-lens M7: selecting on held-out turns the held-out score into a training
    # signal and the reported delta into fiction.
    records, split, block = fitted
    trained = TransportSurrogate(model=MODEL_LINEAR, seed=0).fit(block, records, split)
    with pytest.raises(LeakageError, match="refused"):
        trained.select_on(block, records, split, fold="held_out")


def test_selection_on_val_is_allowed(fitted) -> None:
    records, split, block = fitted
    trained = TransportSurrogate(model=MODEL_LINEAR, seed=0).fit(block, records, split)
    rmse = trained.select_on(block, records, split, fold="val")
    assert rmse >= 0.0


# ── one row per compound, not per record ─────────────────────────────────────
# A molecule measured in both TDC sets arrives as two records (a permeability
# row and an efflux row). Features are a function of the molecule, so it must
# get exactly one feature row. Found by running the notebook at 50 compounds:
# at 5 the overlap happened not to occur.


def test_fallback_arm_emits_one_row_per_compound(permeability_records, record_factory):
    """A compound in two task sets is still one molecule."""
    from chipsim_transport.corpus.ingest import TASK_EFFLUX

    doubled = list(permeability_records) + [
        record_factory(r.compound_id, r.smiles, target=1.0, task=TASK_EFFLUX)
        for r in permeability_records[:3]
    ]
    block = FallbackArm().featurize(doubled)

    assert len(block.compound_ids) == len({r.compound_id for r in doubled})
    assert len(set(block.compound_ids)) == len(block.compound_ids)
    assert block.matrix.shape[0] == len(block.compound_ids)


def test_fallback_arm_is_order_stable_under_duplication(permeability_records):
    """Deduplication keeps first-seen order, so the block stays comparable."""
    block = FallbackArm().featurize(permeability_records)
    doubled = list(permeability_records) + list(permeability_records)
    assert FallbackArm().featurize(doubled).compound_ids == block.compound_ids
