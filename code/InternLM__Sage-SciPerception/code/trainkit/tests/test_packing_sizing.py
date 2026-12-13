"""The step arithmetic the preflight reports, and what sequence parallelism is allowed to change.

`packing.sizing` reads the pack count off the native dataset and the consumed count off the native
sampler, then hands both to `neu06.step_plan`. The cluster preflight is the behaviour evidence for
those two counts; this covers the arithmetic on top of them, including the `sp_size` the run passes.
"""

import pytest

from trainkit import neu06

# The two established configurations: 249 packs over one epoch, 2481 packs over two.
TEN_K = {"packs": 249, "sampled_packs": 248, "global_batch_size": 2, "total_epoch": 1}
HUNDRED_K = {"packs": 2481, "sampled_packs": 2480, "global_batch_size": 2, "total_epoch": 2}
PACK = 16384


def test_the_established_step_counts_hold() -> None:
    ten = neu06.step_plan(**TEN_K, pack_max_length=PACK, sp_size=8)
    assert (ten["steps_per_epoch"], ten["total_step"], ten["warmup_steps"]) == (124, 124, 12)
    assert ten["dropped_tail_packs"] == 1

    hundred = neu06.step_plan(**HUNDRED_K, pack_max_length=PACK, sp_size=8)
    assert (hundred["steps_per_epoch"], hundred["total_step"], hundred["warmup_steps"]) == (1240, 2480, 248)
    assert hundred["dropped_tail_packs"] == 1


def test_sequence_parallelism_only_splits_the_pack() -> None:
    at_eight = neu06.step_plan(**HUNDRED_K, pack_max_length=PACK, sp_size=8)
    at_four = neu06.step_plan(**HUNDRED_K, pack_max_length=PACK, sp_size=4)

    assert at_eight["tokens_per_rank_per_micro_batch"] == PACK // 8
    assert at_four["tokens_per_rank_per_micro_batch"] == PACK // 4
    # Step counts, pack counts and tokens per step must not move with SP.
    moved = {key for key in at_eight if at_eight[key] != at_four[key]}
    assert moved == {"sp_size", "tokens_per_rank_per_micro_batch"}


def test_the_reported_sp_is_the_one_in_force() -> None:
    assert neu06.step_plan(**TEN_K, pack_max_length=PACK, sp_size=2)["sp_size"] == 2
    # The default is the recipe's, so an unqualified report describes the established runs.
    assert neu06.step_plan(**TEN_K, pack_max_length=PACK, sp_size=8)["sp_size"] == 8


def test_an_sp_size_that_cannot_split_the_pack_is_rejected() -> None:
    for bad in (0, 5, -1):
        with pytest.raises(ValueError, match="divisible"):
            neu06.step_plan(**TEN_K, pack_max_length=PACK, sp_size=bad)


def test_tokens_per_step_follows_the_global_batch() -> None:
    plan = neu06.step_plan(packs=10, sampled_packs=8, global_batch_size=4, total_epoch=1,
                           pack_max_length=PACK, sp_size=8)
    assert plan["tokens_per_step"] == PACK * 4
    assert plan["steps_per_epoch"] == 2
    assert plan["dropped_tail_packs"] == 2


def test_warmup_ratio_and_custom_pack_length() -> None:
    from trainkit import prompt

    plan = prompt.step_plan(packs=15, sampled_packs=12, global_batch_size=3, total_epoch=2,
                            pack_max_length=8192, sp_size=4, warmup_ratio=0.25)
    assert plan["steps_per_epoch"] == 4
    assert plan["total_step"] == 8
    assert plan["warmup_steps"] == 2
    assert plan["tokens_per_rank_per_micro_batch"] == 2048
    assert plan["dropped_tail_packs"] == 3
