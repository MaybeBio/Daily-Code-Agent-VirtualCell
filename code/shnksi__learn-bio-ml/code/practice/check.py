"""Check a learner implementation against reproducible numerical and symmetry contracts."""
import argparse
import sys
import numpy as np
import learner
import solutions


def cases(n, rng):
    x = rng.normal(size=(8, 3))
    y = rng.integers(0, 2, 8)
    if n == 1:
        return [(["M1", "M2", "M2"], ["M2", "M3"]), ([], ["M1"])]
    if n == 2:
        return [(x, y, rng.normal(size=3)), (x, np.zeros(8), np.zeros(3))]
    if n == 3:
        return [(np.array([1000., -1000., 0.]), np.array([0, 1, 1])), (x[:, 0], y)]
    if n == 4:
        a = rng.normal(size=3)
        return [(x, np.ones(3), a / np.linalg.norm(a))]
    if n == 5:
        return [(np.array([2., 12., 0.]), np.array([1., 3., 2.])), (np.zeros(2), np.ones(2))]
    if n == 6:
        return [(x, rng.normal(size=(4, 3)), rng.normal(size=(4, 2))), (x * 800, x * 900, x)]
    if n == 7:
        bases = rng.integers(0, 4, 12)
        oh = np.eye(4)[bases].T
        return [(oh,), (np.eye(4),)]
    if n == 8:
        return [(np.array([.2, .9, .4]), np.array([8, 8, 1])), (np.array([3.]), np.array([5]))]
    if n == 9:
        return [(x, rng.normal(size=(8, 3)), 0.35), (x, np.zeros_like(x), 0.0)]
    if n == 10:
        return [(rng.normal(size=(6, 4)), rng.uniform(-2, 1, size=(6, 4))), (np.zeros((4, 3)), np.zeros((4, 3)))]
    if n == 11:
        return [(x, rng.integers(0, 8, (8, 2))), (x, np.arange(8)[:, None])]
    if n == 12:
        return [(rng.normal(size=(8, 5)), rng.integers(0, 5, 8)), (np.eye(4), np.arange(4))]
    if n == 13:
        return [(rng.normal(size=(5, 3)),), (np.zeros((4, 3)),)]
    if n == 14:
        return [(x, rng.normal(size=(4, 3)), rng.normal(size=(2, 3)), rng.normal(size=(4, 2)))]
    if n == 15:
        return [(rng.normal(size=10), rng.uniform(0.1, 1.0, size=10), 1.5, 3), (np.zeros(5), np.ones(5), 2.0, 2)]
    return [(np.array([-3., .2, 1.]), 2.1), (np.zeros(5), .5)]


NAMES = [
    "overlap", "logistic_gradient", "stable_loss", "remove_axis", "poisson_rate",
    "attend", "rc_dna", "effective_loss", "flow_target", "kl_normal",
    "message", "recall_at_one", "pairwise_distances", "low_rank", "ucb_select", "animal_prob",
]


def worked_cases():
    return [
        ((["a", "b", "b"], ["b", "c"]), {"b"}),
        ((np.array([[1., 1.], [2., 1.]]), np.array([0, 1]), np.zeros(2)), [-.25, 0.]),
        ((np.array([0., 0.]), np.array([0, 1])), np.log(2)),
        ((np.array([[3., 4.]]), np.zeros(2), np.array([1., 0.])), [[0., 4.]]),
        ((np.array([2, 12]), np.array([1, 3])), 3.5),
        ((np.zeros((1, 2)), np.eye(2), np.array([[2., 4.], [6., 8.]])), [[4., 6.]]),
        ((np.array([[1., 0., 0.], [0., 1., 0.], [0., 0., 1.], [0., 0., 0.]]),),
         np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]])),
        ((np.array([.3, .9]), np.array([64, 16])), .42),
        ((np.array([2.0]), np.array([6.0]), 0.25), (np.array([3.0]), np.array([4.0]))),
        ((np.zeros((2, 3)), np.zeros((2, 3))), 0.0),
        ((np.array([[1.], [3.], [5.]]), np.array([[1, 2], [0, 2], [0, 1]])), [[4.], [3.], [2.]]),
        ((np.eye(3), np.array([0, 2, 1])), 1 / 3),
        ((np.array([[0., 0., 0.], [3., 4., 0.]]),), np.array([[0., 5.], [5., 0.]])),
        ((np.array([[1., 2.]]), np.array([[3., 4.]]), np.array([[2., 1.]]), np.array([[.5]])), [[13.]]),
        ((np.array([1.0, 0.8, 0.2]), np.array([0.1, 0.5, 0.1]), 2.0, 1), np.array([1])),
        ((np.array([-1., 3.]), 2.), .6224593312018546),
    ]


def compare(actual, expected):
    if isinstance(expected, set):
        assert actual == expected, (actual, expected)
    elif isinstance(expected, tuple):
        assert isinstance(actual, tuple) and len(actual) == len(expected)
        for a, e in zip(actual, expected):
            compare(a, e)
    else:
        assert np.shape(actual) == np.shape(expected), (np.shape(actual), np.shape(expected))
        np.testing.assert_allclose(actual, expected, atol=1e-7, rtol=1e-6)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("number", nargs="?", type=int, choices=range(1, len(NAMES) + 1))
    parser.add_argument("--solutions", action="store_true", help="run checks against the worked reference")
    args = parser.parse_args()
    for n in ([args.number] if args.number else range(1, len(NAMES) + 1)):
        name = NAMES[n - 1]
        fn = getattr(solutions if args.solutions else learner, name)
        inputs, known = worked_cases()[n - 1]
        compare(fn(*inputs), known)
        for seed in [23, 53]:
            for inputs in cases(n, np.random.default_rng(seed)):
                expected = getattr(solutions, name)(*inputs)
                actual = fn(*inputs)
                compare(actual, expected)
        print(f"PASS {n:02} {name}")


if __name__ == "__main__":
    try:
        main()
    except NotImplementedError as exc:
        sys.exit(str(exc))
