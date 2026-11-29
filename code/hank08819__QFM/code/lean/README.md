# Machine-checked proof of Proposition 1

`Prop1.lean` is the Lean 4 proof of Proposition 1 (one extreme value) of the KQE-FM paper. It is the file printed in Supplementary Note 2.

- Lean 4, version 4.37.0-rc1
- Mathlib, revision 31ce06e

The file compiles without error, contains no `sorry`, and its theorems rest only on the three standard axioms (`propext`, `Classical.choice`, `Quot.sound`).

Files:

- `Prop1.lean`: the proof.
- `Check.lean`: prints the axioms on which each theorem rests.
- `build_result.txt`: the record of the build and of the axiom check.
- `lakefile.toml`, `lean-toolchain`, `lake-manifest.json`: the project settings, with the versions of Lean and Mathlib.

To check the proof, create a Lean project with these settings, place `Prop1.lean` in the folder `KQEFMProp1Lean` and run `lake build KQEFMProp1Lean.Prop1`.

| Part | Lean theorem |
|---|---|
| (a) distance after a shift | `sqDist_shift` |
| (a) order of the neighbors for a large shift | `euclid_order`, `euclid_neighbors` |
| (a) expected share of a type in a random set | `expected_share` |
| (b) squared chord at most 4 | `chordSq_le_four` |
| (b) change of the squared distance at most 4 | `blochDist_change` |
| (b) neighbors unchanged if the gap exceeds 8 | `neighbors_stable`, `quantum_neighbors` |

One step is not formalized: that exchangeable scores make the K cells with the largest score a uniformly random subset of the other cells.
