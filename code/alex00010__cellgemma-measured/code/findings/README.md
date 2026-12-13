# The findings

One finding per claim: **37 of them**, the same rows as the front page, plus this index,
[`what-fell-apart.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/what-fell-apart.md) and
[`compared-with-the-others.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/compared-with-the-others.md). Each one states **what was measured,
with which positive control beside it, and what would knock it down**; where it exists, the raw
output sits in the `*-output.txt` next to it.

The ones carrying a notice at the top (**SUPERSEDED**, **WITHDRAWN**, **Historical**) are there on
purpose: they are what was believed for a few hours or a few days, with a link to the correct
reading. They are not deleted, because the record of the mistakes is part of the measurement.

Start with:

- [`what-fell-apart.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/what-fell-apart.md) — the seventeen claims of ours that did not hold up,
  with the control that knocked each one over. If you read only one, read this.
- [`how-much-is-your-cell.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/how-much-is-your-cell.md) — where the number the model gives comes
  from.
- [`prior-vs-emitted.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/prior-vs-emitted.md) — why, for the direction of one gene, switching the
  model on adds nothing over a file you can read without a GPU; its original headline ("the file
  wins") is retracted in the finding itself.
- [`gold-standard-vs-a-constant.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/gold-standard-vs-a-constant.md) — why any figure from that
  benchmark needs a constant beside it.

The five of 7 Dec, from auditing every limitation of the preprint:

- [`format-or-compounds.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/format-or-compounds.md) — what the turn wrapper really changes, and the
  half of that claim that fell (#17).
- [`reference-is-a-mean.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/reference-is-a-mean.md) — "agrees with real K562" is agreement with an
  average; against the perturbation's own response it is chance.
- [`sign-unit-is-the-run.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/sign-unit-is-the-run.md) — the prior-versus-model comparison with the
  run as the unit, and with the truncated answers separated.
- [`ceiling-effect-size.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/ceiling-effect-size.md) — the neuron ceiling is not just smaller
  effects.
- [`identity-other-batches.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/identity-other-batches.md) — the identity result over 50 compounds,
  including real drug names and aromatic SMILES.
