# cellsllm

Single-cell language models: an independent look at Google DeepMind's **CellGemma**, and tests of whether its design can be improved.

**Unofficial. Not affiliated with, endorsed by, or connected to Google DeepMind.**

## Background

CellGemma (DeepMind, released 2026-12-01) is `google/gemma-4-E4B-it` continued-pretrained on 564M cells / 500B tokens, with the tokenizer extended by 19,881 gene-symbol tokens. It encodes a cell as the top-1,000 expressed genes in rank order, one token per HGNC symbol; magnitude is carried by rank position and recovered by a separate MLP head.

- weights: `google/cellgemma-e4b`, Apache-2.0, ungated
- preprint: bioRxiv `10.64898/2026.12.02.770332` — **not peer-reviewed**
- headline claim: 48.9% Pearson-Δ Normalized Recovery vs 32.7% mean-shift / 30.8% TxPert, over 32 settings, in the authors' own harness

## What we are doing

1. **Audit** — what is actually released, what each claim rests on, where each number comes from.
2. **Clean evaluation** — measure on data with no pretraining overlap with the training corpus.
3. **Design fixes** — test the specific choices that prior work identifies as weakest: tokenizer alignment, value encoding, base checkpoint, objective, ordering.

Any "fix" has to clear a bar that is written down before the result exists. See [PREREG.md](https://github.com/andy1245-rgb/cellsllm/blob/HEAD/PREREG.md):

> a majority-class baseline, a ridge/logistic model on the raw vector, and a shuffled-order arm of the same model — all beaten on a held-out split, with a clean leakage audit.

## Status

Early. Documents are landing as they are finished.

## Layout

- `docs/` — audits, protocols, fix candidates
- `PREREG.md` — the bar, frozen before results
- `PROVENANCE-*.md` — every number traces to a URL and an access date

## Citing

If you build on this, cite CellGemma and its authors — not us.

## License

Apache-2.0
