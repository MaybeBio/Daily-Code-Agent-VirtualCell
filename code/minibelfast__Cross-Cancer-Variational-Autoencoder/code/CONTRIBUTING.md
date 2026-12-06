# Contributing

- Keep the public tool name as **CC-VAE** and the Python import as `cc_vae`.
- Preserve raw integer-count validation; never silently round continuous input into counts.
- Keep the residual mean decoder free of sample one-hot input and output bias.
- Add regression tests for new objectives, decoding paths, and metadata changes.
- Use donor/slide-held-out evaluation for biological claims, not random-cell splits alone.
- Report negative results and dataset-dependent trade-offs rather than selecting only favourable seeds or metrics.

Before submitting changes, run:

```bash
python -m pip install -e ".[dev]"
pytest -q
python examples/quickstart.py --epochs 12 --output examples/output
python -m build
```
