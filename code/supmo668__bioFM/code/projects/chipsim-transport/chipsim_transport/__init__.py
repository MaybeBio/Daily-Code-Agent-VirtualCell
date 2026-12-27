"""chipsim-transport-poc — an LBM-vs-fallback transport surrogate on public Caco-2 data.

Built under the board-approved PVR (airdlc/context/chipsim-transport-poc/PVR.md) and the
A&D beside it. Two standing rules govern every module here:

1. No code in this package writes a biological number. Values arrive from a cited
   source and carry a `Provenance`; see `chipsim_transport.provenance`.
2. Synthetic feature data may reach a test and may never reach a result. See
   `FeatureBlock.synthetic` and `EvalHarness.score`.
"""

__version__ = "0.1.0"
