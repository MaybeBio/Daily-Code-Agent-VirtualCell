"""Released tabular foundation models on the support-selected HVG view, and their continued training.

``scpfn.adapt.tabicl.TabICLPredictor``: TabICLv2 (``tabicl`` 2.2.0), released or continued on the cellular prior.
``scpfn.adapt.kumo.KumoPredictor``: NVIDIA Kumo-Tabular (``structured-data-models``), released or continued.
``scpfn.adapt.train_tabular(config, resume=None, max_updates=None)``: continued training (``kind: tabicl`` / ``kumo``
run configs, configs/train/tabular/).

The predictors take dense float32 log1p-CP10k matrices of the support-selected highly variable genes and labels of
any sortable type; ``predict_proba`` returns probabilities in sorted-label order (``classes_``). The model packages
are optional dependencies and are imported only when needed.
"""


def train_tabular(config: dict, resume=None, max_updates: int | None = None):
    """Continued training of a tabular run config (see ``scpfn.adapt.train``); returns the output directory."""
    from .train import train_tabular as _train_tabular

    return _train_tabular(config, resume=resume, max_updates=max_updates)
