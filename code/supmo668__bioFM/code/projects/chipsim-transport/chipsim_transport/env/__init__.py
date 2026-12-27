"""The first runnable transport Environment — a five-verb facade (A&D D-1).

A verb-shaped view (`configure / reset / step / observe / score`) over the
landed `chipsim-transport` DAG (ingest -> split -> features -> surrogate ->
sandbox -> eval -> report). It adds no second implementation of the physics or
the surrogate: every verb delegates to the reused engine (A&D §A1, S7). The new
surfaces are the typed outcomes (`outcome.py`), the episode snapshot
(`state.py`), the provenance-tagged config (`config.py`) and the five-verb
`TransportEnv` (`environment.py`); the within-ensemble uncertainty (U1) is the
bagged `surrogate.ensemble.SurrogateEnsemble`.
"""
