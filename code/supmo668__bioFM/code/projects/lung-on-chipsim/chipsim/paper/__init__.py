"""The lung-on-chipsim pre-print: claims manifest, paper checks and generators (HACA-158/159).

Design: ``airdlc/context/lung-on-chipsim-preprint/A-and-D.md``. This package never authors a
biological value. Every number the manuscript states is a :class:`~chipsim.paper.claims.Claim`
derived at build time from a tracked file by the project's own derivers; every check fails
closed and names what it found.

Modules
-------
- :mod:`chipsim.paper.claims` — the claims manifest (U-001).
- :mod:`chipsim.paper.render` — subject-named TeX macros from the manifest (U-002).
- :mod:`chipsim.paper.checks` — the paper checks: numbers (U-001), references (U-003), forbidden
  content (U-004), ratification labels (U-005), structure (U-007), protected files (U-009).
- :mod:`chipsim.paper.ledgers` — reads the staged findings ledgers without editing them (U-005,
  U-006).
- :mod:`chipsim.paper.generate` — the generated tables and figures (U-006).
- :mod:`chipsim.paper.bundle` — the arXiv bundle preflight (U-008).
- :mod:`chipsim.paper.cli` — ``python -m chipsim.paper {claims,generate,check}``.
"""
