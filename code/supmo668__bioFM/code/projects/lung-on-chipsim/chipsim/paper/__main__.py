"""Entry point for ``python -m chipsim.paper``."""

from __future__ import annotations

import sys

from chipsim.paper.cli import main

if __name__ == "__main__":
    sys.exit(main())
