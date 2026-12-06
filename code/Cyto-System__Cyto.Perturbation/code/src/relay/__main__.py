"""Entrypoint for `python -m relay`."""

from .cli import main

if __name__ == "__main__":
    raise SystemExit(main())
