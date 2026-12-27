"""Load prompt templates from the prompts/ directory."""

from pathlib import Path

_DIR = Path(__file__).parent


def load(name: str) -> str:
    """Return the contents of prompts/<name>.md as a string."""
    return (_DIR / f"{name}.md").read_text()
