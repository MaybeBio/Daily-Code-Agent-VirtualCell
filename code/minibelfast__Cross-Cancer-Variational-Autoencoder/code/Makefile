.PHONY: install test quickstart build

install:
	python -m pip install -e ".[dev]"

test:
	pytest -q

quickstart:
	python examples/quickstart.py --epochs 12 --output examples/output

build:
	python -m build
