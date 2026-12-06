PYTHON ?= python
MINI_OUT ?= results/mini/repeat

.PHONY: test controls official mini audit figures summary

test:
	$(PYTHON) -m pytest -q

controls:
	$(PYTHON) scripts/run_controls.py --config configs/synthetic.yaml

official:
	$(PYTHON) scripts/run_official.py --config configs/official_panel.json

mini:
	$(PYTHON) scripts/run_mini_grid.py --out $(MINI_OUT)

audit:
	$(PYTHON) scripts/audit_sinkhorn.py

figures:
	$(PYTHON) scripts/plot_results.py

summary:
	$(PYTHON) scripts/build_report.py

