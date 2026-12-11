CONFIG ?= configs/local.yaml
PYTHON ?= python

.PHONY: help test setup smoke report audit
help:
	@echo "test: regression suite; smoke: tiny stage-entry checks; audit: artifacts and links"
	@echo "setup: required imports; report: explicitly rebuild derived figures"

test:
	$(PYTHON) -m pytest -q

setup:
	$(PYTHON) scripts/00_setup/check_env.py --config $(CONFIG)

smoke:
	$(PYTHON) -m pytest -q tests/test_workflow.py

report:
	$(PYTHON) scripts/08_spatial_imaging/code/make_figures.py --config $(CONFIG) --overwrite
	$(PYTHON) case_study/scripts/generate_fig0_graphical_abstract.py --config $(CONFIG) --overwrite

audit:
	$(PYTHON) scripts/99_audit/audit.py
