# 302038 — Platelet CV series. Thin local orchestration; heavy stages run on HPCC.
CONFIG ?= configs/local.yaml

.PHONY: help test setup smoke report audit clean
help:
	@echo "make test     - run src/ unit tests"
	@echo "make setup    - verify env + data availability (scripts/00_setup)"
	@echo "make smoke    - local plumbing run of the early stages on a tiny subset"
	@echo "make report   - build manuscript figures locally from results/csv/"
	@echo "make audit    - traceability / consistency checks (scripts/99_audit)"

test:
	pytest -q

setup:
	python scripts/00_setup/check_env.py --config $(CONFIG)

smoke:
	@echo "TODO: wire a tiny-subset plumbing run once Stage 01 lands"

report:
	@echo "TODO: submission/figures_src local figure build from results/csv/"

audit:
	@echo "TODO: scripts/99_audit traceability checks"

clean:
	find . -name '__pycache__' -type d -prune -exec rm -rf {} +
	rm -rf .pytest_cache
