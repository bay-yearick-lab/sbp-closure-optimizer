PYTHON ?= python

verify:
	$(PYTHON) -m sbpopt.verify

test:
	$(PYTHON) -m pytest -q

search:
	$(PYTHON) analysis/search_free_parameters.py

analysis:
	$(PYTHON) analysis/spectra.py
	$(PYTHON) analysis/convergence.py

bench:
	$(PYTHON) benchmarks/bench_pipeline.py

figures:
	$(PYTHON) tools/make_readme_assets.py

fortran:
	$(MAKE) -C fortran run

.PHONY: verify test search analysis bench figures fortran
