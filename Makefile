# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
JULIA ?= julia
TOOL ?= $(if $(wildcard ../WaterWaveDocs/build.jl),$(abspath ../WaterWaveDocs),$(error Set TOOL to the absolute path of WaterWaveDocs))
PYTHON ?= python3
export RAYON_NUM_THREADS = 1
export JULIA_LOAD_PATH := @:@stdlib
export OMP_NUM_THREADS = 1
export OPENBLAS_NUM_THREADS = 1
export MKL_NUM_THREADS = 1
export JULIA_NUM_THREADS = 1
TABLES = tapers bars slopes exponents surrogates ends mixtures windows
PAGES = index gauge travel tutorial-surrogates tutorial-laws tutorial-intermittency tutorial-cascades tutorial-coupling tutorial-spatial2d tutorial-rpa tutorial-nonstationary tutorial-singularities tutorial-zeros spectra slopes scales variance waits cascades laws coupling spatial2d rpa nonstationary singularities zeros reference
.NOTPARALLEL:
.PHONY: test tutorials measure docs check records figures $(TABLES)
test:
	$(JULIA) --startup-file=no --project=test test/runtests.jl
tutorials:
	$(JULIA) --startup-file=no --project=. docs/examples/gauge.jl
	$(JULIA) --startup-file=no --project=. docs/examples/travel.jl
	$(JULIA) --startup-file=no --project=. docs/examples/tut_surrogates.jl
	$(JULIA) --startup-file=no --project=. docs/examples/tut_laws.jl
	$(JULIA) --startup-file=no --project=. docs/examples/tut_intermittency.jl
	$(JULIA) --startup-file=no --project=. docs/examples/tut_cascades.jl
	$(JULIA) --startup-file=no --project=. docs/examples/tut_coupling.jl
	$(JULIA) --startup-file=no --project=. docs/examples/tut_spatial2d.jl
	$(JULIA) --startup-file=no --project=. docs/examples/tut_rpa.jl
	$(JULIA) --startup-file=no --project=. docs/examples/tut_nonstationary.jl
	$(JULIA) --startup-file=no --project=. docs/examples/tut_singularities.jl
	$(JULIA) --startup-file=no --project=. docs/examples/tut_zeros.jl
docs check:
	$(JULIA) --startup-file=no -O0 --project="$(TOOL)" "$(TOOL)/build.jl" $@ $(PAGES)
records:
	$(JULIA) --startup-file=no --project=. docs/records.jl
figures: records
	MPLBACKEND=Agg $(PYTHON) -B docs/plots/draw.py
	MPLBACKEND=Agg $(PYTHON) -B docs/plots/tutorial_visuals.py
measure: $(TABLES)
$(TABLES):
	$(JULIA) --startup-file=no --project=test docs/measure.jl $@
