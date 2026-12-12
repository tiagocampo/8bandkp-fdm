# Makefile wrapper for CMake build system
# Preserves familiar make targets: all, run, clean, test

BUILD_DIR := build
PFUNIT_DIR ?= $(HOME)/.local/pfunit/PFUNIT-4.16/cmake

all: $(BUILD_DIR)/build.ninja
	cmake --build $(BUILD_DIR)

$(BUILD_DIR)/build.ninja:
	cmake -G Ninja -B $(BUILD_DIR) -DMKL_DIR=$(MKLROOT)/lib/cmake/mkl

baseline: all
	python3 tests/regression/check_baseline.py "$(BUILD_DIR)"

run: all
	./$(BUILD_DIR)/src/bandStructure

test:
	cmake -G Ninja -B $(BUILD_DIR) -DMKL_DIR=$(MKLROOT)/lib/cmake/mkl -DBUILD_TESTING=ON -DPFUNIT_DIR=$(PFUNIT_DIR)
	cmake --build $(BUILD_DIR)
	cd $(BUILD_DIR) && ctest --output-on-failure

coverage:
	ctest --test-dir $(BUILD_DIR) --output-on-failure --output-junit $(BUILD_DIR)/coverage-junit.xml; \
	ctest_rc=$$?; \
	python3 tests/integration/coverage_matrix.py --source-dir . --build-dir $(BUILD_DIR) --results-file $(BUILD_DIR)/coverage-junit.xml; \
	matrix_rc=$$?; \
	test $$ctest_rc -eq 0 && test $$matrix_rc -eq 0

gfactor: all
	./$(BUILD_DIR)/src/gfactorCalculation

test-fd-sign:
	cmake -G Ninja -B $(BUILD_DIR) -DMKL_DIR=$(MKLROOT)/lib/cmake/mkl -DBUILD_TESTING=ON -DPFUNIT_DIR=$(PFUNIT_DIR)
	cmake --build $(BUILD_DIR) --target fd_sign_compare
	./$(BUILD_DIR)/tests/fd_sign_compare

clean:
	@if test -f "$(BUILD_DIR)/CMakeCache.txt"; then cmake --build "$(BUILD_DIR)" --target clean; fi

clean_all: clean
	@echo "Preserved configuration, input files and simulation results."

lecture-00: all
	python3 scripts/lecture_00_quickstart.py

lecture-01: all
	python3 scripts/lecture_01_bulk.py

lecture-02: all
	python3 scripts/lecture_02_qw.py

lecture-03: all
	python3 scripts/lecture_03_wavefunctions.py

lecture-04: all
	python3 scripts/lecture_04_strain.py

lecture-05: all
	python3 scripts/lecture_05_gfactor.py

lecture-06: all
	python3 scripts/lecture_06_optical.py

lecture-07: all
	python3 scripts/lecture_07_scsp.py

lecture-08: all
	python3 scripts/lecture_08_wire.py

lecture-09: all
	python3 scripts/lecture_09_numerical.py

lecture-10: all
	python3 scripts/lecture_10_qcse.py

lecture-11: all
	python3 scripts/lecture_11_convergence.py

lecture-12: all
	python3 scripts/lecture_12_extending.py

lecture-13: all
	python3 scripts/lecture_13_topological.py

lectures: lecture-00 lecture-01 lecture-02 lecture-03 lecture-04 lecture-05 lecture-06 lecture-07 lecture-08 lecture-09 lecture-10 lecture-11 lecture-12 lecture-13

.PHONY: all baseline run test coverage gfactor test-fd-sign clean clean_all lecture-00 lecture-01 lecture-02 lecture-03 lecture-04 lecture-05 lecture-06 lecture-07 lecture-08 lecture-09 lecture-10 lecture-11 lecture-12 lecture-13 lectures
