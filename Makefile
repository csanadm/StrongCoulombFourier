CXX      := g++
CXXFLAGS := -O3 -std=c++17 -Wall -Wextra -Iinclude

ROOT_CONFIG := $(shell command -v root-config 2>/dev/null)
ROOT_CFLAGS := $(if $(ROOT_CONFIG),$(shell root-config --cflags))
ROOT_LIBS   := $(if $(ROOT_CONFIG),$(shell root-config --libs) -lMinuit2)

# Minuit2 for the generic fitter: ROOT's, or a standalone build given by MINUIT2_DIR
# (expects MINUIT2_DIR/include/Minuit2/*.h and MINUIT2_DIR/lib/libMinuit2.a or .so)
MINUIT2_DIR ?=
ifneq ($(ROOT_CONFIG),)
  FIT_FLAGS := $(ROOT_CFLAGS) -DFSI_WITH_ROOT
  FIT_LIBS  := $(ROOT_LIBS)
else ifneq ($(MINUIT2_DIR),)
  FIT_FLAGS := -I$(MINUIT2_DIR)/include
  FIT_LIBS  := -L$(MINUIT2_DIR)/lib -lMinuit2
endif

LIB_OBJS := src/fsi_calc.o src/pp_fsi_compat.o
LIB      := libfsi.a

ROOT_TARGETS := fit_txt_pp fit_pp_root plot_pp_root
TOOLS        := test_pp dump_pp_curves make_example_data make_example_data_general general_pairs

.PHONY: all lib clean test check root example_data python

all: lib $(TOOLS)

lib: $(LIB)

src/%.o: src/%.cpp include/fsi_calc.hpp include/pp_fsi_calc.hpp
	$(CXX) $(CXXFLAGS) -fPIC -c $< -o $@

$(LIB): $(LIB_OBJS)
	ar rcs $@ $^

$(TOOLS): %: examples/%.cpp $(LIB)
	$(CXX) $(CXXFLAGS) $< $(LIB) -o $@

# ---------------------------------------------------------------- tests
tests/test_general: tests/test_general.cpp tests/rspace_reference.hpp $(LIB)
	$(CXX) $(CXXFLAGS) -Itests $< $(LIB) -o $@

tests/regression/make_baseline: tests/regression/make_baseline.cpp $(LIB)
	$(CXX) $(CXXFLAGS) $< $(LIB) -o $@

check: tests/test_general tests/regression/make_baseline
	./tests/regression/make_baseline > tests/regression/current_ppfsi.csv
	python3 tests/regression/compare_csv.py tests/regression/baseline_ppfsi.csv tests/regression/current_ppfsi.csv 1e-10
	./tests/test_general

test: test_pp
	./test_pp

# ---------------------------------------------------------------- fitter
fit_txt: examples/fit_txt.cpp $(LIB)
	@if [ -z "$(FIT_LIBS)" ]; then \
		echo "ERROR: fit_txt needs Minuit2: put root-config on PATH, or set MINUIT2_DIR=<standalone Minuit2>"; \
		exit 1; \
	fi
	$(CXX) $(CXXFLAGS) $(FIT_FLAGS) $< $(LIB) $(FIT_LIBS) -o $@

# ---------------------------------------------------------------- original ROOT examples
$(ROOT_TARGETS): %: examples/%.cpp $(LIB)
	@if [ -z "$(ROOT_CFLAGS)" ]; then \
		echo "ERROR: root-config not found in PATH. Load ROOT before building $@."; \
		exit 1; \
	fi
	$(CXX) $(CXXFLAGS) $(ROOT_CFLAGS) $< $(LIB) $(ROOT_LIBS) -o $@

root: $(ROOT_TARGETS) fit_txt

example_data: make_example_data make_example_data_general
	./make_example_data data/example_pp_correlation.txt
	./make_example_data_general data/example_pLambda_correlation.txt

# ---------------------------------------------------------------- Python module
python:
	python3 -m pip install --break-system-packages .

clean:
	rm -f src/*.o $(LIB) $(TOOLS) $(ROOT_TARGETS) fit_txt tests/test_general tests/regression/make_baseline \
	      tests/regression/current_ppfsi.csv fit_*.pdf fit_*_points.csv fit_*_curve.csv \
	      pp_fit_example.pdf pp_curves_root.pdf pp_curves.csv general_curves.csv \
	      pp_curves_matplotlib.pdf pp_curves_matplotlib.png
