CXX      := g++
CXXFLAGS := -O3 -std=c++17 -Wall -Wextra -Iinclude

ROOT_CFLAGS := $(shell root-config --cflags 2>/dev/null)
ROOT_LIBS   := $(shell root-config --libs 2>/dev/null) -lMinuit2

.PHONY: all clean test root

all: test_pp dump_pp_curves

src/pp_fsi_calc.o: src/pp_fsi_calc.cpp include/pp_fsi_calc.hpp
	$(CXX) $(CXXFLAGS) -c $< -o $@

test_pp: examples/test_pp.cpp src/pp_fsi_calc.o
	$(CXX) $(CXXFLAGS) $^ -o $@

dump_pp_curves: examples/dump_pp_curves.cpp src/pp_fsi_calc.o
	$(CXX) $(CXXFLAGS) $^ -o $@

fit_pp_root: examples/fit_pp_root.cpp src/pp_fsi_calc.o
	@if [ -z "$(ROOT_CFLAGS)" ]; then \
		echo "ERROR: root-config not found in PATH. Load ROOT before building fit_pp_root."; \
		exit 1; \
	fi
	$(CXX) $(CXXFLAGS) $(ROOT_CFLAGS) $^ $(ROOT_LIBS) -o $@

plot_pp_root: examples/plot_pp_root.cpp src/pp_fsi_calc.o
	@if [ -z "$(ROOT_CFLAGS)" ]; then \
		echo "ERROR: root-config not found in PATH. Load ROOT before building plot_pp_root."; \
		exit 1; \
	fi
	$(CXX) $(CXXFLAGS) $(ROOT_CFLAGS) $^ $(ROOT_LIBS) -o $@
  
fit_digitized_pp: examples/fit_digitized_pp.cpp src/pp_fsi_calc.o
	@if [ -z "$(ROOT_CFLAGS)" ]; then \
		echo "ERROR: root-config not found in PATH. Load ROOT before building fit_digitized_pp."; \
		exit 1; \
	fi
	$(CXX) $(CXXFLAGS) $(ROOT_CFLAGS) $^ $(ROOT_LIBS) -o $@

root: fit_pp_root plot_pp_root

test: test_pp
	./test_pp

clean:
	rm -f src/pp_fsi_calc.o test_pp dump_pp_curves fit_pp_root plot_pp_root \
	      pp_fit_example.pdf pp_curves_root.pdf pp_curves.csv pp_curves_matplotlib.pdf pp_curves_matplotlib.png
