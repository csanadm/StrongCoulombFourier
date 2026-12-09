CXX      := g++
CXXFLAGS := -O3 -std=c++17 -Wall -Wextra -Iinclude

ROOT_CFLAGS := $(shell root-config --cflags 2>/dev/null)
ROOT_LIBS   := $(shell root-config --libs 2>/dev/null) -lMinuit2

ROOT_TARGETS := fit_txt_pp fit_pp_root plot_pp_root

.PHONY: all clean test root example_data

all: test_pp dump_pp_curves make_example_data

src/pp_fsi_calc.o: src/pp_fsi_calc.cpp include/pp_fsi_calc.hpp
	$(CXX) $(CXXFLAGS) -c $< -o $@

test_pp: examples/test_pp.cpp src/pp_fsi_calc.o
	$(CXX) $(CXXFLAGS) $^ -o $@

dump_pp_curves: examples/dump_pp_curves.cpp src/pp_fsi_calc.o
	$(CXX) $(CXXFLAGS) $^ -o $@

make_example_data: examples/make_example_data.cpp src/pp_fsi_calc.o
	$(CXX) $(CXXFLAGS) $^ -o $@

$(ROOT_TARGETS): %: examples/%.cpp src/pp_fsi_calc.o
	@if [ -z "$(ROOT_CFLAGS)" ]; then \
		echo "ERROR: root-config not found in PATH. Load ROOT before building $@."; \
		exit 1; \
	fi
	$(CXX) $(CXXFLAGS) $(ROOT_CFLAGS) $^ $(ROOT_LIBS) -o $@

root: $(ROOT_TARGETS)

test: test_pp
	./test_pp

example_data: make_example_data
	./make_example_data data/example_pp_correlation.txt

clean:
	rm -f src/pp_fsi_calc.o test_pp dump_pp_curves make_example_data $(ROOT_TARGETS) \
	      fit_txt_pp.pdf pp_fit_example.pdf pp_curves_root.pdf pp_curves.csv \
	      pp_curves_matplotlib.pdf pp_curves_matplotlib.png
