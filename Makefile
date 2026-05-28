# Makefile for Parallel Tempering MCMC Simulations
# Triangular and Kagome lattices: Ising and Classical Heisenberg models

CC = gcc
CFLAGS = -O3 -march=native
LDFLAGS = -lm

# Source files
TRI_ISING_SRC = src/IsingHexagonalLattice.c
KAG_ISING_SRC = src/IsingKagomeLattice.c
TRI_HEIS_SRC = src/HeisenbergTriangleLattice.c
KAG_HEIS_SRC = src/HeisenbergKagomeLattice.c

# Executables
TRI_ISING_BIN = IsingHexaLattice_O3
KAG_ISING_BIN = IsingKagomeLattice_O3
TRI_HEIS_BIN = HeisenbergTriangle_O3
KAG_HEIS_BIN = HeisenbergKagome_O3

# Result files
TRI_ISING_RES = results_hexa_lattice.txt
KAG_ISING_RES = results_kagome_ising.txt
TRI_HEIS_RES = results_heisenberg_triangle.txt
KAG_HEIS_RES = results_heisenberg_kagome.txt

.PHONY: all clean run-all plots

all: $(TRI_ISING_BIN) $(KAG_ISING_BIN) $(TRI_HEIS_BIN) $(KAG_HEIS_BIN)

$(TRI_ISING_BIN): $(TRI_ISING_SRC) src/IsingHexagonalLattice.h
	$(CC) $(CFLAGS) -o $@ $(TRI_ISING_SRC) $(LDFLAGS)

$(KAG_ISING_BIN): $(KAG_ISING_SRC) src/IsingKagomeLattice.h
	$(CC) $(CFLAGS) -o $@ $(KAG_ISING_SRC) $(LDFLAGS)

$(TRI_HEIS_BIN): $(TRI_HEIS_SRC) src/HeisenbergTriangleLattice.h
	$(CC) $(CFLAGS) -o $@ $(TRI_HEIS_SRC) $(LDFLAGS)

$(KAG_HEIS_BIN): $(KAG_HEIS_SRC) src/HeisenbergKagomeLattice.h
	$(CC) $(CFLAGS) -o $@ $(KAG_HEIS_SRC) $(LDFLAGS)

# Run all simulations
run-all:
	@echo "=== Running Triangular Ising ==="
	./$(TRI_ISING_BIN)
	@echo "=== Running Kagome Ising ==="
	./$(KAG_ISING_BIN)
	@echo "=== Running Triangular Heisenberg ==="
	./$(TRI_HEIS_BIN)
	@echo "=== Running Kagome Heisenberg ==="
	./$(KAG_HEIS_BIN)

# Generate all plots
plots:
	python3 scripts/analyze_results.py $(TRI_ISING_RES) results_tri_ising
	python3 scripts/analyze_results.py $(KAG_ISING_RES) results_kagome_ising
	python3 scripts/analyze_results.py $(TRI_HEIS_RES) results_heisenberg_tri
	python3 scripts/analyze_results.py $(KAG_HEIS_RES) results_heisenberg_kagome
	python3 scripts/analyze_results.py --compare \
		$(TRI_ISING_RES) $(KAG_ISING_RES) \
		$(TRI_HEIS_RES) $(KAG_HEIS_RES)

clean:
	rm -f $(TRI_ISING_BIN) $(KAG_ISING_BIN) $(TRI_HEIS_BIN) $(KAG_HEIS_BIN)
