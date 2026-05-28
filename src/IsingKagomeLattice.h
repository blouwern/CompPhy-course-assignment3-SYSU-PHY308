#include <stdio.h>
#include <stdint.h>
#include <math.h>
#include <stdlib.h>

/*============================================================================
  Simulation parameters — Kagome lattice (Lx × Lx unit cells, 3 sublattices)
  ============================================================================*/
#define Lx       4               /* unit cells per side */
#define Nsites   (3 * Lx * Lx)   /* total number of sites */
#define Nsublat  3               /* sublattices per unit cell */
#define Nw       5000            /* warm-up exchange sweeps */
#define Np       50000           /* measurement exchange sweeps */
#define Nb       20              /* number of bins (jackknife) */
#define N0       10              /* measure every N0 exchange sweeps */
#define NT       101             /* number of temperatures */
#define NSWEEP   5               /* local Metropolis sweeps between exchanges */
#define J        1.0             /* coupling constant (J > 0: antiferromagnetic) */

#define FACTOR   1.0             /* optional prefactor (set to 1.0) */

/*============================================================================
  Grid iteration macros
  ============================================================================*/
#define grid_foreach(i, j, a)               \
    for (int i = 0; i < Lx; ++i)            \
        for (int j = 0; j < Lx; ++j)        \
            for (int a = 0; a < 3; ++a)

/*============================================================================
  Kagome nearest-neighbour offset table   nbr[a][n][c]
    a = sublattice {0,1,2}
    n = neighbour index {0,1,2,3}
    c = component: 0→di (row offset), 1→dj (col offset), 2→da (target sublattice)

  PBC applied as  (i + di + Lx) % Lx,  (j + dj + Lx) % Lx.

  Each Kagome site sits at the midpoint of a bond of the parent triangular
  lattice.  Two Kagome sites are neighbours iff their parent bonds share a
  vertex.  This yields exactly 4 neighbours per site (same-sublattice sites
  are never neighbours — parallel bonds never share a vertex).

  Sublattice 0 — horizontal bond (1,0) from (i,j):
    N0: same cell, sub-2   N1: row below, sub-2
    N2: same cell, sub-1   N3: up-left cell, sub-1
        → (0,0,2), (0,-1,2), (0,0,1), (-1,1,1)

  Sublattice 1 — 60° bond (0,1) from (i,j):
    N0: same cell, sub-0   N1: down-right cell, sub-0
    N2: same cell, sub-2   N3: left cell, sub-2
        → (0,0,0), (1,-1,0), (0,0,2), (-1,0,2)

  Sublattice 2 — 120° bond (-1,1) from (i,j):
    N0: same cell, sub-0   N1: row above, sub-0
    N2: same cell, sub-1   N3: right cell, sub-1
        → (0,0,0), (0,1,0), (0,0,1), (1,0,1)
  ============================================================================*/
static const int nbr_kagome[3][4][3] = {
    /* Sublattice 0 */
    {{ 0,  0, 2},
     { 0, -1, 2},
     { 0,  0, 1},
     {-1,  1, 1}},
    /* Sublattice 1 */
    {{ 0,  0, 0},
     { 1, -1, 0},
     { 0,  0, 2},
     {-1,  0, 2}},
    /* Sublattice 2 */
    {{ 0,  0, 0},
     { 0,  1, 0},
     { 0,  0, 1},
     { 1,  0, 1}}
};

/*============================================================================
  Kagome grid type — pointer to Lx contiguous blocks of int[Lx][3]
    grid[i]      → int[Lx][3]       (row of unit cells)
    grid[i][j]   → int[3]           (one unit cell's 3 sublattice spins)
    grid[i][j][a] → int             (Ising spin  ±1)
  ============================================================================*/
typedef int (*KagomeGrid)[Lx][3];

/*============================================================================
  PCG32 random number generator (permuted congruential generator, 32-bit)
  ============================================================================*/
static uint64_t pcg_state = 0x853c49e6748fea9bULL;
static uint64_t pcg_inc   = 0xda3e39cb94b95bdbULL;

uint32_t pcg32_random()
{
    uint64_t oldstate;
    uint32_t xorshifted, rot;

    oldstate = pcg_state;
    pcg_state = oldstate * 6364136223846793005ULL + (pcg_inc | 1ULL);

    xorshifted = (uint32_t)(((oldstate >> 18u) ^ oldstate) >> 27u);
    rot = (uint32_t)(oldstate >> 59u);

    return (xorshifted >> rot) | (xorshifted << ((~rot + 1u) & 31u));
}

void pcg32_srandom(uint64_t initstate, uint64_t initseq)
{
    pcg_state = 0U;
    pcg_inc = (initseq << 1u) | 1u;
    pcg32_random();
    pcg_state += initstate;
    pcg32_random();
}

/* uniform random number in [0,1) */
double rand01()
{
    return ldexp((double)pcg32_random(), -32);
}

/* uniform integer in [0, bound-1], unbiased */
int rand_int(int bound)
{
    uint32_t threshold, r;
    uint32_t ubound;

    ubound = (uint32_t)bound;
    threshold = (~ubound + 1u) % ubound;

    for (;;) {
        r = pcg32_random();
        if (r >= threshold) {
            return (int)(r % ubound);
        }
    }
}

/*============================================================================
  Grid initialisation — random ±1 spins on each of the 3 sublattices
  ============================================================================*/
KagomeGrid kagome_grid_rand()
{
    KagomeGrid grid = calloc(Lx, sizeof(int[Lx][3]));
    if (grid == NULL) {
        fprintf(stderr, "Error: calloc failed for KagomeGrid\n");
        exit(1);
    }
    for (int i = 0; i < Lx; ++i) {
        for (int j = 0; j < Lx; ++j) {
            for (int a = 0; a < 3; ++a) {
                grid[i][j][a] = (rand01() < 0.5) ? 1 : -1;
            }
        }
    }
    return grid;
}

/*============================================================================
  total_energy — Hamiltonian H = J * Σ_{⟨i,j⟩} S_i S_j  (J > 0: AF)

  Iterates all sites × all 4 neighbours, then divides by 2 because each
  undirected bond is counted twice (once from each endpoint).
  ============================================================================*/
double total_energy(KagomeGrid grid)
{
    double etot = 0.0;
    double ff = FACTOR * FACTOR;

    for (int i = 0; i < Lx; ++i) {
        for (int j = 0; j < Lx; ++j) {
            for (int a = 0; a < 3; ++a) {
                double s0 = (double)grid[i][j][a];
                for (int n = 0; n < 4; ++n) {
                    int ni = (i + nbr_kagome[a][n][0] + Lx) % Lx;
                    int nj = (j + nbr_kagome[a][n][1] + Lx) % Lx;
                    int na = nbr_kagome[a][n][2];
                    etot += J * ff * s0 * (double)grid[ni][nj][na];
                }
            }
        }
    }
    return etot / 2.0;
}

/*============================================================================
  delta_energy — ΔE when spin at (i,j,a) flips:  ΔE = -2·J·S_i · Σ_{j∈nn} S_j
  ============================================================================*/
double delta_energy(KagomeGrid grid, int i, int j, int a)
{
    double ff = FACTOR * FACTOR;
    double s0 = (double)grid[i][j][a];
    double sum_nb = 0.0;

    for (int n = 0; n < 4; ++n) {
        int ni = (i + nbr_kagome[a][n][0] + Lx) % Lx;
        int nj = (j + nbr_kagome[a][n][1] + Lx) % Lx;
        int na = nbr_kagome[a][n][2];
        sum_nb += (double)grid[ni][nj][na];
    }

    return -2.0 * J * ff * s0 * sum_nb;
}

/*============================================================================
  mcmove — single Metropolis update: pick random site, propose spin flip,
  accept with probability min(1, exp(-ΔE/T)).
  ============================================================================*/
void mcmove(KagomeGrid grid, double* energy, double T)
{
    int i, j, a;
    double dE, r;

    i = rand_int(Lx);
    j = rand_int(Lx);
    a = rand_int(3);

    dE = delta_energy(grid, i, j, a);
    r = rand01();

    if (dE <= 0.0 || r < exp(-dE / T)) {
        grid[i][j][a] = -grid[i][j][a];
        *energy += dE;
    }
}

/*============================================================================
  mc_sweep — one MC sweep = Nsites single-spin flip attempts
  ============================================================================*/
void mc_sweep(KagomeGrid grid, double* energy, double T)
{
    for (int n = 0; n < Nsites; n++) {
        mcmove(grid, energy, T);
    }
}

/*============================================================================
  Replica exchange (parallel tempering)
  ============================================================================*/
void swap_grid_system(KagomeGrid gridA, KagomeGrid gridB, double *EA, double *EB)
{
    for (int i = 0; i < Lx; ++i) {
        for (int j = 0; j < Lx; ++j) {
            for (int a = 0; a < 3; ++a) {
                int tmp = gridA[i][j][a];
                gridA[i][j][a] = gridB[i][j][a];
                gridB[i][j][a] = tmp;
            }
        }
    }
    double e_tmp = *EA;
    *EA = *EB;
    *EB = e_tmp;
}

int try_exchange(KagomeGrid gridA, KagomeGrid gridB,
                 double* EA, double* EB, double TA, double TB)
{
    double betaA, betaB, delta;

    betaA = 1.0 / TA;
    betaB = 1.0 / TB;

    delta = (betaA - betaB) * ((*EA) - (*EB));

    if (delta >= 0.0) {
        swap_grid_system(gridA, gridB, EA, EB);
        return 1;
    }

    if (rand01() < exp(delta)) {
        swap_grid_system(gridA, gridB, EA, EB);
        return 1;
    }

    return 0;
}

/*============================================================================
  Observable — uniform magnetisation per site:  m = (1/N) · Σ_i S_i
  ============================================================================*/
double magnetization_uniform(KagomeGrid grid)
{
    double mz = 0.0;
    grid_foreach(i, j, a) {
        mz += FACTOR * (double)grid[i][j][a];
    }
    return mz / (double)Nsites;
}

/*============================================================================
  Jackknife error estimation over Nb bins
  ============================================================================*/
void computeAverageError(double vBin[], double* vMean, double* vError)
{
    double sum = 0.0;
    for (int i = 0; i < Nb; i++) sum += vBin[i];
    *vMean = sum / (double)Nb;

    double err = 0.0;
    for (int i = 0; i < Nb; i++) {
        double avg = (Nb * (*vMean) - vBin[i]) / (double)(Nb - 1);
        err += (avg - *vMean) * (avg - *vMean);
    }
    *vError = sqrt((Nb - 1.0) * err / (double)Nb);
}
