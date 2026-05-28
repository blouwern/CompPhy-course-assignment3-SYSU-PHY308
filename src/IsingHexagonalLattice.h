#include <stdio.h>
#include <stdint.h>
#include <math.h>
#include <stdlib.h>

/*============================================================================
  Spin type (Ising: ±1) and grid (Lx × Lx rhombus)
  ============================================================================*/
typedef struct {
    int i, j;       /* lattice coordinates */
    int spin;       /* Ising spin ±1 */
} Point;
typedef Point** Grid;

/*============================================================================
  Simulation parameters
  ============================================================================*/
#define Lx       6               /* triangular lattice size (Lx × Lx rhombus) */
#define Nsites   (Lx * Lx)       /* total number of sites */
#define Nw       5000            /* warm-up exchange sweeps */
#define Np       50000           /* measurement exchange sweeps */
#define Nb       20              /* number of bins (jackknife) */
#define N0       10              /* measure every N0 exchange sweeps */
#define NT       101             /* number of temperatures */
#define NSWEEP   5               /* local Metropolis sweeps between exchanges */
#define J        1.0             /* coupling constant (J > 0: antiferromagnetic) */

#define FACTOR   1.0             /* optional prefactor (set to 1.0) */

/*============================================================================
  Grid iteration and neighbour access macros
  ============================================================================*/
#define grid_foreach(i, j)              \
    for (int i = 0; i < Lx; ++i)        \
        for (int j = 0; j < Lx; ++j)

/* index a neighbour at offset (di,dj) with toroidal PBC */
#define NB(i,j,di,dj)  grid[((i)+(di)+Lx)%Lx][((j)+(dj)+Lx)%Lx].spin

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
  Grid initialisation — random ±1 spins on each site
  ============================================================================*/
Grid hex_grid_rand() {
    int spin;
    Grid grid = calloc(Lx, sizeof(Point*));
    for(int i = 0; i < Lx; ++i) {
        grid[i] = calloc(Lx, sizeof(Point));
        for(int j = 0; j < Lx; ++j) {
            spin = (rand01() < 0.5) ? 1 : -1;
            grid[i][j] = (Point){i, j, spin};
        }
    }
    return grid;
}

/*============================================================================
  total_energy — Hamiltonian H = J * Σ_{⟨i,j⟩} S_i S_j  (J > 0: AF)

  Sums 3 of the 6 bond directions per site; each undirected bond is
  counted exactly once, so no division by 2 is needed.
  ============================================================================*/
double total_energy(Grid grid){
    double etot = 0.0;
    double ff = FACTOR * FACTOR;
    grid_foreach(i, j){
        double s0 = grid[i][j].spin;
        double s1 = NB(i, j, 1, 0);
        double s2 = NB(i, j, 0, 1);
        double s3 = NB(i, j, -1, 1);
        etot += J * ff * s0 * (s1 + s2 + s3);
    }
    return etot;
}

/*============================================================================
  delta_energy — ΔE when spin at (i,j) flips:  ΔE = -2·J·S_i · Σ_{j∈nn} S_j
  ============================================================================*/
double delta_energy(Grid grid, int i, int j){
    double ff = FACTOR * FACTOR;
    double s0 = grid[i][j].spin;
    double sum_nb =
        NB(i, j,  1,  0) + NB(i, j, -1,  0) +
        NB(i, j,  0,  1) + NB(i, j,  0, -1) +
        NB(i, j, -1,  1) + NB(i, j,  1, -1);
    return -2.0 * J * ff * s0 * sum_nb;
}

/*============================================================================
  mcmove — single Metropolis update: pick random site, propose spin flip,
  accept with probability min(1, exp(-ΔE/T)).
  ============================================================================*/
void mcmove(Grid grid, double* energy, double T)
{
    int i, j;
    double dE, r;

    i = rand_int(Lx);
    j = rand_int(Lx);
    dE = delta_energy(grid, i, j);
    r = rand01();

    if (dE <= 0.0 || r < exp(-dE / T)) {
        grid[i][j].spin = -grid[i][j].spin;
        *energy += dE;
    }
}

/*============================================================================
  mc_sweep — one MC sweep = Nsites single-spin flip attempts
  ============================================================================*/
void mc_sweep(Grid grid, double* energy, double T)
{
    for (int n = 0; n < Nsites; n++) {
        mcmove(grid, energy, T);
    }
}

/*============================================================================
  Replica exchange (parallel tempering)
  ============================================================================*/
void swap_grid_system(Grid gridA, Grid gridB, double *EA, double *EB)
{
    grid_foreach(i, j){
        int tmp = gridA[i][j].spin;
        gridA[i][j].spin = gridB[i][j].spin;
        gridB[i][j].spin = tmp;
    }
    double e_tmp;
    e_tmp = *EA;
    *EA = *EB;
    *EB = e_tmp;
}

int try_exchange(Grid gridA, Grid gridB, double* EA, double* EB, double TA, double TB)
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
double magnetization_uniform(Grid grid)
{
    double mz = 0.0;
    grid_foreach(i, j) {
        mz += FACTOR * grid[i][j].spin;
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
