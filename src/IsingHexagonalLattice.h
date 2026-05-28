#include <stdio.h>
#include <stdint.h>
#include <math.h>
#include <stdlib.h>

typedef struct{
    int i;
    int j;
    int spin;
} Point;
typedef Point** Grid;

/*========================
  Parameters
========================*/
#define Lx 6                  /* triangular lattice size (Lx x Lx rhombus) */
#define Nsites (Lx * Lx)      /* total number of sites = 36 */

#define Nw 5000               /* warm-up exchange sweeps */
#define Np 50000              /* measurement exchange sweeps */
#define Nb 20                 /* number of bins */
#define N0 10                 /* measure every N0 exchange sweeps */

#define NT 101                /* number of temperatures */
#define NSWEEP 5              /* local Metropolis sweeps between exchanges */

#define J 1.0                 /* antiferromagnetic coupling */
#define FACTOR 1.0

#define grid_foreach(i, j)              \
    for(int i = 0; i < Lx; ++i)         \
    for(int j = 0; j < Lx; ++j)

/* macro for 6 neighbours on triangular lattice with toroidal PBC */
#define NB(i,j,di,dj)  grid[((i)+(di)+Lx)%Lx][((j)+(dj)+Lx)%Lx].spin

/*========================
  PCG32 random generator
========================*/
static uint64_t pcg_state = 0x853c49e6748fea9bULL;
static uint64_t pcg_inc = 0xda3e39cb94b95bdbULL;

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

/*========================
  triangular lattice initialization (Lx x Lx rhombus)
========================*/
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

/*========================
  Energy: H = J * sum_{<a,b>} S_a S_b   (antiferromagnetic J>0)
  total_energy sums 3 of 6 bond directions;
  each undirected bond is counted exactly once.
========================*/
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

/* energy change if spin at (i,j) is flipped */
double delta_energy(Grid grid, int i, int j){
    double ff = FACTOR * FACTOR;
    double s0 = grid[i][j].spin;
    double sum_nb =
        NB(i, j,  1,  0) + NB(i, j, -1,  0) +
        NB(i, j,  0,  1) + NB(i, j,  0, -1) +
        NB(i, j, -1,  1) + NB(i, j,  1, -1);
    return -2.0 * J * ff * s0 * sum_nb;
}

/*========================
  One local Metropolis move
========================*/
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

/* one MC sweep = Nsites single-spin attempts */
void mc_sweep(Grid grid, double* energy, double T)
{
    for (int n = 0; n < Nsites; n++) {
        mcmove(grid, energy, T);
    }
}

/*========================
  Replica exchange
========================*/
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

/*========================
  Observables
========================*/
double magnetization_uniform(Grid grid)
{
    double mz = 0.0;
    grid_foreach(i, j){
        mz += FACTOR * grid[i][j].spin;
    }
    return mz / (double)Nsites;
}

/*========================
  Jackknife over bins
========================*/
void computeAverageError(double vBin[], double* vMean, double* vError)
{
    int i;
    double sum, avg, err;

    sum = 0.0;
    for (i = 0; i < Nb; i++) sum += vBin[i];
    *vMean = sum / (double)Nb;

    err = 0.0;
    for (i = 0; i < Nb; i++) {
        avg = (Nb * (*vMean) - vBin[i]) / (double)(Nb - 1);
        err += (avg - (*vMean)) * (avg - (*vMean));
    }

    *vError = sqrt((Nb - 1.0) * err / (double)Nb);
}
