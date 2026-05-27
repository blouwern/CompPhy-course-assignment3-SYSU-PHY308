#include <stdio.h>
#include <stdint.h>
#include <math.h>
#include <stdlib.h>

typedef struct{
    int axis1;
    int axis2;
    int spin;
} Point;
typedef Point** Grid;

/*========================
  Parameters
========================*/
#define Lx 6				/* hexagonal lattice size */
#define Nw 2000              /* warm-up exchange sweeps */
#define Np 20000             /* measurement exchange sweeps */
#define Nb 20                /* number of bins */
#define N0 10                 /* measure every N0 exchange sweeps */

#define NT 101                /* number of temperatures */
#define NSWEEP 5             /* local Metropolis sweeps between exchanges */

#define J 1.0
#define FACTOR 1.0
#define grid_foreach(i1, i2)        		\
    for(int i1 = 0; i1 < Lx; ++i1)          \
    for(int i2 = 0; i2 < Lx - i1; ++i2)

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
  hexagonal grid initialization
========================*/
Grid hex_grid_rand() {
    int spin;
    Grid grid = calloc(Lx, sizeof(Point*));
    for(int i1 = 0; i1 < Lx; ++i1) {
        grid[i1] = calloc(Lx - i1, sizeof(Point));
        for(int i2 = 0; i2 < Lx - i1; ++i2) {
            spin = (rand01() < 0.5) ? 1 : -1;
            grid[i1][i2] = (Point){i1, i2, spin};
        }
    }
    return grid;
}

/*========================
  Utilities: periodic boundary condition
========================*/
int pbc(int i){
    while(i >= Lx) i-=Lx;
    while(i < 0) i+=Lx;
    return i;
}

/*========================
  Energy
========================*/
double total_energy(Grid grid){
    double etot = .0;
    double ff = FACTOR * FACTOR;
    grid_foreach(i1, i2){
        double spin0 = grid[i1][i2].spin;
        double spin1 = grid[pbc(i1 + 1)][i2].spin;
        double spin2 = grid[i1][pbc(i2 + 1)].spin;
        double spin3 = grid[pbc(i1 - 1)][pbc(i2 + 1)].spin;
        etot += J * ff * spin0 * (spin1 + spin2 + spin3);
    }
    return etot;
}

double delta_energy(Grid grid, int i1, int i2){
    double d_E = .0;
    double ff = FACTOR * FACTOR;
    grid_foreach(i1, i2){
        double spin0 = grid[i1][i2].spin;
        double spin_p1 = grid[pbc(i1 + 1)][i2].spin;
        double spin_m1 = grid[pbc(i1 - 1)][i2].spin;
        double spin_p2 = grid[i1][pbc(i2 + 1)].spin;
        double spin_m2 = grid[i1][pbc(i2 - 1)].spin;
        double spin_p12 = grid[pbc(i1 - 1)][pbc(i2 + 1)].spin;
        double spin_m12 = grid[pbc(i1 + 1)][pbc(i2 - 1)].spin;
        d_E += -2 * J * ff * spin0 * (spin_p1 + spin_m1 + spin_p2 + spin_m2 + spin_p12 + spin_m12);
    }
}

/*========================
  One local Metropolis move
========================*/
void mcmove(Grid grid, double* energy, double T)
{
    int i1, i2;
    double dE, r;

    i1 = rand_int(Lx);
    i2 = rand_int(Lx);
    dE = delta_energy(grid, i1, i2);
    r = rand01();

    if (dE <= 0.0 || r < exp(-dE / T)) {
        grid[i1][i2].spin = -grid[i1][i2].spin;
        *energy += dE;
    }
}

/* one MC sweep = Lx single-spin attempts */
void mc_sweep(Grid grid, double* energy, double T)
{
    grid_foreach(i1, i2){
        mcmove(grid, energy, T);
    }
}

/*========================
  Replica exchange
========================*/
void swap_grid_system(Grid gridA, Grid gridB, double *EA, double *EB)
{
    grid_foreach(i1, i2){
        // integer swap by bit-wise xor
        gridA[i1][i2].spin ^= gridB[i1][i2].spin;
        gridB[i1][i2].spin ^= gridA[i1][i2].spin;
        gridA[i1][i2].spin ^= gridB[i1][i2].spin;
    }
    double e_tmp;
    e_tmp = *EA;
    *EA = *EB;
    *EB = e_tmp;
}

int try_exchange(Grid gridA, Grid gridB, double* EA, double* EB, double TA, double TB)
{
    double betaA, betaB, prob, r, delta;

    betaA = 1.0 / TA;
    betaB = 1.0 / TB;

    delta = (betaA - betaB) * ((*EA) - (*EB));

    if (delta >= 0.0) {
        swap_grid_system(gridA, gridB, EA, EB);
        return 1;
    }

    prob = exp(delta);
    r = rand01();

    if (r < prob) {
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
    int npts;
    grid_foreach(i1, i2){
        mz += FACTOR * grid[i1][i2].spin;
        ++npts;
    }
    return mz / (double)npts;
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

