#include <stdio.h>
#include <stdint.h>
#include <math.h>
#include <stdlib.h>

/*============================================================================
  Spin3D — classical Heisenberg spin (3D unit vector) and grid type
  ============================================================================*/
typedef struct {
    double sx, sy, sz;
} Spin3D;
typedef Spin3D** HeisGrid;

/*============================================================================
  Simulation parameters — triangular lattice (Lx × Lx rhombus)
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
#define DELTA    0.4             /* Metropolis step size (spin perturbation amplitude) */

#define FACTOR   1.0             /* optional prefactor (set to 1.0) */
#define PI       3.14159265358979323846

/*============================================================================
  Grid iteration and neighbour access macros
  ============================================================================*/
#define grid_foreach(i, j)              \
    for (int i = 0; i < Lx; ++i)        \
        for (int j = 0; j < Lx; ++j)

/* index a neighbour at offset (di,dj) with toroidal PBC */
#define NB(i,j,di,dj)  grid[((i)+(di)+Lx)%Lx][((j)+(dj)+Lx)%Lx]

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
  Grid initialisation — random unit vectors (uniform on S²)
  ============================================================================*/
HeisGrid hex_grid_rand()
{
    HeisGrid grid = calloc(Lx, sizeof(Spin3D*));
    for (int i = 0; i < Lx; i++) {
        grid[i] = calloc(Lx, sizeof(Spin3D));
        for (int j = 0; j < Lx; j++) {
            double theta = 2.0 * PI * rand01();
            double phi   = acos(2.0 * rand01() - 1.0);
            grid[i][j].sx = sin(phi) * cos(theta);
            grid[i][j].sy = sin(phi) * sin(theta);
            grid[i][j].sz = cos(phi);
        }
    }
    return grid;
}

/*============================================================================
  total_energy — Hamiltonian H = J * Σ_{⟨i,j⟩} S_i·S_j  (J > 0: AF)

  Sums 3 of the 6 bond directions per site; each undirected bond is
  counted exactly once (no division by 2 needed).
  ============================================================================*/
double total_energy(HeisGrid grid)
{
    double etot = 0.0;
    double ff = FACTOR * FACTOR;
    grid_foreach(i, j) {
        Spin3D s0 = grid[i][j];
        Spin3D s1 = NB(i, j, 1, 0);
        Spin3D s2 = NB(i, j, 0, 1);
        Spin3D s3 = NB(i, j, -1, 1);
        etot += J * ff * (s0.sx * (s1.sx + s2.sx + s3.sx) +
                          s0.sy * (s1.sy + s2.sy + s3.sy) +
                          s0.sz * (s1.sz + s2.sz + s3.sz));
    }
    return etot;
}

/*============================================================================
  delta_energy — ΔE = J·(S_trial - S_cur) · Σ_{j∈nn} S_j
  ============================================================================*/
double delta_energy(HeisGrid grid, int i, int j, Spin3D trial)
{
    Spin3D s0 = grid[i][j];
    double ff = FACTOR * FACTOR;

    Spin3D n1 = NB(i, j,  1,  0);
    Spin3D n2 = NB(i, j, -1,  0);
    Spin3D n3 = NB(i, j,  0,  1);
    Spin3D n4 = NB(i, j,  0, -1);
    Spin3D n5 = NB(i, j, -1,  1);
    Spin3D n6 = NB(i, j,  1, -1);

    double sum_sx = n1.sx + n2.sx + n3.sx + n4.sx + n5.sx + n6.sx;
    double sum_sy = n1.sy + n2.sy + n3.sy + n4.sy + n5.sy + n6.sy;
    double sum_sz = n1.sz + n2.sz + n3.sz + n4.sz + n5.sz + n6.sz;

    return J * ff * ((trial.sx - s0.sx) * sum_sx +
                     (trial.sy - s0.sy) * sum_sy +
                     (trial.sz - s0.sz) * sum_sz);
}

/*============================================================================
  mcmove — single Metropolis update for Heisenberg spins:
    1. pick random site
    2. generate trial spin by small random perturbation + renormalise
    3. accept with probability min(1, exp(-ΔE/T))
  ============================================================================*/
void mcmove(HeisGrid grid, double* energy, double T)
{
    int i, j;

    i = rand_int(Lx);
    j = rand_int(Lx);

    Spin3D s0 = grid[i][j];

    /* generate small random perturbation */
    double rx = DELTA * (2.0 * rand01() - 1.0);
    double ry = DELTA * (2.0 * rand01() - 1.0);
    double rz = DELTA * (2.0 * rand01() - 1.0);

    double sx_new = s0.sx + rx;
    double sy_new = s0.sy + ry;
    double sz_new = s0.sz + rz;
    double norm = sqrt(sx_new * sx_new + sy_new * sy_new + sz_new * sz_new);

    Spin3D trial;
    trial.sx = sx_new / norm;
    trial.sy = sy_new / norm;
    trial.sz = sz_new / norm;

    double dE = delta_energy(grid, i, j, trial);
    double r = rand01();

    if (dE <= 0.0 || r < exp(-dE / T)) {
        grid[i][j] = trial;
        *energy += dE;
    }
}

/*============================================================================
  mc_sweep — one MC sweep = Nsites single-spin perturbation attempts
  ============================================================================*/
void mc_sweep(HeisGrid grid, double* energy, double T)
{
    for (int n = 0; n < Nsites; n++) {
        mcmove(grid, energy, T);
    }
}

/*============================================================================
  Replica exchange (parallel tempering)
  ============================================================================*/
void swap_grid_system(HeisGrid gridA, HeisGrid gridB, double *EA, double *EB)
{
    grid_foreach(i, j) {
        Spin3D tmp = gridA[i][j];
        gridA[i][j] = gridB[i][j];
        gridB[i][j] = tmp;
    }
    double e_tmp;
    e_tmp = *EA;
    *EA = *EB;
    *EB = e_tmp;
}

int try_exchange(HeisGrid gridA, HeisGrid gridB, double* EA, double* EB,
                 double TA, double TB)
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
  Observable — magnetisation per site (magnitude of 3D vector sum / N)
    m = | Σ_i S_i | / Nsites
  ============================================================================*/
double magnetization_uniform(HeisGrid grid)
{
    double sum_sx = 0.0, sum_sy = 0.0, sum_sz = 0.0;
    grid_foreach(i, j) {
        sum_sx += FACTOR * grid[i][j].sx;
        sum_sy += FACTOR * grid[i][j].sy;
        sum_sz += FACTOR * grid[i][j].sz;
    }
    double mag = sqrt(sum_sx * sum_sx + sum_sy * sum_sy + sum_sz * sum_sz);
    return mag / (double)Nsites;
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
