#include <stdio.h>
#include <stdint.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

/*============================================================================
  Spin3D — classical Heisenberg spin (3D unit vector)
  ============================================================================*/
typedef struct {
    double sx, sy, sz;
} Spin3D;

/*============================================================================
  Simulation parameters — Kagome lattice (Lx × Lx unit cells, 3 sublattices)
  ============================================================================*/
#define Lx       4               /* unit cells per side */
#define Nsites   (3 * Lx * Lx)   /* total number of sites */
#define Nw       5000            /* warm-up exchange sweeps */
#define Np       50000           /* measurement exchange sweeps */
#define Nb       20              /* number of bins (jackknife) */
#define N0       10              /* measure every N0 exchange sweeps */
#define NT       101             /* number of temperatures */
#define NSWEEP   5               /* local Metropolis sweeps between exchanges */
#define J        1.0             /* coupling constant (J > 0: antiferromagnetic) */
#define DELTA    0.4             /* Metropolis step size (spin perturbation amplitude) */

/*============================================================================
  Grid iteration macros
  ============================================================================*/
#define grid_foreach(i, j)              \
    for (int i = 0; i < Lx; ++i)        \
        for (int j = 0; j < Lx; ++j)

#define subl_foreach(a)                 \
    for (int a = 0; a < 3; ++a)

/*============================================================================
  PCG32 random number generator (permuted congruential generator, 32-bit)
  ============================================================================*/
static uint64_t pcg_state = 0x853c49e6748fea9bULL;
static uint64_t pcg_inc   = 0xda3e39cb94b95bdbULL;

uint32_t pcg32_random()
{
    uint64_t oldstate = pcg_state;
    pcg_state = oldstate * 6364136223846793005ULL + (pcg_inc | 1ULL);

    uint32_t xorshifted = (uint32_t)(((oldstate >> 18u) ^ oldstate) >> 27u);
    uint32_t rot        = (uint32_t)(oldstate >> 59u);

    return (xorshifted >> rot) | (xorshifted << ((~rot + 1u) & 31u));
}

void pcg32_srandom(uint64_t initstate, uint64_t initseq)
{
    pcg_state = 0U;
    pcg_inc   = (initseq << 1u) | 1u;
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
    uint32_t ubound   = (uint32_t)bound;
    uint32_t threshold = (~ubound + 1u) % ubound;

    for (;;) {
        uint32_t r = pcg32_random();
        if (r >= threshold) {
            return (int)(r % ubound);
        }
    }
}

/*============================================================================
  nb_vecsum — sum of the 4 neighbour spins for a given Kagome site

  Each Kagome site has exactly 4 nearest neighbours (see Kagome Ising
  header for the geometric construction).  The neighbour offsets are
  hard-coded per sublattice below.

  Sublattice 0 (horizontal-bond site):  N1=(i,j,2)  N2=(i,j-1,2)
                                        N3=(i,j,1)  N4=(i-1,j+1,1)

  Sublattice 1 (60°-bond site):         N1=(i,j,0)  N2=(i+1,j-1,0)
                                        N3=(i,j,2)  N4=(i-1,j,2)

  Sublattice 2 (120°-bond site):        N1=(i,j,0)  N2=(i,j+1,0)
                                        N3=(i,j,1)  N4=(i+1,j,1)
  ============================================================================*/
static inline void nb_vecsum(Spin3D (*g)[Lx][3],
                             int i, int j, int a,
                             Spin3D *sum)
{
    switch (a) {
    case 0: {
        int jm1 = (j - 1 + Lx) % Lx;
        int im1 = (i - 1 + Lx) % Lx;
        int jp1 = (j + 1) % Lx;
        sum->sx = g[i][j][2].sx    + g[i][jm1][2].sx
                + g[i][j][1].sx    + g[im1][jp1][1].sx;
        sum->sy = g[i][j][2].sy    + g[i][jm1][2].sy
                + g[i][j][1].sy    + g[im1][jp1][1].sy;
        sum->sz = g[i][j][2].sz    + g[i][jm1][2].sz
                + g[i][j][1].sz    + g[im1][jp1][1].sz;
        break;
    }
    case 1: {
        int ip1 = (i + 1) % Lx;
        int jm1 = (j - 1 + Lx) % Lx;
        int im1 = (i - 1 + Lx) % Lx;
        sum->sx = g[i][j][0].sx    + g[ip1][jm1][0].sx
                + g[i][j][2].sx    + g[im1][j][2].sx;
        sum->sy = g[i][j][0].sy    + g[ip1][jm1][0].sy
                + g[i][j][2].sy    + g[im1][j][2].sy;
        sum->sz = g[i][j][0].sz    + g[ip1][jm1][0].sz
                + g[i][j][2].sz    + g[im1][j][2].sz;
        break;
    }
    case 2: {
        int jp1 = (j + 1) % Lx;
        int ip1 = (i + 1) % Lx;
        sum->sx = g[i][j][0].sx    + g[i][jp1][0].sx
                + g[i][j][1].sx    + g[ip1][j][1].sx;
        sum->sy = g[i][j][0].sy    + g[i][jp1][0].sy
                + g[i][j][1].sy    + g[ip1][j][1].sy;
        sum->sz = g[i][j][0].sz    + g[i][jp1][0].sz
                + g[i][j][1].sz    + g[ip1][j][1].sz;
        break;
    }
    }
}

/*============================================================================
  Grid initialisation — random unit vectors (Marsaglia rejection, uniform on S²)
  Returns pointer to contiguous 3D array Spin3D[Lx][Lx][3].
  ============================================================================*/
Spin3D (*init_grid_rand(void))[Lx][3]
{
    Spin3D (*grid)[Lx][3] = malloc(sizeof(Spin3D[Lx][3]) * Lx);
    if (!grid) {
        fprintf(stderr, "Error: malloc failed in init_grid_rand\n");
        exit(1);
    }

    grid_foreach(i, j) {
        subl_foreach(a) {
            double x, y, z, r2;
            do {
                x = 2.0 * rand01() - 1.0;
                y = 2.0 * rand01() - 1.0;
                z = 2.0 * rand01() - 1.0;
                r2 = x * x + y * y + z * z;
            } while (r2 > 1.0 || r2 < 1e-12);

            double r = sqrt(r2);
            grid[i][j][a].sx = x / r;
            grid[i][j][a].sy = y / r;
            grid[i][j][a].sz = z / r;
        }
    }
    return grid;
}

/*============================================================================
  total_energy — Hamiltonian H = J * Σ_{⟨i,j⟩} S_i·S_j  (J > 0: AF)

  Iterates all sites × all 4 neighbours, then divides by 2 because each
  undirected bond is counted twice (once from each endpoint).
  ============================================================================*/
double total_energy(Spin3D (*grid)[Lx][3])
{
    double etot = 0.0;

    grid_foreach(i, j) {
        subl_foreach(a) {
            Spin3D nb;
            nb_vecsum(grid, i, j, a, &nb);

            Spin3D si = grid[i][j][a];
            etot += J * (si.sx * nb.sx + si.sy * nb.sy + si.sz * nb.sz);
        }
    }
    return etot / 2.0;
}

/*============================================================================
  delta_energy — ΔE = J·(S_trial - S_cur) · Σ_{j∈nn} S_j
  ============================================================================*/
double delta_energy(Spin3D (*grid)[Lx][3],
                    int i, int j, int a,
                    Spin3D trial)
{
    Spin3D nb;
    nb_vecsum(grid, i, j, a, &nb);

    Spin3D cur = grid[i][j][a];
    double dsx = trial.sx - cur.sx;
    double dsy = trial.sy - cur.sy;
    double dsz = trial.sz - cur.sz;

    return J * (dsx * nb.sx + dsy * nb.sy + dsz * nb.sz);
}

/*============================================================================
  mcmove — single Metropolis update for Heisenberg spins on Kagome lattice:
    1. pick random site (i,j,a)
    2. generate trial spin by small random perturbation + renormalise
    3. accept with probability min(1, exp(-ΔE/T))
  ============================================================================*/
void mcmove(Spin3D (*grid)[Lx][3], double *energy, double T)
{
    int i = rand_int(Lx);
    int j = rand_int(Lx);
    int a = rand_int(3);

    Spin3D cur = grid[i][j][a];

    /* random perturbation */
    double rx = (2.0 * rand01() - 1.0) * DELTA;
    double ry = (2.0 * rand01() - 1.0) * DELTA;
    double rz = (2.0 * rand01() - 1.0) * DELTA;

    double tx = cur.sx + rx;
    double ty = cur.sy + ry;
    double tz = cur.sz + rz;
    double norm = sqrt(tx * tx + ty * ty + tz * tz);

    Spin3D trial;
    trial.sx = tx / norm;
    trial.sy = ty / norm;
    trial.sz = tz / norm;

    double dE = delta_energy(grid, i, j, a, trial);

    if (dE <= 0.0 || rand01() < exp(-dE / T)) {
        grid[i][j][a] = trial;
        *energy += dE;
    }
}

/*============================================================================
  mc_sweep — one MC sweep = Nsites single-spin perturbation attempts
  ============================================================================*/
void mc_sweep(Spin3D (*grid)[Lx][3], double *energy, double T)
{
    for (int n = 0; n < Nsites; n++) {
        mcmove(grid, energy, T);
    }
}

/*============================================================================
  Replica exchange (parallel tempering) — uses memcpy for contiguous blocks
  ============================================================================*/
void swap_grid_system(Spin3D (*gridA)[Lx][3],
                      Spin3D (*gridB)[Lx][3],
                      double *EA, double *EB)
{
    Spin3D tmp[Lx][Lx][3];
    memcpy(tmp,    gridA, sizeof(tmp));
    memcpy(gridA,  gridB, sizeof(tmp));
    memcpy(gridB,  tmp,   sizeof(tmp));

    double e_tmp = *EA;
    *EA = *EB;
    *EB = e_tmp;
}

int try_exchange(Spin3D (*gridA)[Lx][3],
                 Spin3D (*gridB)[Lx][3],
                 double *EA, double *EB,
                 double TA, double TB)
{
    double betaA = 1.0 / TA;
    double betaB = 1.0 / TB;

    double delta = (betaA - betaB) * ((*EA) - (*EB));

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
double magnetization_uniform(Spin3D (*grid)[Lx][3])
{
    double mx = 0.0, my = 0.0, mz = 0.0;
    grid_foreach(i, j) {
        subl_foreach(a) {
            mx += grid[i][j][a].sx;
            my += grid[i][j][a].sy;
            mz += grid[i][j][a].sz;
        }
    }
    return sqrt(mx * mx + my * my + mz * mz) / (double)Nsites;
}

/*============================================================================
  Jackknife error estimation over Nb bins
  ============================================================================*/
void computeAverageError(double vBin[], double *vMean, double *vError)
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
