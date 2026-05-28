#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <stdint.h>
#include <time.h>

/*========================
  PCG32 random generator
========================*/
static uint64_t pcg_state = 0x853c49e6748fea9bULL;
static uint64_t pcg_inc = 0xda3e39cb94b95bdbULL;

uint32_t pcg32_random()
{
    uint64_t oldstate;
    uint32_t xorshifted, rot;
    uint32_t shift;

    oldstate = pcg_state;
    pcg_state = oldstate * 6364136223846793005ULL + (pcg_inc | 1ULL);

    xorshifted = (uint32_t)(((oldstate >> 18u) ^ oldstate) >> 27u);
    rot = (uint32_t)(oldstate >> 59u);
    shift = (32u - rot) & 31u;

    return (xorshifted >> rot) | (xorshifted << shift);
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
    threshold = (0u - ubound) % ubound;

    for (;;) {
        r = pcg32_random();
        if (r >= threshold) {
            return (int)(r % ubound);
        }
    }
}

/*========================
  Parameters
========================*/
#define Lx 16
#define Nw 2000              /* warm-up exchange sweeps */
#define Np 20000             /* measurement exchange sweeps */
#define Nb 20                /* number of bins */
#define N0 10                 /* measure every N0 exchange sweeps */

#define NT 101                /* number of temperatures */
#define NSWEEP 5             /* local Metropolis sweeps between exchanges */

double J1 = 1.0;
double J2 = 1.0;

/* fac = 1.0  -> S = +-1
   fac = 0.5  -> S = +-1/2 */
double fac = 1.0;

/*========================
  Utilities
========================*/
int pbc(int i)
{
    while (i < 0)  i += Lx;
    while (i >= Lx) i -= Lx;
    return i;
}

double sign_stag(int j)
{
    if (j % 2 == 0) return 1.0;
    else return -1.0;
}

double sign_p4_even(int j)
{
    if ((j / 2) % 2 == 0) return 1.0;
    else return -1.0;
}

double sign_p4_odd(int j)
{
    if (((j - 1) / 2) % 2 == 0) return 1.0;
    else return -1.0;
}

/*========================
  Initialization
========================*/
void initialize(int spin[])
{
    int i;
    for (i = 0; i < Lx; i++) {
        spin[i] = (rand01() < 0.5) ? 1 : -1;
    }
}

/*========================
  Energy
========================*/
double total_energy(int spin[])
{
    int i, nn, nnn;
    double etot = 0.0;
    double ff = fac * fac;

    for (i = 0; i < Lx; i++) {
        nn = pbc(i + 1);
        nnn = pbc(i + 2);
        etot += J1 * ff * spin[i] * spin[nn];
        etot += J2 * ff * spin[i] * spin[nnn];
    }

    return etot;
}

double delta_energy(int spin[], int ip)
{
    int nn1, nn2, nnn1, nnn2;
    double ff, local_sum, dE;

    nn1 = pbc(ip - 1);
    nn2 = pbc(ip + 1);
    nnn1 = pbc(ip - 2);
    nnn2 = pbc(ip + 2);

    ff = fac * fac;

    local_sum = J1 * (spin[nn1] + spin[nn2])
        + J2 * (spin[nnn1] + spin[nnn2]);

    dE = -2.0 * ff * spin[ip] * local_sum;
    return dE;
}

/*========================
  One local Metropolis move
========================*/
void mcmove(int spin[], double* energy, double T)
{
    int ip;
    double dE, r;

    ip = rand_int(Lx);
    dE = delta_energy(spin, ip);
    r = rand01();

    if (dE <= 0.0 || r < exp(-dE / T)) {
        spin[ip] = -spin[ip];
        *energy += dE;
    }
}

/* one MC sweep = Lx single-spin attempts */
void mc_sweep(int spin[], double* energy, double T)
{
    int i;
    for (i = 0; i < Lx; i++) {
        mcmove(spin, energy, T);
    }
}

/*========================
  Observables
========================*/
double magnetization_uniform(int spin[])
{
    int i;
    double mz = 0.0;

    for (i = 0; i < Lx; i++) {
        mz += fac * spin[i];
    }

    return mz / (double)Lx;
}

double magnetization_neel(int spin[])
{
    int i;
    double ms1 = 0.0;

    for (i = 0; i < Lx; i++) {
        ms1 += sign_stag(i) * fac * spin[i];
    }

    return fabs(ms1) / (double)Lx;
}

double magnetization_period4(int spin[])
{
    int i;
    double me = 0.0;
    double mo = 0.0;

    for (i = 0; i < Lx; i++) {
        if (i % 2 == 0) me += sign_p4_even(i) * fac * spin[i];
        else            mo += sign_p4_odd(i) * fac * spin[i];
    }

    return (fabs(me) + fabs(mo)) / (double)Lx;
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

/*========================
  Replica exchange
========================*/
void swap_replica(int spinA[], int spinB[], double* EA, double* EB)
{
    int i, tmp;
    double e_tmp;

    for (i = 0; i < Lx; i++) {
        tmp = spinA[i];
        spinA[i] = spinB[i];
        spinB[i] = tmp;
    }

    e_tmp = *EA;
    *EA = *EB;
    *EB = e_tmp;
}

int try_exchange(int spinA[], int spinB[], double* EA, double* EB, double TA, double TB)
{
    double betaA, betaB, prob, r, delta;

    betaA = 1.0 / TA;
    betaB = 1.0 / TB;

    delta = (betaA - betaB) * ((*EA) - (*EB));

    if (delta >= 0.0) {
        swap_replica(spinA, spinB, EA, EB);
        return 1;
    }

    prob = exp(delta);
    r = rand01();

    if (r < prob) {
        swap_replica(spinA, spinB, EA, EB);
        return 1;
    }

    return 0;
}

/*========================
  Main
========================*/
int main(int argc, char* argv[])
{
    int i, j, k, step;
    int spin[NT][Lx];
    int nmeas;

    double Tlist[NT];
    double Etot[NT];

    double Engy[NT][Nb];
    double Cv[NT][Nb];
    double Ms1[NT][Nb];
    double Ms2[NT][Nb];
    double Mz[NT][Nb];
    double Chi[NT][Nb];

    double sumE[NT], sumE2[NT], sumM[NT], sumM2[NT], sumMs1[NT], sumMs2[NT];

    double avgEngy, errEngy;
    double avgCv, errCv;
    double avgMz, errMz;
    double avgMs1, errMs1;
    double avgMs2, errMs2;
    double avgChi, errChi;

    int acc_even, acc_odd;
    int att_even, att_odd;

    FILE* fp;

    /* seed PCG */
    pcg32_srandom((uint64_t)time(NULL), ((uint64_t)clock() << 1) | 1ULL);

    /* temperature ladder */
    for (i = 0; i < NT; i++) {
        Tlist[i] = 0.02 + 0.02 * i;
    }

    /* initialize replicas */
    for (i = 0; i < NT; i++) {
        initialize(spin[i]);
        Etot[i] = total_energy(spin[i]);
    }

    /* warm-up with replica exchange */
    acc_even = 0; acc_odd = 0;
    att_even = 0; att_odd = 0;

    for (step = 0; step < Nw; step++) {
        for (i = 0; i < NT; i++) {
            for (j = 0; j < NSWEEP; j++) {
                mc_sweep(spin[i], &Etot[i], Tlist[i]);
            }
        }

        if (step % 2 == 0) {
            for (i = 0; i < NT - 1; i += 2) {
                att_even++;
                acc_even += try_exchange(spin[i], spin[i + 1], &Etot[i], &Etot[i + 1], Tlist[i], Tlist[i + 1]);
            }
        }
        else {
            for (i = 1; i < NT - 1; i += 2) {
                att_odd++;
                acc_odd += try_exchange(spin[i], spin[i + 1], &Etot[i], &Etot[i + 1], Tlist[i], Tlist[i + 1]);
            }
        }
    }

    /* bins */
    for (k = 0; k < Nb; k++) {
        for (i = 0; i < NT; i++) {
            Engy[i][k] = 0.0;
            Cv[i][k] = 0.0;
            Ms1[i][k] = 0.0;
            Ms2[i][k] = 0.0;
            Mz[i][k] = 0.0;
            Chi[i][k] = 0.0;

            sumE[i] = 0.0;
            sumE2[i] = 0.0;
            sumM[i] = 0.0;
            sumM2[i] = 0.0;
            sumMs1[i] = 0.0;
            sumMs2[i] = 0.0;
        }

        nmeas = 0;

        for (step = 1; step <= Np; step++) {
            for (i = 0; i < NT; i++) {
                for (j = 0; j < NSWEEP; j++) {
                    mc_sweep(spin[i], &Etot[i], Tlist[i]);
                }
            }

            if (step % 2 == 0) {
                for (i = 0; i < NT - 1; i += 2) {
                    att_even++;
                    acc_even += try_exchange(spin[i], spin[i + 1], &Etot[i], &Etot[i + 1], Tlist[i], Tlist[i + 1]);
                }
            }
            else {
                for (i = 1; i < NT - 1; i += 2) {
                    att_odd++;
                    acc_odd += try_exchange(spin[i], spin[i + 1], &Etot[i], &Etot[i + 1], Tlist[i], Tlist[i + 1]);
                }
            }

            if (step % N0 == 0) {
                for (i = 0; i < NT; i++) {
                    double mz, ms1, ms2;

                    mz = magnetization_uniform(spin[i]);
                    ms1 = magnetization_neel(spin[i]);
                    ms2 = magnetization_period4(spin[i]);

                    sumE[i] += Etot[i];
                    sumE2[i] += Etot[i] * Etot[i];
                    sumM[i] += mz;
                    sumM2[i] += mz * mz;
                    sumMs1[i] += ms1;
                    sumMs2[i] += ms2;
                }
                nmeas++;
            }
        }

        for (i = 0; i < NT; i++) {
            double aveE, aveE2, aveM, aveM2;

            aveE = sumE[i] / (double)nmeas;
            aveE2 = sumE2[i] / (double)nmeas;
            aveM = sumM[i] / (double)nmeas;
            aveM2 = sumM2[i] / (double)nmeas;

            Engy[i][k] = aveE / (double)Lx;
            Cv[i][k] = (aveE2 - aveE * aveE) / ((double)Lx * Tlist[i] * Tlist[i]);
            Mz[i][k] = fabs(aveM);
            Chi[i][k] = (double)Lx * (aveM2 - aveM * aveM) / Tlist[i];
            Ms1[i][k] = sumMs1[i] / (double)nmeas;
            Ms2[i][k] = sumMs2[i] / (double)nmeas;
        }

        printf("bin %d / %d finished\n", k + 1, Nb);
    }

    fp = fopen("results_pt.txt", "w");
    if (fp == NULL) {
        printf("Error: cannot open results_pt.txt for writing.\n");
        return 1;
    }

    fprintf(fp, "# Parallel Tempering J1-J2 Ising chain\n");
    fprintf(fp, "# Lx=%d Nw=%d Np=%d Nb=%d N0=%d NT=%d NSWEEP=%d fac=%g\n",
        Lx, Nw, Np, Nb, N0, NT, NSWEEP, fac);
    fprintf(fp, "# exchange_accept_even = %.8f\n", (att_even > 0) ? ((double)acc_even / att_even) : 0.0);
    fprintf(fp, "# exchange_accept_odd  = %.8f\n", (att_odd > 0) ? ((double)acc_odd / att_odd) : 0.0);
    fprintf(fp, "# T\tJ1\tJ2\tE\tE_err\tCv\tCv_err\tMz\tMz_err\tMs1\tMs1_err\tMs2\tMs2_err\tChi\tChi_err\n");

    for (i = 0; i < NT; i++) {
        computeAverageError(Engy[i], &avgEngy, &errEngy);
        computeAverageError(Cv[i], &avgCv, &errCv);
        computeAverageError(Mz[i], &avgMz, &errMz);
        computeAverageError(Ms1[i], &avgMs1, &errMs1);
        computeAverageError(Ms2[i], &avgMs2, &errMs2);
        computeAverageError(Chi[i], &avgChi, &errChi);

        fprintf(fp,
            "%12.8f\t%12.8f\t%12.8f\t%24.16e\t%24.16e\t%24.16e\t%24.16e\t%24.16e\t%24.16e\t%24.16e\t%24.16e\t%24.16e\t%24.16e\t%24.16e\t%24.16e\n",
            Tlist[i], J1, J2,
            avgEngy, errEngy,
            avgCv, errCv,
            avgMz, errMz,
            avgMs1, errMs1,
            avgMs2, errMs2,
            avgChi, errChi);

        printf("T = %8.4f : E = %12.8f  Cv = %12.8f  Ms1 = %12.8f  Ms2 = %12.8f\n",
            Tlist[i], avgEngy, avgCv, avgMs1, avgMs2);
    }

    fclose(fp);

    return 0;
}
