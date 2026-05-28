#include <stdio.h>
#include <time.h>

#include "HeisenbergTriangleLattice.h"

int main(int argc, char* argv[])
{
    int i, j, k, step;
    int nmeas;

    HeisGrid gridList[NT];
    double Tlist[NT];
    double Etot[NT];

    double Engy[NT][Nb];
    double Cv[NT][Nb];
    double Mz[NT][Nb];
    double Chi[NT][Nb];

    double sumE[NT], sumE2[NT], sumM[NT], sumM2[NT];

    double avgEngy, errEngy;
    double avgCv, errCv;
    double avgMz, errMz;
    double avgChi, errChi;

    int acc_even, acc_odd;
    int att_even, att_odd;

    FILE* fp;

    /* seed PCG */
    pcg32_srandom((uint64_t)time(NULL), ((uint64_t)clock() << 1) | 1ULL);

    /* temperature ladder: T = 0.02 ... 2.02 */
    for (i = 0; i < NT; i++) {
        Tlist[i] = 0.02 + 0.02 * i;
    }

    /* initialize replicas */
    for (i = 0; i < NT; i++) {
        Etot[i] = total_energy(gridList[i] = hex_grid_rand());
    }

    printf("Initial energy per site = %.6f (T=%.2f)\n",
           Etot[0] / (double)Nsites, Tlist[0]);
    printf("Nsites = %d, Lx = %d\n", Nsites, Lx);

    /* warm-up with replica exchange */
    acc_even = 0; acc_odd = 0;
    att_even = 0; att_odd = 0;

    printf("Warm-up: %d exchange sweeps...\n", Nw);
    for (step = 0; step < Nw; step++) {
        for (i = 0; i < NT; i++) {
            for (j = 0; j < NSWEEP; j++) {
                mc_sweep(gridList[i], &Etot[i], Tlist[i]);
            }
        }

        if (step % 2 == 0) {
            for (i = 0; i < NT - 1; i += 2) {
                att_even++;
                acc_even += try_exchange(gridList[i], gridList[i + 1],
                    &Etot[i], &Etot[i + 1], Tlist[i], Tlist[i + 1]);
            }
        }
        else {
            for (i = 1; i < NT - 1; i += 2) {
                att_odd++;
                acc_odd += try_exchange(gridList[i], gridList[i + 1],
                    &Etot[i], &Etot[i + 1], Tlist[i], Tlist[i + 1]);
            }
        }

        if ((step + 1) % 500 == 0) {
            printf("  warm-up step %d / %d complete\n", step + 1, Nw);
        }
    }

    printf("Warm-up complete. Exchange acceptance: even=%.4f  odd=%.4f\n",
           (double)acc_even / att_even, (double)acc_odd / att_odd);

    /* measurement with binning */
    printf("Measurement: %d exchange sweeps, %d bins...\n", Np, Nb);
    for (k = 0; k < Nb; k++) {
        for (i = 0; i < NT; i++) {
            Engy[i][k] = 0.0;
            Cv[i][k]  = 0.0;
            Mz[i][k]  = 0.0;
            Chi[i][k] = 0.0;

            sumE[i]  = 0.0;
            sumE2[i] = 0.0;
            sumM[i]  = 0.0;
            sumM2[i] = 0.0;
        }

        nmeas = 0;

        for (step = 1; step <= Np; step++) {
            for (i = 0; i < NT; i++) {
                for (j = 0; j < NSWEEP; j++) {
                    mc_sweep(gridList[i], &Etot[i], Tlist[i]);
                }
            }

            if (step % 2 == 0) {
                for (i = 0; i < NT - 1; i += 2) {
                    att_even++;
                    acc_even += try_exchange(gridList[i], gridList[i + 1],
                        &Etot[i], &Etot[i + 1], Tlist[i], Tlist[i + 1]);
                }
            }
            else {
                for (i = 1; i < NT - 1; i += 2) {
                    att_odd++;
                    acc_odd += try_exchange(gridList[i], gridList[i + 1],
                        &Etot[i], &Etot[i + 1], Tlist[i], Tlist[i + 1]);
                }
            }

            if (step % N0 == 0) {
                for (i = 0; i < NT; i++) {
                    double mz;

                    mz = magnetization_uniform(gridList[i]);

                    sumE[i]  += Etot[i];
                    sumE2[i] += Etot[i] * Etot[i];
                    sumM[i]  += mz;
                    sumM2[i] += mz * mz;
                }
                nmeas++;
            }
        }

        for (i = 0; i < NT; i++) {
            double aveE, aveE2, aveM, aveM2;

            aveE  = sumE[i]  / (double)nmeas;
            aveE2 = sumE2[i] / (double)nmeas;
            aveM  = sumM[i]  / (double)nmeas;
            aveM2 = sumM2[i] / (double)nmeas;

            Engy[i][k] = aveE / (double)Nsites;
            Cv[i][k]   = (aveE2 - aveE * aveE) / ((double)Nsites * Tlist[i] * Tlist[i]);
            Mz[i][k]   = fabs(aveM);
            Chi[i][k]  = (double)Nsites * (aveM2 - aveM * aveM) / Tlist[i];
        }

        printf("bin %d / %d finished\n", k + 1, Nb);
    }


    fp = fopen("results_heisenberg_triangle.txt", "w");
    if (fp == NULL) {
        printf("Error: cannot open results_heisenberg_triangle.txt for writing.\n");
        return 1;
    }

    fprintf(fp, "# Parallel Tempering: Triangular Lattice AF Classical Heisenberg Model\n");
    fprintf(fp, "# Lx=%d  Nsites=%d  Nw=%d  Np=%d  Nb=%d  N0=%d  NT=%d  NSWEEP=%d\n",
            Lx, Nsites, Nw, Np, Nb, N0, NT, NSWEEP);
    fprintf(fp, "# J = %.1f  (antiferromagnetic),  DELTA = %.3f\n", J, DELTA);
    fprintf(fp, "# exchange_accept_even = %.8f\n",
            (att_even > 0) ? ((double)acc_even / att_even) : 0.0);
    fprintf(fp, "# exchange_accept_odd  = %.8f\n",
            (att_odd > 0) ? ((double)acc_odd / att_odd) : 0.0);
    fprintf(fp, "# T\tE\tE_err\tCv\tCv_err\tMz\tMz_err\tChi\tChi_err\n");

    for (i = 0; i < NT; i++) {
        computeAverageError(Engy[i], &avgEngy, &errEngy);
        computeAverageError(Cv[i],  &avgCv,   &errCv);
        computeAverageError(Mz[i],  &avgMz,   &errMz);
        computeAverageError(Chi[i], &avgChi,  &errChi);

        fprintf(fp, "%12.8f\t%24.16e\t%24.16e\t%24.16e\t%24.16e\t%24.16e\t%24.16e\t%24.16e\t%24.16e\n",
                Tlist[i],
                avgEngy, errEngy,
                avgCv,   errCv,
                avgMz,   errMz,
                avgChi,  errChi);

        printf("T = %8.4f : E = %12.8f  Cv = %12.8f  Mz = %12.8f  Chi = %12.8f\n",
               Tlist[i], avgEngy, avgCv, avgMz, avgChi);
    }

    fclose(fp);

    printf("\nResults written to results_heisenberg_triangle.txt\n");

    /* free grid memory */
    for (i = 0; i < NT; i++) {
        for (int row = 0; row < Lx; row++) free(gridList[i][row]);
        free(gridList[i]);
    }

    return 0;
}
