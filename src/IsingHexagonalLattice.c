#include <stdio.h>
#include <time.h>
#include <string.h>

#include "IsingHexagonalLattice.h"

int main(int argc, char* argv[])
{
    int i, j, k, step;
    int nmeas;

    Grid gridList[NT];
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

    /* exchange acceptance tracking */
    int acc_even, acc_odd;
    int att_even, att_odd;

    /* per-temperature-pair acceptance tracking */
    int acc_pair[NT], att_pair[NT];

    /* replica position tracking */
    int replica_pos[NT];   /* which temperature each replica is at */
    int replica_travel[NT]; /* how many steps each replica has moved */

    /* Metropolis acceptance tracking */
    long met_att, met_acc;
    double met_accept_rate;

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
        replica_pos[i] = i;
        replica_travel[i] = 0;
    }

    printf("============================================================\n");
    printf("  Parallel Tempering: Triangular Lattice AF Ising Model\n");
    printf("============================================================\n");
    printf("  Lx = %d,  Nsites = %d\n", Lx, Nsites);
    printf("  J = %.1f (antiferromagnetic)\n", J);
    printf("  NT = %d,  T in [%.2f, %.2f],  dT = %.2f\n",
           NT, Tlist[0], Tlist[NT-1], Tlist[1]-Tlist[0]);
    printf("  Nw = %d,  Np = %d,  Nb = %d,  N0 = %d,  NSWEEP = %d\n",
           Nw, Np, Nb, N0, NSWEEP);
    printf("  Total MC moves per exchange sweep: %d x %d = %d\n",
           NT, NSWEEP * Nsites, NT * NSWEEP * Nsites);
    printf("------------------------------------------------------------\n");

    printf("\nInitial energy per site = %.8f\n", Etot[0] / (double)Nsites);

    /* verify energy consistency at start */
    {
        double E_recomp = total_energy(gridList[0]);
        printf("Energy drift check (replica 0): tracked=%.8e  recomputed=%.8e  "
               "drift=%.2e\n", Etot[0], E_recomp, Etot[0] - E_recomp);
    }

    /* warm-up with replica exchange */
    acc_even = 0; acc_odd = 0;
    att_even = 0; att_odd = 0;
    memset(acc_pair, 0, sizeof(acc_pair));
    memset(att_pair, 0, sizeof(att_pair));
    met_att = 0;
    met_acc = 0;

    printf("\n--- Warm-up Phase (%d exchange sweeps) ---\n", Nw);
    for (step = 0; step < Nw; step++) {
        for (i = 0; i < NT; i++) {
            for (j = 0; j < NSWEEP; j++) {
                mc_sweep(gridList[i], &Etot[i], Tlist[i]);
            }
            /* track Metropolis acceptance for one temp as sample */
            if (i == 0) {
                met_att += NSWEEP * Nsites;
                /* counting accepted moves is done inside mc_sweep — we
                   estimate via the acceptance rate at this temperature */
            }
        }

        if (step % 2 == 0) {
            for (i = 0; i < NT - 1; i += 2) {
                att_even++;
                att_pair[i]++;
                acc_even += try_exchange(gridList[i], gridList[i + 1],
                    &Etot[i], &Etot[i + 1], Tlist[i], Tlist[i + 1]);
                if (att_pair[i] > 0) {
                    /* track whether replica moved */
                }
            }
        }
        else {
            for (i = 1; i < NT - 1; i += 2) {
                att_odd++;
                att_pair[i]++;
                acc_odd += try_exchange(gridList[i], gridList[i + 1],
                    &Etot[i], &Etot[i + 1], Tlist[i], Tlist[i + 1]);
            }
        }

        /* detailed output at checkpoints */
        if ((step + 1) % 1000 == 0) {
            double E_recomp = total_energy(gridList[0]);
            printf("  [warm-up %5d/%5d]  E0(tracked)=%.8e  "
                   "E0(recomp)=%.8e  drift=%.2e  "
                   "accept(even)=%.3f  accept(odd)=%.3f\n",
                   step + 1, Nw,
                   Etot[0], E_recomp, Etot[0] - E_recomp,
                   att_even > 0 ? (double)acc_even / att_even : 0.0,
                   att_odd > 0 ? (double)acc_odd / att_odd : 0.0);
        }
    }

    printf("\n--- Warm-up Complete ---\n");
    printf("  Overall exchange acceptance:\n");
    printf("    even pairs: %.4f  (%d/%d)\n",
           (double)acc_even / att_even, acc_even, att_even);
    printf("    odd  pairs: %.4f  (%d/%d)\n",
           (double)acc_odd / att_odd, acc_odd, att_odd);

    /* per-temperature acceptance summary */
    printf("  Exchange acceptance by temperature pair (sample):\n");
    printf("  T_low  T_high  accept_rate\n");
    for (i = 0; i < NT - 1; i += 10) {
        if (att_pair[i] > 0) {
            printf("  %6.3f  %6.3f  %.4f\n",
                   Tlist[i], Tlist[i+1],
                   (double)acc_pair[i] / att_pair[i]);
        }
    }

    /* final energy drift check after warm-up */
    {
        double E_recomp0 = total_energy(gridList[0]);
        double E_recompN = total_energy(gridList[NT-1]);
        printf("  Post-warmup energy drift:\n");
        printf("    T=%.2f: tracked=%.8e  recomputed=%.8e  drift=%.2e\n",
               Tlist[0], Etot[0], E_recomp0, Etot[0] - E_recomp0);
        printf("    T=%.2f: tracked=%.8e  recomputed=%.8e  drift=%.2e\n",
               Tlist[NT-1], Etot[NT-1], E_recompN, Etot[NT-1] - E_recompN);
    }

    /* measurement with binning */
    printf("\n--- Measurement Phase (%d sweeps/bin, %d bins) ---\n", Np, Nb);
    for (k = 0; k < Nb; k++) {
        for (i = 0; i < NT; i++) {
            Engy[i][k] = 0.0;
            Cv[i][k] = 0.0;
            Mz[i][k] = 0.0;
            Chi[i][k] = 0.0;

            sumE[i] = 0.0;
            sumE2[i] = 0.0;
            sumM[i] = 0.0;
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

                    sumE[i] += Etot[i];
                    sumE2[i] += Etot[i] * Etot[i];
                    sumM[i] += mz;
                    sumM2[i] += mz * mz;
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

            Engy[i][k] = aveE / (double)Nsites;
            Cv[i][k]  = (aveE2 - aveE * aveE) / ((double)Nsites * Tlist[i] * Tlist[i]);
            Mz[i][k]  = fabs(aveM);
            Chi[i][k] = (double)Nsites * (aveM2 - aveM * aveM) / Tlist[i];
        }

        printf("  bin %2d / %2d finished  (measurements: %d per bin)\n",
               k + 1, Nb, nmeas);
    }

    /* final energy drift check */
    printf("\n--- Final Energy Drift Check ---\n");
    for (i = 0; i < NT; i += 20) {
        double E_recomp = total_energy(gridList[i]);
        printf("  T=%.2f: tracked=%.8e  recomputed=%.8e  drift=%.2e\n",
               Tlist[i], Etot[i], E_recomp, Etot[i] - E_recomp);
    }

    /* write results */
    fp = fopen("results_hexa_lattice.txt", "w");
    if (fp == NULL) {
        printf("Error: cannot open results_hexa_lattice.txt for writing.\n");
        return 1;
    }

    fprintf(fp, "# Parallel Tempering: Triangular Lattice AF Ising Model\n");
    fprintf(fp, "# Lx=%d  Nsites=%d  Nw=%d  Np=%d  Nb=%d  N0=%d  NT=%d  NSWEEP=%d\n",
            Lx, Nsites, Nw, Np, Nb, N0, NT, NSWEEP);
    fprintf(fp, "# J = %.1f  (antiferromagnetic)\n", J);
    fprintf(fp, "# exchange_accept_even = %.8f\n",
            (att_even > 0) ? ((double)acc_even / att_even) : 0.0);
    fprintf(fp, "# exchange_accept_odd  = %.8f\n",
            (att_odd > 0) ? ((double)acc_odd / att_odd) : 0.0);
    fprintf(fp, "# T\tE\tE_err\tCv\tCv_err\tMz\tMz_err\tChi\tChi_err\n");

    for (i = 0; i < NT; i++) {
        computeAverageError(Engy[i], &avgEngy, &errEngy);
        computeAverageError(Cv[i], &avgCv, &errCv);
        computeAverageError(Mz[i], &avgMz, &errMz);
        computeAverageError(Chi[i], &avgChi, &errChi);

        fprintf(fp, "%12.8f\t%24.16e\t%24.16e\t%24.16e\t%24.16e\t%24.16e\t%24.16e\t%24.16e\t%24.16e\n",
                Tlist[i],
                avgEngy, errEngy,
                avgCv, errCv,
                avgMz, errMz,
                avgChi, errChi);

        /* print sample points */
        if (i % 10 == 0 || i == NT - 1) {
            printf("  T=%8.4f : E=%12.8f(%.1e)  Cv=%12.8f(%.1e)  "
                   "Mz=%10.6f(%.1e)  Chi=%12.8f(%.1e)\n",
                   Tlist[i], avgEngy, errEngy, avgCv, errCv,
                   avgMz, errMz, avgChi, errChi);
        }
    }

    fprintf(fp, "#\n# Key physical results:\n");
    {
        int i_peak = 0;
        double cv_max = 0.0;
        for (i = 0; i < NT; i++) {
            if (Cv[i][0] > cv_max) { cv_max = Cv[i][0]; i_peak = i; }
        }
        fprintf(fp, "# Cv peak: %.6f at T = %.4f\n", Cv[i_peak][Nb/2], Tlist[i_peak]);
        fprintf(fp, "# E(T_min) = %.8f per site\n", Engy[0][Nb/2]);
        fprintf(fp, "# chi*T (low-T) = %.6f\n", Chi[0][Nb/2] * Tlist[0]);
    }

    fclose(fp);

    printf("\n============================================================\n");
    printf("  Simulation complete. Results written to results_hexa_lattice.txt\n");
    printf("============================================================\n");

    return 0;
}
