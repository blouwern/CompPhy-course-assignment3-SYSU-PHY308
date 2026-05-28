#!/usr/bin/env python3
"""
Compare multiple Ising/Heisenberg model simulations side-by-side.
Generates comparison plots and a summary table.

Usage:
    python3 scripts/compare_models.py [file1 file2 ...]
"""

import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

plt.rcParams.update({
    'font.size': 12, 'axes.labelsize': 13, 'axes.titlesize': 14,
    'legend.fontsize': 10, 'figure.dpi': 150, 'savefig.bbox': 'tight'
})


def read_results(filename):
    """Parse a results file, skip comments."""
    with open(filename, 'r') as f:
        for line in f:
            if not line.startswith('#'):
                break
    data = np.loadtxt(filename)
    return {
        'T': data[:, 0], 'E': data[:, 1], 'E_err': data[:, 2],
        'Cv': data[:, 3], 'Cv_err': data[:, 4],
        'Mz': data[:, 5], 'Mz_err': data[:, 6],
        'Chi': data[:, 7], 'Chi_err': data[:, 8]
    }


def plot_energy_comparison(results_dict, labels, outpath="comparison_energy.png"):
    """Compare energy per site across models."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 6))

    colors = plt.cm.tab10(np.linspace(0, 1, len(results_dict)))
    for (name, r), c, label in zip(results_dict.items(), colors, labels):
        T = r['T']
        ax1.errorbar(T, r['E'], yerr=r['E_err'], fmt='o-', markersize=2,
                    capsize=1.5, alpha=0.7, color=c, label=label)
        # Also plot E*T or other derived quantities
        ax2.errorbar(T, r['Cv'], yerr=r['Cv_err'], fmt='o-', markersize=2,
                    capsize=1.5, alpha=0.7, color=c, label=label)

    ax1.set_xlabel('Temperature T / J')
    ax1.set_ylabel('Energy per site E/N')
    ax1.set_title('Energy Comparison')
    ax1.legend(fontsize=9)
    ax1.grid(True, alpha=0.3)

    ax2.set_xlabel('Temperature T / J')
    ax2.set_ylabel('Specific Heat Cv / kB')
    ax2.set_title('Specific Heat Comparison')
    ax2.legend(fontsize=9)
    ax2.grid(True, alpha=0.3)

    fig.savefig(outpath)
    print(f"Saved energy comparison to {outpath}")
    plt.close(fig)


def plot_susceptibility_comparison(results_dict, labels, outpath="comparison_chi.png"):
    """Compare susceptibility across models."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 6))

    colors = plt.cm.tab10(np.linspace(0, 1, len(results_dict)))
    for (name, r), c, label in zip(results_dict.items(), colors, labels):
        T = r['T']
        ax1.errorbar(T, r['Chi'], yerr=r['Chi_err'], fmt='o-', markersize=2,
                    capsize=1.5, alpha=0.7, color=c, label=label)
        chiT = r['Chi'] * T
        ax2.plot(T, chiT, 'o-', markersize=2, alpha=0.7, color=c, label=label)

    ax1.set_xlabel('Temperature T / J')
    ax1.set_ylabel('Susceptibility χ')
    ax1.set_title('Susceptibility Comparison')
    ax1.legend(fontsize=9)
    ax1.grid(True, alpha=0.3)

    ax2.set_xlabel('Temperature T / J')
    ax2.set_ylabel('χ T')
    ax2.set_title('χT Comparison')
    ax2.legend(fontsize=9)
    ax2.grid(True, alpha=0.3)

    fig.savefig(outpath)
    print(f"Saved susceptibility comparison to {outpath}")
    plt.close(fig)


def print_comparison_table(results_dict, labels):
    """Print a LaTeX-style comparison table."""
    print("\n" + "=" * 80)
    print("Model Comparison Table")
    print("=" * 80)
    header = f"{'Model':<35} {'E(Tmin)':>12} {'Cv_peak':>10} {'T_peak':>8} "
    header += f"{'Chi(Tmin)':>12} {'ChiT_low':>10}"
    print(header)
    print("-" * 80)

    for (name, r), label in zip(results_dict.items(), labels):
        T = r['T']
        n_low = max(3, len(T) // 20)
        idx_cv_max = np.argmax(r['Cv'])
        chiT_low = np.mean(r['Chi'][:n_low] * T[:n_low])
        row = (f"{label:<35} {r['E'][0]:12.6f} {r['Cv'][idx_cv_max]:10.6f} "
               f"{T[idx_cv_max]:8.4f} {r['Chi'][0]:12.6f} {chiT_low:10.6f}")
        print(row)
    print("=" * 80)


def main():
    if len(sys.argv) < 2:
        print(__doc__)
        sys.exit(1)

    filenames = sys.argv[1:]
    results_dict = {}
    labels = []

    for fn in filenames:
        import os
        basename = os.path.splitext(os.path.basename(fn))[0]
        results_dict[basename] = read_results(fn)
        labels.append(basename.replace('results_', '').replace('_', ' ').title())

    print_comparison_table(results_dict, labels)
    plot_energy_comparison(results_dict, labels)
    plot_susceptibility_comparison(results_dict, labels)


if __name__ == '__main__':
    main()
