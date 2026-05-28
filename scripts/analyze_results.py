#!/usr/bin/env python3
"""
Analysis and plotting script for Ising/Heisenberg MCMC simulation results.

Usage:
    python3 scripts/analyze_results.py results_hexa_lattice.txt [output_prefix]
    python3 scripts/analyze_results.py --compare file1.txt file2.txt ...

Reads a results file produced by the parallel tempering simulation and generates
publication-quality plots of energy, specific heat, magnetization, and susceptibility.
"""

import sys
import os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import ScalarFormatter

# Global plot settings
plt.rcParams.update({
    'font.size': 12,
    'axes.labelsize': 13,
    'axes.titlesize': 14,
    'legend.fontsize': 10,
    'figure.dpi': 150,
    'savefig.bbox': 'tight',
    'savefig.dpi': 150,
})


def read_results(filename):
    """Parse a results file, skipping comment lines starting with '#'."""
    header_info = {}
    with open(filename, 'r') as f:
        for line in f:
            if line.startswith('#'):
                parts = line[1:].strip().split('=', 1)
                if len(parts) == 2:
                    header_info[parts[0].strip()] = parts[1].strip()
                else:
                    header_info.setdefault('comments', [])
                    header_info['comments'].append(line[1:].strip())
                continue
            break

    data = np.loadtxt(filename)
    cols = data.shape[1]

    result = {'header': header_info, 'T': data[:, 0]}
    if cols >= 3:
        result['E'] = data[:, 1]
        result['E_err'] = data[:, 2]
    if cols >= 5:
        result['Cv'] = data[:, 3]
        result['Cv_err'] = data[:, 4]
    if cols >= 7:
        result['Mz'] = data[:, 5]
        result['Mz_err'] = data[:, 6]
    if cols >= 9:
        result['Chi'] = data[:, 7]
        result['Chi_err'] = data[:, 8]
    return result


def plot_single(results, prefix="results"):
    """Generate a 2x2 panel plot for a single simulation."""
    r = results
    T = r['T']
    fig, axes = plt.subplots(2, 2, figsize=(12, 10))

    # Energy per site
    ax = axes[0, 0]
    ax.errorbar(T, r['E'], yerr=r['E_err'], fmt='o', markersize=3,
                capsize=2, alpha=0.7, color='#1f77b4')
    ax.set_xlabel('Temperature T / J')
    ax.set_ylabel('Energy per site E/N')
    ax.set_title('Energy vs Temperature')
    ax.grid(True, alpha=0.3)
    if np.min(r['E']) < -0.5:
        ax.axhline(y=-1.0, color='red', linestyle='--', alpha=0.5,
                   label='GS energy (Ising AF)')
        ax.legend()

    # Specific heat
    ax = axes[0, 1]
    ax.errorbar(T, r['Cv'], yerr=r['Cv_err'], fmt='o', markersize=3,
                capsize=2, alpha=0.7, color='#ff7f0e')
    ax.set_xlabel('Temperature T / J')
    ax.set_ylabel('Specific Heat Cv / kB')
    ax.set_title('Specific Heat vs Temperature')
    ax.grid(True, alpha=0.3)

    # Find and mark Cv peak
    if np.max(r['Cv']) > 0.01:
        idx_max = np.argmax(r['Cv'])
        ax.axvline(x=T[idx_max], color='red', linestyle='--', alpha=0.5,
                   label=f'Peak at T ≈ {T[idx_max]:.2f}')
        ax.legend()

    # Magnetization
    ax = axes[1, 0]
    ax.errorbar(T, r['Mz'], yerr=r['Mz_err'], fmt='o', markersize=3,
                capsize=2, alpha=0.7, color='#2ca02c')
    ax.set_xlabel('Temperature T / J')
    ax.set_ylabel('Magnetization |Mz|')
    ax.set_title('Uniform Magnetization vs Temperature')
    ax.grid(True, alpha=0.3)
    ax.set_ylim(bottom=0)

    # Susceptibility with chi*T inset
    ax = axes[1, 1]
    ax.errorbar(T, r['Chi'], yerr=r['Chi_err'], fmt='o', markersize=3,
                capsize=2, alpha=0.7, color='#d62728')
    ax.set_xlabel('Temperature T / J')
    ax.set_ylabel('Susceptibility χ')
    ax.set_title('Uniform Susceptibility vs Temperature')
    ax.grid(True, alpha=0.3)

    # Inset: chi * T
    axins = ax.inset_axes([0.52, 0.52, 0.43, 0.43])
    chiT = r['Chi'] * T
    axins.plot(T, chiT, 'o', markersize=2, color='#9467bd')
    n_fit = max(10, len(T) // 5)
    chiT_low = chiT[:n_fit]
    axins.axhline(y=np.mean(chiT_low), color='red', linestyle='--',
                  alpha=0.5, label=f'χT ≈ {np.mean(chiT_low):.3f}')
    axins.set_xlabel('T', fontsize=8)
    axins.set_ylabel('χT', fontsize=8)
    axins.set_title('χT vs T', fontsize=9)
    axins.legend(fontsize=7)
    axins.grid(True, alpha=0.3)

    plt.tight_layout()
    outpath = f"{prefix}_plot.png"
    fig.savefig(outpath)
    print(f"Saved plot to {outpath}")
    plt.close(fig)


def plot_compare(results_list, labels, outpath="results_compare.png"):
    """Compare multiple simulations on the same plots."""
    n = len(results_list)
    fig, axes = plt.subplots(2, 2, figsize=(14, 11))
    colors = plt.cm.tab10(np.linspace(0, 1, n))

    titles = ['Energy per site E/N', 'Specific Heat Cv',
              'Magnetization |Mz|', 'Susceptibility χ']
    keys = ['E', 'Cv', 'Mz', 'Chi']
    ylabels = ['E/N', 'Cv / kB', '|Mz|', 'χ']

    for idx, (ax, title, key, yl) in enumerate(zip(axes.flat, titles, keys, ylabels)):
        for i, (r, label) in enumerate(zip(results_list, labels)):
            T = r['T']
            ax.errorbar(T, r[key], yerr=r.get(f'{key}_err', None),
                       fmt='o', markersize=2, capsize=1.5, alpha=0.6,
                       color=colors[i], label=label)
        ax.set_xlabel('Temperature T / J')
        ax.set_ylabel(yl)
        ax.set_title(title)
        ax.legend(fontsize=8)
        ax.grid(True, alpha=0.3)

    plt.tight_layout()
    fig.savefig(outpath)
    print(f"Saved comparison plot to {outpath}")
    plt.close(fig)


def print_summary(results, label=""):
    """Print key numerical results."""
    r = results
    T = r['T']
    print(f"\n{'='*60}")
    print(f"Summary: {label}")
    print(f"{'='*60}")

    if 'E' in r:
        print(f"  E/N(T_min={T[0]:.3f}) = {r['E'][0]:.8f} ± {r['E_err'][0]:.2e}")
        print(f"  E/N(T_max={T[-1]:.3f}) = {r['E'][-1]:.8f} ± {r['E_err'][-1]:.2e}")

    if 'Cv' in r:
        idx_max = np.argmax(r['Cv'])
        print(f"  Cv peak: {r['Cv'][idx_max]:.6f} ± {r['Cv_err'][idx_max]:.2e}"
              f" at T = {T[idx_max]:.4f}")

    if 'Mz' in r:
        print(f"  Mz(T_min) = {r['Mz'][0]:.8f} ± {r['Mz_err'][0]:.2e}")
        print(f"  Mz(T_max) = {r['Mz'][-1]:.8f} ± {r['Mz_err'][-1]:.2e}")

    if 'Chi' in r:
        chiT_low = r['Chi'][:max(5, len(T)//20)] * T[:max(5, len(T)//20)]
        print(f"  χ(T_min) = {r['Chi'][0]:.6f} ± {r['Chi_err'][0]:.2e}")
        print(f"  χT (low-T) ≈ {np.mean(chiT_low):.6f}")


def main():
    args = sys.argv[1:]

    if '--compare' in args:
        args.remove('--compare')
        files = args
        labels = [os.path.splitext(os.path.basename(f))[0] for f in files]
        results_list = [read_results(f) for f in files]
        for r, label in zip(results_list, labels):
            print_summary(r, label)
        plot_compare(results_list, labels)
    elif len(args) >= 1:
        filename = args[0]
        prefix = args[1] if len(args) > 1 else os.path.splitext(os.path.basename(filename))[0]
        results = read_results(filename)
        print_summary(results, os.path.basename(filename))
        plot_single(results, prefix)
    else:
        print(__doc__)
        sys.exit(1)


if __name__ == '__main__':
    main()
