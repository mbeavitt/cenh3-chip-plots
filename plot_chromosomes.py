#!/usr/bin/env python3
"""One panel per chromosome: CENH3 IP / input (default), or IP and input CPM side by side (--raw).

Bin size is the same in every panel: longest chromosome / 800, at least 10 kb. Sequences shorter than 10% of the
longest (organelles, unplaced contigs) are left out. In ratio mode, bins whose input is below 10% of the genome-wide
median input are left blank, so near-zero input cannot produce spikes.

usage: plot_chromosomes.py <ip.bw> <input.bw> <out.png> [--raw] [--title TEXT]
"""
import argparse, re
import numpy as np, pyBigWig
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ap = argparse.ArgumentParser()
ap.add_argument("ip"); ap.add_argument("input"); ap.add_argument("out")
ap.add_argument("--raw", action="store_true", help="plot IP and input CPM instead of IP/input")
ap.add_argument("--title", default="")
a = ap.parse_args()

ip, inp = pyBigWig.open(a.ip), pyBigWig.open(a.input)
chroms = sorted(ip.chroms().items(), key=lambda x: -x[1])
chroms = [(c, L) for c, L in chroms if L >= 0.1 * chroms[0][1]]
natural = lambda s: [int(x) if x.isdigit() else x.lower() for x in re.split(r"(\d+)", s)]
chroms.sort(key=lambda x: natural(x[0]))
K = max(10_000, max(L for _, L in chroms) // 800 // 128 * 128)


def binned(bw, c, L):
    n = max(L // K, 1)
    return np.nan_to_num(np.array(bw.stats(c, 0, n * K, nBins=n), float))


T = {c: (binned(ip, c, L), binned(inp, c, L)) for c, L in chroms}
floor = 0.1 * np.median(np.concatenate([v[1] for v in T.values()]))

n = len(chroms); ncol = 1 if n <= 8 else 2; nrow = -(-n // ncol)
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
fig, axes = plt.subplots(nrow, ncol, figsize=(13 if ncol == 1 else 14, 1.25 * nrow + 1.0), squeeze=False)
for i, (c, L) in enumerate(chroms):
    ax = axes[i % nrow, i // nrow]; s, b = T[c]; x = (np.arange(len(s)) * K + K / 2) / 1e6
    if a.raw:
        ax.fill_between(x, s, color="#111111", alpha=0.13, lw=0); ax.plot(x, s, color="#111111", lw=0.8)
        ax.plot(x, b, color="#8f8f8f", lw=0.9)
    else:
        y = np.where(b > floor, s / np.maximum(b, floor), np.nan)
        ax.fill_between(x, np.nan_to_num(y), color="#111111", alpha=0.13, lw=0); ax.plot(x, y, color="#111111", lw=0.8)
        ax.axhline(1, color="#8f8f8f", lw=0.8, ls="--")
    ax.set_xlim(0, L / 1e6); ax.set_ylim(bottom=0); ax.grid(axis="y", color="#eeeeee", lw=0.6)
    ax.text(0.006, 0.93, c, transform=ax.transAxes, va="top", fontsize=8.5, fontweight="bold")
    ax.tick_params(labelsize=7.5, length=2.5)
for j in range(n, nrow * ncol): axes[j % nrow, j // nrow].axis("off")
for col in range(ncol):
    last = min(nrow - 1, n - 1 - col * nrow)
    if last >= 0: axes[last, col].set_xlabel(f"Position (Mb), {K / 1000:,.0f} kb bins", fontsize=8)
fig.supylabel("CPM (black IP, grey input)" if a.raw else "CENH3 IP / input", fontsize=9, x=0.004)
if a.title: fig.suptitle(a.title, x=0.01, ha="left", fontsize=11)
fig.tight_layout(rect=(0.015, 0, 1, 1))
fig.savefig(a.out, dpi=130)
