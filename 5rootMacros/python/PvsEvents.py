#!/usr/bin/env python3
"""P and its stat / syst uncertainty vs number of events, from the 25M chunk fits of the 1B runs.

Input: <chunks>/<E>GeV_s<i>_c<k>.csv (P_result.csv of one PEB_EVENTS window).
Usage: python3 PvsEvents.py <chunks folder> <output folder> [P true] [sample label] [file suffix]
"""
import csv
import glob
import os
import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

CHUNK = 25e6


def read(path):
    vals = {}
    with open(path) as f:
        for r in csv.DictReader(f):
            if r["item"] == "P" and r["quantity"] in ("P", "sigma_stat", "delta_syst"):
                vals[r["quantity"]] = float(r["value"])
    return vals["P"], vals["sigma_stat"], vals["delta_syst"]


def chunks(folder, energy):
    rows = []
    for p in glob.glob(os.path.join(folder, f"{energy}GeV_s*_c*.csv")):
        m = re.search(r"_s(\d+)_c(\d+)\.csv$", p)
        rows.append((int(m.group(1)), int(m.group(2)), read(p)))
    rows.sort(key=lambda r: (r[0], r[1]))
    return rows


def cumulative(rows):
    p, s, d = (np.array([r[2][i] for r in rows]) for i in range(3))
    w = 1.0 / s**2
    cw = np.cumsum(w)
    return np.arange(1, len(p) + 1) * CHUNK, np.cumsum(w * p) / cw, 1.0 / np.sqrt(cw), np.cumsum(w * d) / cw


def write_csv(path, columns):
    with open(path, "w") as f:
        f.write("events,P,sigma_stat,delta_syst,sigma_total\n")
        for row in zip(*columns):
            f.write("%d,%.6g,%.6g,%.6g,%.6g\n" % row)


def new_plot():
    return plt.subplots(figsize=(7, 4.5))


def save_plot(fig, ax, title, ylabel, path):
    ax.set_xlabel("number of events (millions)")
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    ax.grid(True, alpha=0.3)
    ax.legend()
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def plot_uncertainty(path, title, n, p, stat, syst):
    fig, ax = new_plot()
    rel = 100.0 / np.abs(p) # relative to the fitted P at that N
    ax.plot(n / 1e6, stat * rel, "o-", ms=3, label="statistical")
    ax.plot(n / 1e6, syst * rel, "s-", ms=3, label="systematic")
    ax.set_yscale("log")
    save_plot(fig, ax, title, "uncertainty on P (% of the fitted P)", path)


def plot_p(path, title, n, p, stat, tot, p_true):
    fig, ax = new_plot()
    ax.errorbar(n / 1e6, p, yerr=tot, fmt="none", ecolor="tab:orange", elinewidth=1, capsize=0, label="stat + syst")
    ax.errorbar(n / 1e6, p, yerr=stat, fmt="o", ms=3, color="tab:blue", elinewidth=1.5, capsize=2, label="stat")
    ax.axhline(p_true, color="k", ls="--", lw=1, label=f"P true = {p_true:.2f}")
    save_plot(fig, ax, title, "P fit", path)


def main():
    folder, out = sys.argv[1], sys.argv[2]
    p_true = float(sys.argv[3]) if len(sys.argv) > 3 else 0.70
    label = sys.argv[4] if len(sys.argv) > 4 else "raw all recon P"
    sfx = sys.argv[5] if len(sys.argv) > 5 else ""
    os.makedirs(out, exist_ok=True)
    for energy in (25, 50):
        rows = chunks(folder, energy)
        if not rows:
            continue
        n, p, stat, syst = cumulative(rows)
        tot = np.hypot(stat, syst)
        title = f"{energy} GeV, 0.5 m, 4 CE blocks, {label} (8_megaCutTube)"
        write_csv(os.path.join(out, f"P_vs_events_{energy}GeV{sfx}.csv"), (n, p, stat, syst, tot))
        plot_uncertainty(os.path.join(out, f"P_unc_vs_events_{energy}GeV{sfx}.pdf"), title, n, p, stat, syst)
        plot_p(os.path.join(out, f"P_vs_events_{energy}GeV{sfx}.pdf"), title, n, p, stat, tot, p_true)
        print(f"{energy} GeV {label}: {len(rows)} chunks, N = {n[-1] / 1e6:.0f}M, P = {p[-1]:.4f} +- {stat[-1]:.4f} (stat) +- {syst[-1]:.4f} (syst)")


if __name__ == "__main__":
    main()
