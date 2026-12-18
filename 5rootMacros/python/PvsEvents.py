#!/usr/bin/env python3
"""P and its stat / syst uncertainty against the number of events, from the 25M chunk fits of the 1B runs.

Input: <chunks>/<E>GeV_s<i>_c<k>.csv, the P_result.csv of PEB_EVENTS window k (events 25M k to 25M (k+1)) of sub-run i (SubmitPebChunks.sh, run_peb_chunks.sh).
Chunk order: s0 c0..c3, s1 c0..c3, ... Point m is the first m chunks (N = 25M m events):
  P = inverse variance mean of the chunk P (weights 1 / sigma_stat^2), sigma_stat = 1 / sqrt(sum of the weights),
  delta_syst = the same weighted mean of the chunk delta_syst (one systematic shared by every chunk, so it does not shrink with N).
Both plots have linear axes.
Usage: python3 PvsEvents.py <chunks folder> <output folder> [P true, default 0.70] [sample label, default "raw all recon P"] [file suffix, default ""]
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
        with open(os.path.join(out, f"P_vs_events_{energy}GeV{sfx}.csv"), "w") as f:
            f.write("events,P,sigma_stat,delta_syst,sigma_total\n")
            for row in zip(n, p, stat, syst, tot):
                f.write("%d,%.6g,%.6g,%.6g,%.6g\n" % row)

        fig, ax = plt.subplots(figsize=(7, 4.5))
        rel = 100.0 / np.abs(p) # relative to the fitted P at that N
        ax.plot(n / 1e6, stat * rel, "o-", ms=3, label="statistical")
        ax.plot(n / 1e6, syst * rel, "s-", ms=3, label="systematic")
        ax.set_yscale("log")
        ax.set_xlabel("number of events (millions)")
        ax.set_ylabel("uncertainty on P (% of the fitted P)")
        ax.set_title(title)
        ax.grid(True, alpha=0.3)
        ax.legend()
        fig.tight_layout()
        fig.savefig(os.path.join(out, f"P_unc_vs_events_{energy}GeV{sfx}.pdf"))
        plt.close(fig)

        fig, ax = plt.subplots(figsize=(7, 4.5))
        ax.errorbar(n / 1e6, p, yerr=tot, fmt="none", ecolor="tab:orange", elinewidth=1, capsize=0, label="stat + syst")
        ax.errorbar(n / 1e6, p, yerr=stat, fmt="o", ms=3, color="tab:blue", elinewidth=1.5, capsize=2, label="stat")
        ax.axhline(p_true, color="k", ls="--", lw=1, label=f"P true = {p_true:.2f}")
        ax.set_xlabel("number of events (millions)")
        ax.set_ylabel("P fit")
        ax.set_title(title)
        ax.grid(True, alpha=0.3)
        ax.legend()
        fig.tight_layout()
        fig.savefig(os.path.join(out, f"P_vs_events_{energy}GeV{sfx}.pdf"))
        plt.close(fig)
        print(f"{energy} GeV {label}: {len(rows)} chunks, N = {n[-1] / 1e6:.0f}M, P = {p[-1]:.4f} +- {stat[-1]:.4f} (stat) +- {syst[-1]:.4f} (syst)")


if __name__ == "__main__":
    main()
