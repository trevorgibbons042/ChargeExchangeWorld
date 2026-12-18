#!/bin/bash
# 1B events at 0.5 m total carbon, 4 CE blocks, 12 trackers (nAdditionalTrackers 1), as NSUB independent 100M runs per energy (pbs/Full.pbs jobs, backfill is capped at 12 h).
# Each sub-run s<i> has its own sim seed (1sim.cc) and run folder DEST/newPhysics_801_1b_s<i>_0.5m/<E>GeV/4block, so the 10 cuts/ folders can be combined afterwards.
# 25 GeV first, then 50 GeV (the fast runs go first).
# Usage: bash submit/Scan1B.sh [NSUB, default 10]. Environment: DEST, THICK (default 0.5).
cd "$(dirname "$0")/.." || exit 1
NSUB=${1:-10}
THICK=${THICK:-0.5}
export DEST=${DEST:-/lcrc/group/eic/data/NPol/0.00000_Trevor}
export COUNTS=4
export ADDTRK="4:1"
export QSUBOPTS="-m n" # no mail for each of the 20 jobs
for es in 25:0.92 50:1.8; do
    for ((i = 0; i < NSUB; i++)); do
        mac="run_1b_s${i}.mac"
        sed "s#^/output/folder .*#/output/folder newPhysics_801_1b_s${i}#" ../3mac/run/run_100m.mac > "../build/$mac" || exit 1
        # run_100m.mac already ends in /run/beamOn 100000000
        FULL=1 ENERGIES="$es" bash submit/ScanBlocks.sh "$mac" "$THICK" || { echo "!!! submit failed for $es s$i"; exit 1; }
    done
done
# only the templates go: the per-run macros ScanBlocks made (run_1b_s<i>_<E>GeV_4block_0.5m.mac) are what the jobs read, stash_mac.sh moves them into the run folders
for ((i = 0; i < NSUB; i++)); do rm -f "../build/run_1b_s${i}.mac"; done
