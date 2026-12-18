#!/bin/bash
# Tracker count scan at 25 GeV, 2 blocks, 0.5 m total carbon, 95% tracker efficiency, 100M neutrons.
# Total trackers = nBlocks x (2 + nAdditionalTrackers), so 2 blocks: add 1 -> 6 trackers, add 3 -> 10, add 5 -> 14 (add 4 -> 12 is the submit/ScanGridTotal25.sh run).
# Each count gets its own folder build/root/newPhysics_801_100m_0.5m_<N>trk/25GeV/2block. One pbs/FullKeep.pbs job per run.
# Usage: bash submit/ScanTrackers.sh (DRY=1 prints what would run)
cd "$(dirname "$0")/.." || exit 1
export PATH=$PATH:/opt/pbs/bin
export FULL=1 FULLPBS=pbs/FullKeep.pbs ENERGIES="25:0.92" EFF=0.95 COUNTS=2
for add in 1 3 5; do
    trk=$((2 * (2 + add)))
    [ -d "../build/root/newPhysics_801_100m_0.5m_${trk}trk/25GeV/2block" ] && { echo "skip ${trk} trackers (folder exists)"; continue; }
    if [ -n "$DRY" ]; then echo "would run ${trk} trackers (add $add)"; continue; fi
    ADDTRK="2:$add" TAG="_${trk}trk" bash submit/ScanBlocks.sh run_100m.mac 0.5
done
