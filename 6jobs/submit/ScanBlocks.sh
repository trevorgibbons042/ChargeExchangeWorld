#!/bin/bash
# Block scan: one sim run per block count (1, 3, 5, 7, 9) and beam energy (25, 50, 137.5 GeV), the total CE thickness split evenly over the blocks.
# Writes one macro per count into build/ from a template macro and submits each with submit/Run.sh.
# COUNTS and ENERGIES (environment) replace the block counts and the energy:sigma list. FULL=1 submits each run as one pbs/Full.pbs job instead (the sim, then the whole analysis chain of 6jobs/chain/run_all.sh).
# Usage: bash submit/ScanBlocks.sh <template macro in 3mac> <total thickness in m> [dz in m, default 0.025], e.g. bash submit/ScanBlocks.sh run_0.mac 0.4
# EACH=1 (what submit/ScanBlocksEach.sh sets): the second argument is the thickness of every block, so the total grows with the count (n x thickness), and the folder is _<thickness>mEach.
# Each macro is the template with /detector/nBlocks, /detector/CarbonThickness (total/n, or the block thickness with EACH=1) and /detector/dz set before /run/reinitializeGeometry,
# /randGun/Energy and /randGun/EnergySD set to the beam energy and its sigma, and /output/folder continued with _<total>m/<E>GeV/<n>block, so the runs sit in build/root/<folder>_<total>m/<E>GeV/<n>block (analyse them all with submit/ScanBlockAnalysis.sh). The analysis reads output0_t*.root, so every count is its own run and run folder.
TEMPLATE=$1
VAL=$2
DZ=${3:-0.025}
if [ -n "$EACH" ]; then WHAT="thickness of each block m"; UNIT="${VAL}mEach"; else WHAT="total thickness m"; UNIT="${VAL}m"; fi
UNIT="${UNIT}${TAG}" # TAG (environment) is appended to the folder name, e.g. TAG=_6trk, so runs that differ only in tracker count get their own folder
[ -n "$TEMPLATE" ] && [ -n "$VAL" ] || { echo "usage: bash submit/ScanBlocks${EACH:+Each}.sh <template macro in 3mac> <$WHAT> [dz m]"; exit 1; }
cd "$(dirname "$0")/.." || exit 1
TPL=$(find ../3mac -name "$TEMPLATE" | head -1); [ -n "$TPL" ] || TPL="../build/$TEMPLATE" # templates live in 3mac; a macro a script generated into build/ (submit/Scan1B.sh) is also accepted
[ -f "$TPL" ] || { echo "no template $TEMPLATE in 3mac or build"; exit 1; }
grep -q '^/run/reinitializeGeometry' "$TPL" || { echo "$TEMPLATE has no /run/reinitializeGeometry line"; exit 1; }
grep -q '^/output/folder ' "$TPL" || { echo "$TEMPLATE has no /output/folder line"; exit 1; }

# ADDTRK (n:A list) sets /detector/nAdditionalTrackers per block count and EFF /detector/trackerEfficiency, both replace the template lines.
COUNTS=${COUNTS:-1 3 5 7 9} # block counts; override from the environment, e.g. COUNTS="1 2 3 4 5 6 7 8 9 10 11"
ENERGIES=${ENERGIES:-25:0.92 50:1.8 137.5:5} # beam kinetic energy:Gaussian sigma, both in GeV; override from the environment, e.g. ENERGIES="25:0.92"
TRACKER_HALF=0.00025 # tracker planes are 500 um thick (2construction.cc)
ZDC_FRONT=7.7 # m, front face of the ZDC: the blocks sit in evenly spaced slots from z = 0 to here

# thickness of one block (m) with n blocks, in awk's own number format
block_t() { awk -v v="$VAL" -v n="$1" -v perblock="${EACH:+1}" 'BEGIN{printf "%.6g", (perblock == 1 ? v : v/n)}'; }

# check every count before writing or submitting anything
for n in $COUNTS; do
    # dz is the gap between a block edge and its tracker edge. The blocks sit in slots 7.7/(n+1) apart; the tracker behind one block and the one in front of the next
    # (block + 2 gaps + 2 trackers wide) must not meet, which also covers the last block and the ZDC tracker.
    t=$(block_t "$n")
    awk -v t="$t" -v dz="$DZ" -v n="$n" -v l="$ZDC_FRONT" -v th="$TRACKER_HALF" 'BEGIN{exit !(l/(n+1) <= t + 2*dz + 4*th)}' \
        && { echo "$n blocks: slots are $(awk -v n="$n" -v l="$ZDC_FRONT" 'BEGIN{printf "%.4g", l/(n+1)}') m apart and a block is $t m thick, so dz=$DZ m puts neighbouring trackers on top of each other, lower dz below $(awk -v t="$t" -v n="$n" -v l="$ZDC_FRONT" -v th="$TRACKER_HALF" 'BEGIN{printf "%.4g", (l/(n+1) - t - 4*th)/2}') m (or use thinner blocks)"; exit 1; }
done

BASE=${TEMPLATE%.mac}
for es in $ENERGIES; do
    e=${es%%:*}
    esd=${es##*:}
    for n in $COUNTS; do
        t=$(block_t "$n")
        add=$(printf "%s\n" $ADDTRK | awk -F: -v n="$n" '$1==n{print $2}') # ADDTRK="1:10 2:4 ..." nAdditionalTrackers per block count, empty keeps the template value
        tag="${e}GeV_${n}block_${UNIT}"
        mac="${BASE}_${tag}.mac"
        awk -v n="$n" -v t="$t" -v dz="$DZ" -v add="$add" -v eff="$EFF" -v e="$e" -v esd="$esd" -v suffix="_${UNIT}/${e}GeV/${n}block" '
            /^#?\/detector\/(nBlocks|CarbonThickness|TotalCarbonThickness|dz|nAdditionalTrackers|trackerEfficiency) / { next }
            /^#?\/randGun\/(Energy|EnergySD) / { next }
            /^\/run\/reinitializeGeometry/ { print "/detector/nBlocks " n; print "/detector/TotalCarbonThickness 0"; print "/detector/CarbonThickness " t; print "/detector/dz " dz; if (add != "") print "/detector/nAdditionalTrackers " add; if (eff != "") print "/detector/trackerEfficiency " eff; print "/randGun/Energy " e; print "/randGun/EnergySD " esd }
            /^\/output\/folder / { print $0 suffix; next }
            { print }
        ' "$TPL" > "../build/$mac"
        echo "$mac: $e GeV (sigma $esd), $n blocks x $t m${EACH:+ (total $(awk -v t="$t" -v n="$n" 'BEGIN{printf "%.6g", t*n}') m)}"
        if [ -n "$FULL" ]; then
            # FULL=1: one job per run does the sim and then the whole analysis chain (pbs/Full.pbs)
            folder=$(awk '/^\/output\/folder /{print $2}' "$TPL")
            qsub -N "Full_${e}GeV_${n}block" $QSUBOPTS -v MAC="$mac",RUN="${folder}_${UNIT}/${e}GeV/${n}block"${DEST:+,DEST="$DEST"} ${FULLPBS:-pbs/Full.pbs}
        else
            bash submit/Run.sh "$mac"
        fi
    done
done
