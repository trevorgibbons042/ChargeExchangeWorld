#!/bin/bash
# PErrorBudget.cpp on the 4 chunks of 25M events (run_peb_chunks.sh) of the 1B runs newPhysics_801_1b_s<i>_0.5m/<E>GeV/4block, one Analysis.pbs job per run. 25 GeV first.
# The finished runs sit in DEST; build/root/<run> becomes a link to them, which is where Analysis.pbs looks.
# Usage: bash SubmitPebChunks.sh [first sub-run, default 0] [last, default 9] [energies, default "25 50"]
cd "$(dirname "$0")" || exit 1
FIRST=${1:-0}; LAST=${2:-9}; ENERGIES=${3:-"25 50"}
DEST=${DEST:-/lcrc/group/eic/data/NPol/0.00000_Trevor}
for E in $ENERGIES; do
    for ((i = FIRST; i <= LAST; i++)); do
        RUN=newPhysics_801_1b_s${i}_0.5m/${E}GeV/4block
        [ -f "$DEST/$RUN/cuts/cut_angles_all.root" ] || { echo "no cuts/cut_angles_all.root in $DEST/$RUN, skipped"; continue; }
        # build/root/<run> is a link to the data folder, its parent folders are real ones
        mkdir -p "../build/root/$(dirname "$RUN")"
        [ -e "../build/root/$RUN" ] || ln -s "$DEST/$RUN" "../build/root/$RUN"
        rsync -a --exclude __pycache__ --exclude '*_cpp.*' --exclude .DS_Store --exclude CLAUDE.md --exclude debug ../5rootMacros/ "../build/root/$RUN/" || exit 1
        rsync -a ../6jobs/run_peb_chunks.sh ../6jobs/run_lib.sh ../6jobs/preflight.sh "../build/root/$RUN/" || exit 1
        echo "$RUN $(qsub -N PebChunks_${E}_s$i -l walltime=${WALL:-02:00:00} -v RUN=$RUN,SCRIPT=run_peb_chunks.sh${PEB_MAXCLS:+,PEB_MAXCLS=$PEB_MAXCLS,PEB_TAG=$PEB_TAG} Analysis.pbs)" # PEB_MAXCLS=0 PEB_TAG=_ce: the CE only sample
    done
done
