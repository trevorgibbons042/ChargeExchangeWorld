#!/bin/zsh
# Tracker misalignment chain for one run folder (run inside build/root/<run>/, after run_all.sh made cuts/).
# ReconAngleAll refits every track with the plane offsets in the same pass as the recon (ANA_MISALIGN_NSEED, ANA_MISALIGN_MM, Misalign.h) and writes
# cuts/misalign_tracks.root and plots/11_errorBudget/misalignment.csv, then PErrorBudget folds it into P_result.csv and misalignment_P.csv. Args: nSeed offsetMm.
# It reruns the recon, which rewrites cut_angles_all.root and cut_events.root with the same rows.
# Submit with: qsub -v RUN=<run>,SCRIPT=/lcrc/project/eic/tgibbons/G4ChargeExchange/6jobs/scans/misalign.sh pbs/Analysis.pbs
NSEED=${1:-20}
OFFSET=${2:-1.0}
t0=$SECONDS
ANA_MISALIGN_NSEED=$NSEED ANA_MISALIGN_MM=$OFFSET root -l -b -q "ReconAngleAll.cpp${ACLIC-+O}" || exit 1
echo ">>> ReconAngleAll with misalignment took $((SECONDS-t0)) s"
t0=$SECONDS
root -l -b -q "PErrorBudget.cpp${ACLIC-+O}" || exit 1
echo ">>> PErrorBudget took $((SECONDS-t0)) s"
