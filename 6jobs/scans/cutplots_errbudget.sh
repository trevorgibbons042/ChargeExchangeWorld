#!/bin/zsh
# CutPlots events then PErrorBudget in a run folder that already has cuts/cut_angles_all.root (and cuts/misalign_tracks.root): no recon rerun.
# Submit with: qsub -v RUN=<run>,SCRIPT=/lcrc/project/eic/tgibbons/G4ChargeExchange/6jobs/scans/cutplots_errbudget.sh pbs/Analysis.pbs
source ./run_lib.sh
export ANA_NTHREADS=${NCPUS:-$(nproc 2>/dev/null || sysctl -n hw.ncpu)}
run 'CutPlots.cpp("events")'
run 'F8_TrackerFits.cpp'
run 'PErrorBudget.cpp'
