#!/bin/bash
# Rewrites plots/6_ReconNew_1 (and its scan_stats.csv files) for run folders that already have the recon, one job per run folder.
# Usage: bash submit/SubmitPlotNew.sh <run folder in build/root> [more run folders ...], e.g. bash submit/SubmitPlotNew.sh newPhysics_801_250m_0.4m/25GeV/8block newPhysics_801_250m_0.4m/25GeV/9block
# A run folder with cuts/cut_angles_all.root runs only F9_PlotReconNew.cpp (step plotnew). One without it runs the recon first (step reconnew).
# Only the csv files: SCAN_ONLY=1 makes F9_PlotReconNew.cpp write cuts.txt and scan_stats.csv of every folder and no pdf. No Pdfs job either.
export SCAN_ONLY=${SCAN_ONLY:-1} # SCAN_ONLY=0 bash submit/SubmitPlotNew.sh ... also makes the pdfs and the 100 subsample csv (plots/6_ReconNew_1/8_megaCutTube/2_phi_cosfit/subsamples.csv)
[ $# -gt 0 ] || { echo "usage: bash submit/SubmitPlotNew.sh <run folder in build/root> [more run folders ...]"; exit 1; }
cd "$(dirname "$0")/.." || exit 1
source submit/submit_lib.sh
for RUN in "$@"; do
    RUN=${RUN%/}
    [ -f "../build/root/$RUN/settings.csv" ] || { echo "no ../build/root/$RUN/settings.csv, skipped"; continue; }
    chain/copy_macros.sh "../build/root/$RUN/" || exit 1 # the job runs the run folder's copy of the macros
    rsync -a ../6jobs/chain/run_all.sh ../6jobs/chain/run_norecon.sh ../6jobs/chain/plot.sh ../6jobs/chain/run_lib.sh ../6jobs/chain/preflight.sh ../6jobs/chain/to_png.sh "../build/root/$RUN/" || exit 1 # the scripts of the chain live in 6jobs/
    if [ -f "../build/root/$RUN/cuts/cut_angles_all.root" ]; then step=plotnew; else step=reconnew; fi
    echo "$RUN $step $(submit PlotNew $step "" 128)"
done
