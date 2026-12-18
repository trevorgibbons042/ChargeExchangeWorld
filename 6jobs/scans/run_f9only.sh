# F9_PlotReconNew.cpp alone (plots/6_ReconNew_1), on a run folder that already has cuts/cut_angles_all.root, cuts/cut_CE.root and plots/11_errorBudget.
# For a run whose F9 was killed for memory (status 9 or 6, 0.7 m 50 GeV 5 to 7 blocks): ANA_NTHREADS is lower than the core count, and every thread holds its own copy of the track tables.
# Submit: rsync the macros and this script into the run folder, then qsub -v RUN=<run folder under build/root>,SCRIPT=run_f9only.sh pbs/Analysis.pbs (a run moved to /lcrc/group needs the ../../ path of pbs/Analysis.pbs). Threads: -v ...,F9THREADS=<n>, default 24.
source ./run_lib.sh
export PLOT_PIPELINE=1 NO_BDT=1
export ANA_NTHREADS=${F9THREADS:-24}
run 'F9_PlotReconNew.cpp'
python3 python/tidy_plots.py plots # merges the per-cut csv into plots/6_ReconNew_1/*/2_phi_cosfit/csv, as plot.sh does last
