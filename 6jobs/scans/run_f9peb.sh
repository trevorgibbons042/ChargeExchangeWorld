# PErrorBudget.cpp, then F9_PlotReconNew.cpp (plots/6_ReconNew_1), on a run folder that already has cuts/cut_angles_all.root, cuts/cut_CE.root and plots/8_trackerfits: what a change of the 8_megaCutTube cut redoes.
# PErrorBudget first, F9 prints its P_result.csv on the headline page (plot.sh does the same order). No BDT folders (NO_BDT=1), no pdf post-processing.
# Submit: rsync the macros and this script into the run folder, then qsub -v RUN=<run folder under build/root>,SCRIPT=run_f9peb.sh pbs/Analysis.pbs
source ./run_lib.sh
export PLOT_PIPELINE=1 NO_BDT=1
export ANA_NTHREADS=${NCPUS:-$(nproc)}
run 'PErrorBudget.cpp'
run 'F9_PlotReconNew.cpp'
python3 python/tidy_plots.py plots # merges the per-cut csv into plots/6_ReconNew_1/*/2_phi_cosfit/csv (bgrej_trials.csv, chi2_2d.csv), as plot.sh does last; no crop_pdfs.py (the pdf size does not change)
