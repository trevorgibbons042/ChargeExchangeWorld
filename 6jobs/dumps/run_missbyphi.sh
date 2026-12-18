# Miss of the block fit in bins of the physics list phi (debug/MissByPhi.cpp writes miss_by_phi.csv). Needs cuts/cut_angles_all.root and cuts/cut_CE.root; the macros with debug/ must be in the run folder.
# Submit: qsub -v RUN=<run folder in build/root>,SCRIPT=run_missbyphi.sh pbs/Analysis.pbs
export ANA_NTHREADS=${NCPUS:-$(nproc)}
root -l -b -q 'debug/MissByPhi.cpp'
