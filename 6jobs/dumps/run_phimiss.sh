# Phi miss of the block fit in bins of the physics list theta (debug/PhiMissByTheta.cpp writes phi_miss_by_theta.csv). Needs cuts/cut_angles_all.root and cuts/cut_CE.root; the macros with debug/ must be in the run folder: 6jobs/chain/copy_macros.sh <run folder> debug
# Submit: qsub -v RUN=<run folder in build/root>,SCRIPT=run_phimiss.sh pbs/Analysis.pbs
export ANA_NTHREADS=${NCPUS:-$(nproc)}
root -l -b -q 'debug/PhiMissByTheta.cpp'
