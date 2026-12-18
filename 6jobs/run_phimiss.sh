# Phi miss of the block fit in bins of the physics list theta (debug/PhiMissByTheta.cpp writes phi_miss_by_theta.csv). Needs cuts/cut_angles_all.root and cuts/cut_CE.root; the macros with debug/ must be in the run folder: rsync -a 5rootMacros/ <run folder>/
# Submit: qsub -v RUN=<run folder in build/root>,SCRIPT=run_phimiss.sh Analysis.pbs
export ANA_NTHREADS=${NCPUS:-$(nproc)}
root -l -b -q 'debug/PhiMissByTheta.cpp'
