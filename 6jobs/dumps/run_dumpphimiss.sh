# Per track phi and delta phi of the block fit (DumpPhiMiss.cpp writes phi_miss_tracks.csv). plot.sh runs it by default now; this is for a run folder that predates that. Needs cuts/cut_angles_all.root and cuts/cut_CE.root.
# Submit: qsub -v RUN=<run folder>,SCRIPT=run_dumpphimiss.sh pbs/Analysis.pbs
export ANA_NTHREADS=${NCPUS:-$(nproc)}
root -l -b -q 'DumpPhiMiss.cpp'
