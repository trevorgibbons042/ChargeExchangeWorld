# fix_4
run_all.sh: (a) background nice ACLiC .L of the plot macros (same list as plot.sh, skipped with ACLIC=), waited before plot.sh. (b) CutPlots count and CalcAPandT side by side at half the cores, pids waited with status check; CutPlots events stays after ReconAngleAll.
plot.sh: (c) F9_THREADS override for the F9 lane, default = ANA_NTHREADS (quarter of cores), comment added. zsh -n ok on both. Not run.
