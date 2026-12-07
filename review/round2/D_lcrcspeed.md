# Reviewer D, LCRC speed, round 2

Method: read the code only. I did not read LCRC logs or run anything, so all savings are unmeasured ("I don't know" where marked). Round 1 D file is an empty stub, so I checked fix_4.md against the code.

Verified round 1 fixes: (a) background compile run_all.sh:11-19, waited at :40, same list and ACLIC test as plot.sh:16-18. (b) count and CalcAPandT side by side run_all.sh:28-38, same split as run_norecon.sh:19-25. (c) F9_THREADS plot.sh:50-51, and a per-command env prefix on a function works and passes the value to root. They are in place; problems below.

### 1. run never fails, so the check at run_all.sh:36-38 is dead and a failed ReconAngleAll continues (important, CONFIRMED)
File: 6jobs/run_lib.sh:6,13; 6jobs/run_all.sh:25-26,36-38
Problem: run's last command is echo (exit 0), and root's status is also lost behind `| tee` (run_lib.sh:6). `wait $count_pid || status=1` can never fire.
Failure scenario: ReconAngleAll dies (OOM, node kill): run returns 0, CutPlots events runs on a missing or partial cuts/cut_angles_all.root, then CalcAPandT, plot.sh. Hours of chain are spent on garbage, and the only guard is the final scan_stats.csv check in plot.sh:63-65.
Suggested check: in run, take `${pipestatus[1]}` (zsh) of the root line (and of the retry), `return` it after the echo; in run_all.sh stop after ReconAngleAll and CutPlots events on nonzero.

### 2. F9 lane gets a quarter of the cores even when it is the only lane (important, PLAUSIBLE)
File: 6jobs/plot.sh:30,35,50-51
Problem: ANA_NTHREADS is set to NCPU/4 at :30 for 4 lanes, but without ALL_PLOTS (the default) the only lane is F9 (:51). F9_THREADS defaults to that quarter, so 75 percent of the node idles during the longest plot macro. The OOM reason in the :49 comment dates from the AddFriend case (0.9 GB per slot, CLAUDE.md), which is gone; I did not test current F9 memory per slot.
Failure scenario: default run_all.sh on a 32-core node: F9 runs on 8 threads, 24 idle. Upper bound on saving is up to 4x on the parallel part of F9; I don't know the real scaling or F9 time share (not read from logs).
Suggested check: default F9_THREADS=$NCPU when ALL_PLOTS is unset; test one finished folder with `/usr/bin/time -v` for peak RSS and the ">>> F9_PlotReconNew.cpp took" line at 8 vs 32.

### 3. Background compile races the foreground CutPlots compile when ALL_PLOTS is set (important with ALL_PLOTS, CONFIRMED in code)
File: 6jobs/run_all.sh:14 vs :26 (and :29)
Problem: the background list includes CutPlots when ALL_PLOTS is set, while `run 'CutPlots.cpp("events")'` compiles the same CutPlots_cpp.so/.d/.pcm in the same directory with +O at the same time. Two ACLiC builds writing one library can leave a truncated .so; CutPlots count at :29 then loads it.
Failure scenario: ALL_PLOTS=1, stale CutPlots build: both roots build; one process loads a half-written .so, or the link fails with "Failed to materialize symbols" and the retry runs interpreted (slow).
Suggested check: drop CutPlots from the background list in run_all.sh (it is compiled by run anyway), or start the background loop after CutPlots events.

### 4. ReconAngleAll and CalcAPandT are compiled in the foreground, not in the background list (minor, PLAUSIBLE)
File: 6jobs/run_all.sh:14,25,32
Problem: the background compile covers only plot macros. CalcAPandT's own compile sits inside the side-by-side lane at :32, ReconAngleAll's before the whole chain at :25. Their compile time I did not measure ("I don't know").
Failure scenario: stale build after a header edit: CalcAPandT spends its compile time before reading, while the count lane has finished in about 4 s and its cores idle.
Suggested check: put CalcAPandT first in the background list (needs the same .L, no data), check the ">>> CalcAPandT.cpp took" line against a warm run to get the compile share.

### 5. The two side-by-side lanes are split 50/50 though count is tiny (minor, PLAUSIBLE)
File: 6jobs/run_all.sh:28-34; comment at :23
Problem: the :23 comment says count takes 4 s on 8 threads, CalcAPandT is the long one, yet both get NCPU/2. After count ends, its half sits idle for the rest of CalcAPandT. CalcAPandT also builds all tracks in std::map in memory (CalcAPandT.cpp:46-71), so its RAM grows next to count's ceKeys.
Failure scenario: 32 cores: CalcAPandT on 16 threads for its whole run after count ended at about 4 s. If its time scales with threads, giving it NCPU-2 and count 2 saves up to about 40 percent of its time; I don't know the scaling (unmeasured).
Suggested check: ANA_NTHREADS=$((NCPU-2)) for CalcAPandT, 2 for count via per-command prefix instead of the shared export at :28.

### 6. Background compile takes a core and RAM from ReconAngleAll (minor, PLAUSIBLE)
File: 6jobs/run_all.sh:15-17,22,25
Problem: ANA_NTHREADS=NCPU at :22 but one g++ (F9, PErrorBudget are large RDataFrame templates) runs beside it; nice -n 10 does not limit memory. I did not measure g++ peak RSS.
Failure scenario: tight PBS memory on a thick run: ReconAngleAll per-slot buffers plus a multi-GB compile hit the cgroup limit. About 1/NCPU slowdown on CPU otherwise.
Suggested check: measure `/usr/bin/time -v root -l -b -q -e ".L F9_PlotReconNew.cpp+O"`; if over a few GB, start the loop after ReconAngleAll.

### 7. plot.sh compile step is redundant after run_all.sh (minor, CONFIRMED)
File: 6jobs/plot.sh:16-24
Problem: after run_all.sh waited for the background compile, the 3 builds are up to date, but plot.sh still starts 3 root processes (ROOT startup plus dependency check), not niced-limited on LCRC (MAXJOBS 1000). Saving: the ">>> compile step took N s" line, likely a few seconds; I did not read it.
Suggested check: export a flag such as PLOT_COMPILED=1 from run_all.sh after :40 and skip the block in plot.sh.

### 8. CalcAPandT pool size ignores NThreads (minor, PLAUSIBLE, I don't know)
File: 5rootMacros/CalcAPandT.cpp:50
Problem: `ROOT::TThreadExecutor pool;` is default-constructed while nShards uses NThreads() (:49). I did not verify what size the default takes with implicit MT on; if it is hardware_concurrency (whole node on LCRC), the two side-by-side lanes oversubscribe in the merge step.
Suggested check: `ROOT::TThreadExecutor pool(NThreads());` and compare the merge time.
