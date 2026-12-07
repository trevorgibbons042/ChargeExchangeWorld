# Reviewer D, LCRC speed, round 3

Logs read (ssh lcrc, read-only): 6jobs/EB_errBudget_P1_100m.o7894822 and P0_100m.o7894823 (128 cores, 250 GB, ROOT 6.32.00, 38.35M events, 128 raw files, 16 groups of 8).
Real timings: ReconAngleAll.cpp 532 s (loop total 469 s, so 63 s outside the loop), CutPlots events 69 and 71 s, F8_TrackerFits 71 s, PErrorBudget 74 and 75 s. Group lines: read 11.3 / 12.5 / 11.6 s, fit 1.9 to 3.4 s, write 13.9 to 14.1 s. Ranking: ReconAngleAll 532 > PErrorBudget 75 > F8 71 > CutPlots events 70. The logs do not contain F9, CalcAPandT or CutPlots count times (error budget jobs only): I don't know those.
Of the 469 s loop, read about 190 s (16 x 11.8), write about 224 s (16 x 14), fit about 40 s. The three phases run one after the other.

## Round 2 fixes checked
- run_lib.sh:7-18 returns root's status through a temp file: CONFIRMED correct (retry rc replaces the first, return after the took line).
- run_all.sh:30-31 `|| exit 1`, 44-46 wait status: CONFIRMED. `ANA_NTHREADS=$X run ... &` is a per-call env prefix on a function, valid in zsh.
- run_all.sh:15-16, 36: CalcAPandT background compile waited in the main shell before the lanes: CONFIRMED, no race. The CutPlots build is now only in the foreground (line 11 comment, list line 18 has no CutPlots): CONFIRMED no race.
- run_all.sh:34-35 count 16 and CalcAPandT 112 threads at NCPU=128: CONFIRMED arithmetic. Memory per slot and the CalcAPandT pool size (D8): I don't know.
- run_all.sh:49 PLOT_COMPILED export and plot.sh:16 skip: CONFIRMED, but see finding 5.
- plot.sh:51 F9 gets all 128 threads when ALL_PLOTS is unset: CONFIRMED in code, F9 runtime and RSS not measured (not in the logs).

## Findings

### 1. The prefetch does nothing: group reads stay at cold speed (important, CONFIRMED)
File: 5rootMacros/ReconAngleAll.cpp:47-55, 253-254, 880.
Problem: the comment says a cached read of 8 files takes 3.3 s against 11.6 s cold. The log shows read 11.3 s (group 0, cold), 12.5 s (group 8) and 11.6 s (group 32), so the groups after the first are not faster. The prefetch thread starts at the top of the group (line 254), so it runs beside this group's own read, not only beside the fit and write, and the next group still reads cold.
Failure scenario: 15 groups x about 8 s lost = about 120 s, 22% of the 532 s. Either the pages are evicted before the next group (job memory limit with the TBufferMerger buffers and 128 slots of buckets), or the read is decompression bound rather than disk bound and the 3.3 s figure came from another state. I don't know which.
Suggested check: log the prefetch thread's own duration, and time one group with ANA_FILES_PER_PASS=8 reading a second time right after; if the second read is 3 s the cause is eviction, if 11 s it is CPU (then the read needs more parallelism, 8 files give few clusters per file per slot).

### 2. Write (14 s x 16 = 224 s, 48% of the loop) and read run strictly one after the other (important, PLAUSIBLE)
File: ReconAngleAll.cpp:252-880 (one loop body: read, fit at 311, write at 713, join at 880).
Problem: the fit is only 2 to 3 s, but the write is 14 s per group. A group's write (shard trees filled, then merged) does not overlap the next group's read.
Failure scenario: the next group's read could start while this group's write runs. Estimated saving at most min(read, write) x 15 = about 11 x 15 = 165 s (31% of 532 s) if both are not bound by the same cores. Needs the buckets of two groups in memory (250 GB node, per-group size not measured).
Suggested check: print RSS after the read; run with two groups in flight on one test folder.

### 3. TBufferMerger level 106 (zlib 6) on the write phase (important, PLAUSIBLE)
File: ReconAngleAll.cpp:229, 232, 239.
Problem: the 14 s write is likely compression on 128 threads (not measured: I don't know whether it is compress or merge bound). cut_angles_all.root is then read by CutPlots events (70 s), F8, PErrorBudget and F9, so a faster to decompress setting helps those too.
Failure scenario: none wrong, only time. Test 101 (zlib 1) or zstd (505): write time and file size on one group. Saving not estimable from the logs; say none until measured.
Suggested check: ANA_FILES_PER_PASS=8 on 16 files with each setting, compare write seconds and bytes.

### 4. 63 s of ReconAngleAll.cpp is outside the loop and CutPlots events 70 s: the foreground ACLiC build is probably in them (important, PLAUSIBLE)
File: run_all.sh:30-31, 11, 18; run_lib.sh:7.
Problem: run folders get a fresh rsync of the macros, so no .so exists and `+O` compiles ReconAngleAll and CutPlots in the foreground inside the timed region. 532 - 469 = 63 s also holds merger close, the Events tree and the TChain scan. I did not time the build alone.
Failure scenario: CutPlots now has no background build at all (round 2 removed it from the list). CutPlots could be built in a separate background job started at t=0 and waited before `run 'CutPlots.cpp("events")'`: no race with the foreground (only ReconAngleAll builds in the foreground, a different .so). Saving: the CutPlots compile time, unmeasured, at most part of the 70 s.
Suggested check: `time root -l -b -q -e '.L CutPlots.cpp+O'` in a fresh folder on a login node.

### 5. PLOT_COMPILED skips the compile for macros that failed to build (minor, PLAUSIBLE)
File: run_all.sh:19, 48-49; plot.sh:16.
Problem: the background compile output goes to /dev/null and its status is not read. If a build fails (OOM, truncated library), plot.sh no longer rebuilds it and the first `run` falls back to ACLiC inside `run` anyway (or reports Failed to materialize), so a failure shows up later as a slower plot step, not as wrong output. Also `wait $comp_pid` is done after CalcAPandT, so the 3 bg builds of F8, PErrorBudget, F9 always overlap ReconAngleAll under `nice` at 128 threads: they slow its read/write by an unmeasured amount.
Suggested check: compare ReconAngleAll loop total with and without the background list in a test.

### 6. run_all.sh exits with the status of `rm -f`, losing plot.sh's failure (important for reliability, CONFIRMED)
File: run_all.sh:50-52; plot.sh:61-68 (`exit $missing`); Analysis.pbs:35.
Problem: `zsh plot.sh` status is not kept and the last command is `rm -f cuts/cut_Plot3DAllPart.root` (always 0).
Failure scenario: F9 dies out of memory, plot.sh prints "!!! MISSING scan_stats.csv" and exits 1, but run_all.sh and the PBS job exit 0. This matters more now that F9 runs on 128 threads (plot.sh:51). Fix: `zsh plot.sh; rc=$?` ... `exit $rc`. Same lines in run_norecon.sh: I did not check its tail.

### 7. Chain abort rule is too wide for CutPlots count, too narrow for a root that returns 0 (minor, PLAUSIBLE)
File: run_all.sh:44-46; run_lib.sh:7.
Problem: a failing CutPlots count or CalcAPandT stops everything before plot.sh, though F9 and PErrorBudget read cut_angles_all.root and Events, not cut_CE counts (CutPlots count reads cut_CE.root only, per run_all.sh:32). A failed count then costs the whole F9 hour. The other way, root -b -q returns 0 after a macro that only prints "Error in <...>" and returns, so `run` returns 0.
Suggested check: decide whether count/APT failure should only mark the job and still run plot.sh; grep logs for "Error in <" after each step.

### 8. Thread oversubscription in plot.sh with ALL_PLOTS (minor, PLAUSIBLE)
File: plot.sh:30, 35-52.
Problem: ANA_NTHREADS=NCPU/4 = 32, but with ALL_PLOTS=1 the concurrent jobs are 3 Plot3D subs, F4, F3 (then F5), F7 and F9, 7 processes x 32 = 224 threads on 128 cores (comment at line 30 says 5 lanes). Only matters for ALL_PLOTS runs, which these logs do not cover: no timing, I don't know the effect.

### 9. F8 then PErrorBudget run serially, 71 + 75 s with 128 threads each (minor, PLAUSIBLE)
File: plot.sh:27-28.
Problem: PErrorBudget needs F8's track_purity.csv (plot.sh:26), so they cannot run side by side. Their fits are small (7875 to 8753 tracks, per the log lines), so the 70 s is likely the read of the 38M row cut file and a serial section; I did not measure the split. F8 could be started in the background during CutPlots count / CalcAPandT only if it needs just Events (CLAUDE.md says F8 reads the tally from Events): saving up to 71 s if the lanes have spare cores (they do not at 16 + 112 threads).
