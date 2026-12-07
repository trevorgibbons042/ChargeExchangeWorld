# Reviewer D, LCRC speed, round 4

Logs (ssh lcrc, read-only, 6jobs): EB_errBudget_P1_100m.o7894822 / P0 (38,351,468 events, not 100M: the "100m" in the name is the run label; 128 cores), Ana_mis100m.o7891715 (38.6M events, older script), Full_mis100k.o7891618 (38,465 events), Full_mis1m.o7891690 (386,039 events). I found no log with 100M events: for 100M I don't know the file or group count.
Time per macro (EB P1): ReconAngleAll 532 s (loop 469, outside loop 63) > PErrorBudget 75 > F8 71 > CutPlots events 69. From Ana_mis100m: F9 126 s, CalcAPandT 62 s, CutPlots count 24 s. Not measured with the current scripts: F9, CalcAPandT, count.

## Round 2 and 3 fixes verified
- run_all.sh:50-54 and run_norecon.sh:33-37: `plot_status=$?` right after `zsh plot.sh`, `exit $plot_status` last, `rm -f` best effort. CONFIRMED. Analysis.pbs ends with `zsh ${SCRIPT:-run_all.sh}`, so the PBS job status is the script status. plot.sh:68 `exit $missing`: a failed python tidy/crop step or a failed F8/PErrorBudget/CutPlots lane does not change the status (see finding 8).
- run_lib.sh:7-18: rc through temp file, retry rc replaces first, `return` after the took line. CONFIRMED.
- run_all.sh:30-31 stop on ReconAngleAll / CutPlots events failure; :44-46 wait statuses. CONFIRMED.
- run_all.sh:15-16 and :36 CalcAPandT bg compile waited before the lanes. CONFIRMED, no race.
- run_all.sh:34-35 NCPU/8 count threads: 16 and 112 at 128 cores. CONFIRMED arithmetic (run_norecon.sh:20-21 same).
- run_all.sh:48-49 PLOT_COMPILED and plot.sh:16 skip; plot.sh:51 F9 gets NCPU threads when ALL_PLOTS is unset. CONFIRMED in code; F9 RSS at 128 threads: I don't know.

## Findings

### 1. Each group pays about 12 s of fixed write cost, not data-dependent (important, CONFIRMED)
File: ReconAngleAll.cpp:248 (ANA_FILES_PER_PASS default 8), 251, 713-870 (per group: 128 shard files, a new AnglesRaw tree and a new Events tree each), run_all.sh.
Problem: Full_mis100k.o7891618 (38,465 events, read 0.0 s, fit 0.0 s) still shows `write 11.0 to 12.0 s` for every one of its 16 groups, loop total 188 s. The 38M run shows write 13.9 to 14.1 s. So about 12 of the 14 s per group is a cost per group (128 shards x two trees with many branches, created, written and merged every group), and data adds only about 2 s. 16 groups x 12 s = about 190 s of the 469 s loop (40%).
Failure scenario: any run pays 12 s per group however small the data. 38M run: ANA_FILES_PER_PASS=16 (8 groups) saves about 12 x 8 = 96 s; 32 (4 groups) about 144 s; 64 about 168 s. Estimate = 12 s x groups removed, from the empty-data log. Cost: more bucket memory per group (250 GB node; bucket size per group not measured, I don't know the limit). The write cost in 100M runs scales with the group count, which I don't know.
Suggested check: run the same 16-file folder with ANA_FILES_PER_PASS=16 and 32, print RSS after the read, compare loop totals. Also try fewer shards (nShards=NThreads() at 128 is the per-group tree count): 32 shards should cut the fixed cost about 4x if it scales with shard count (not measured).

### 2. ReconAngleAll and CutPlots events each carry about 50 s of fixed time, probably the foreground ACLiC build (important, PLAUSIBLE)
File: run_all.sh:11, 18, 30-31; run_lib.sh:7; Analysis.pbs (rsync excludes '*_cpp.*').
Problem: Full_mis100k: ReconAngleAll took 239 s with loop 188 s (51 s outside the loop, 38k events); CutPlots events took 49 s on 38k events and 69 s on 38M. So about 49 s of CutPlots events is not data. The run folder has no .so (rsync excludes them), so both build in the foreground inside the timed step. The split between build and other startup is not measured.
Failure scenario: CutPlots is deliberately off the background list (run_all.sh:11) for fear of a double build. A background build of CutPlots started at t=0 and waited before line 31 cannot race: ReconAngleAll builds a different .so and CutPlots events is not running yet. Saving up to about 45 s per run (from 69 s vs 49 s fixed), if the build is that part. ReconAngleAll's own 51 s: cannot be overlapped except with preflight.sh; saving unknown.
Suggested check: `time root -l -b -q -e '.L CutPlots.cpp+O'` and the same for ReconAngleAll in a fresh folder on a compute node.

### 3. Read prefetch is still started at the top of the group, so it competes with this group's read (important, PLAUSIBLE)
File: ReconAngleAll.cpp:253-254, 880.
Problem: unchanged since round 3. The thread reads the next group's 8 files at the start of the group, in parallel with this group's own read, and the comment (line 47-48) says it runs beside fit and write. The log read times are 11.3 s (group 0), 12.5 s (group 8), 11.6 s (group 32): no gain from a warm cache. Reads are about 190 s of the loop (16 x 11.8).
Failure scenario: if the cache survives, starting the prefetch after the read (after tFit0) would give warm reads of 3.3 s (the number in the comment): 15 x 8 = about 120 s. If the cache is evicted or the read is CPU-bound, no gain. I don't know which.
Suggested check: log the prefetch thread's own duration; read the same group twice back to back in one test.

### 4. F8 and PErrorBudget wait for CutPlots events and the count/CalcAPandT lanes without needing them (important, PLAUSIBLE)
File: run_all.sh:30-50, plot.sh:27-28; F8_TrackerFits.cpp:43-45; PErrorBudget.cpp:59-61, 77.
Problem: F8 reads only cuts/cut_events.root (ReconAngleAll output). PErrorBudget reads cut_angles_all.root, cut_events.root and cuts/cut_CE.root (CutPlots events output). Both run after the CalcAPandT/count lanes, serially (71 + 75 s on 128 threads in the EB logs).
Failure scenario: F8 could run beside CutPlots events straight after ReconAngleAll, and PErrorBudget in the lane next to CalcAPandT (lanes: 16 and 112 threads). Saving up to 146 s if cores are spare; they are not, so the real saving is smaller. I don't know the CPU use of these steps.
Suggested check: look at `top` during F8; run F8 beside CutPlots events on a finished folder.

### 5. F8 and PErrorBudget at 128 threads were slower than at 32 (important if it holds, PLAUSIBLE)
File: plot.sh:10, 27-28.
Problem: plot.sh sets ANA_NTHREADS=NCPU for F8 and PErrorBudget. Ana_mis100m.o7891715 (38.6M events) shows F8 29 s and PErrorBudget 30 s; the EB logs (38.35M events, 128 threads) show 71 s and 75 s. The thread count in the old job and the script versions differ (PErrorBudget has grown since), so this may be a version effect, not threads. I don't know the old job's NCPUS.
Failure scenario: if threads are the cause, 128 threads over-split the 38M-row read and each fit; a 32-thread run would save about 40 s each (about 80 s total).
Suggested check: rerun F8 and PErrorBudget on one finished folder with ANA_NTHREADS=32, 64, 128 and compare the took lines.

### 6. Background compile of the plot macros overlaps ReconAngleAll and its status is never read (minor, PLAUSIBLE)
File: run_all.sh:17-23, 48-49.
Problem: three nice -n 10 builds (F8, PErrorBudget, F9) run beside the 128-thread loop; output goes to /dev/null, and PLOT_COMPILED skips the plot.sh build even if a build died. A failed build is then rebuilt inside `run` (counted as the macro's time).
Failure scenario: a loop slowdown from the builds (unmeasured, I don't know), and a truncated library after OOM not detected.
Suggested check: compare loop totals with and without the list on a test folder.

### 7. Failed ReconAngleAll retried in the other mode reruns the whole macro (minor, CONFIRMED in code)
File: run_lib.sh:9-14.
Problem: "Failed to materialize symbols" at load happens at the start, so the retry is cheap then. But the string can also appear after the loop ran (a JIT symbol at a late step); the retry would rerun 8 to 20 minutes of the loop.
Failure scenario: a late JIT failure in ReconAngleAll gives a full second pass. Frequency: I don't know.
Suggested check: grep old logs for the message position relative to the group lines.

### 8. Lane and step failures do not reach the job status (minor, CONFIRMED)
File: plot.sh:27-28, 37-47, 52-53, 54, 68.
Problem: `run 'F8...'`, `run 'PErrorBudget...'` and the lanes with `&` then a bare `wait` return nothing to the script; only the scan_stats.csv check (F9 for six folders) and settings.csv set `missing`. A dead PErrorBudget leaves P_result.csv missing and F9 prints no systematic, the job exits 0.
Suggested check: add `|| missing=1` for F8 and PErrorBudget, `wait` per pid for the lanes.

### 9. Thread oversubscription with ALL_PLOTS (minor, PLAUSIBLE)
File: plot.sh:30, 35-52. ANA_NTHREADS=NCPU/4=32, with ALL_PLOTS=1 about 7 processes x 32 = 224 threads on 128 cores. No ALL_PLOTS timing exists: I don't know the effect.
