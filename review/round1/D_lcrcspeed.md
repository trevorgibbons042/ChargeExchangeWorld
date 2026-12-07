# Reviewer D, LCRC speed, round 1

Timing source: the ">>> ... took N s" and "ReconAngleAll group" lines of the LCRC logs in 6jobs (Full_50GeV_4block.o7885285 = 45.5M events, 128 raw files, 128 threads; Ana_mis100m.o7891715; Full_mis100k.o7891618; Full_mis1m.o7891690). I did not run anything on LCRC and did not check per-thread CPU use (no such data in the logs).

Time per macro, 1b run (Full_50GeV_4block.o7885285, total about 1670 s): ReconAngleAll 1178 s (70%), CutPlots events 70, CutPlots count 14, CalcAPandT 64, plots 347 (compile step 56, F8 32, PErrorBudget 47, F9_PlotReconNew 212). Ranking: ReconAngleAll > F9 > CutPlots events > CalcAPandT > compile step > PErrorBudget > F8 > CutPlots count.
Inside ReconAngleAll (16 groups of 8 files, loop total 1110 s = 69.5 s per group): read 38.9 s (56%), sort and fit 8 s (12%), write 21 s (30%). About 68 s of the 1178 s is outside the loop (startup, compile, the EventSummary pass, CarbonCeTracks, merger close); I did not time its parts.

### 1. The group loop runs read, fit and write one after the other (important, PLAUSIBLE)
File: 5rootMacros/ReconAngleAll.cpp:252-857 (read 260-310, fit 311-686, write 688-853).
Problem: only a page-cache prefetch thread (253-254, PrefetchFiles at 49) overlaps the next group. The fit (8 s) uses all 128 threads but is short; the write (21 s) and the read (39 s) each run alone.
Failure scenario: 1b run, 16 groups: the three phases never overlap, so the 128-thread node does 8 s of fitting in every 69.5 s.
Estimated saving: if the write of group g (and the fit) ran beside the read of group g+1, the loop would shrink from 69.5 to about 40 to 48 s per group, 30 to 40% of the loop (about 350 to 450 s of 1178 s). The cost is two sets of `buckets` in memory. Estimated from the three printed phase times, not measured. It only helps if read and write do not fight over the same disk; I don't know that.
Suggested check: print per-phase CPU use (`top` on the node, or `getrusage` at each phase) in one 100M job.

### 2. The read phase is 56% of the loop and is not disk-bound by the file's own numbers (important, PLAUSIBLE)
File: ReconAngleAll.cpp:155-156, 257-282, 47-54.
Problem: the comment at 47-48 says a group of 8 files read in 11.6 s cold and 3.3 s cached, yet the read phase is 38.9 s on every group (groups 0, 8, 16, 24 all 38.8 to 40.3 s). So the 39 s is mostly decompression of TrackerHitsAll plus the `ForeachSlot` push_back into `buckets[slot][shard]`, or too few tasks per file. With 8 files on 128 threads each file needs 16 threads, and `SetTasksPerWorkerHint(4)` only helps if a file has enough clusters. I did not read the cluster count of a raw file (the raw files of the 1b run are gone from build/root, `ls` found none).
Failure scenario: a raw file with few clusters leaves most of the 128 threads idle in the read phase.
Estimated saving: unknown; up to the part of 620 s (16 x 39 s) that is idle threads. I don't know the split.
Suggested check: `root -l -e 'TFile::Open("output0_t0.root")->Get<TTree>("TrackerHitsAll")->Print("clusters")'` on one raw file of a running job; try ANA_FILES_PER_PASS=16 on a 100M run and compare the group read time per file.

### 3. The write phase is 30% of the loop, 132 GB at zlib 6 (important, PLAUSIBLE)
File: ReconAngleAll.cpp:229, 232, 239, 688-853.
Problem: cut_angles_all.root is 132.5 GB for 45.5M events (cuts folder 126 GB per du), written at 8 to 8.3 GB per group in 21 s, about 390 MB/s. All three mergers use level 106 (zlib 6, comment says it matches the sim). TBufferMerger writes through one output thread, so a slow disk or the single merge thread caps the rate. The same 132 GB file is then read again by CalcAPandT, F8, PErrorBudget and F9.
Failure scenario: 100M events, 128 threads: the 21 s per group is spent mostly on one writer thread while the other cores idle.
Estimated saving: 0 to about 20% of the loop (a lower level or zstd would cut the compression time; I have not measured the split between compression and the write). I don't know the compress share.
Suggested check: rerun one 100k folder with the merger level at 101 and at 505 (zstd 5), compare write seconds, file size and the read time of F9 afterwards.

### 4. plot.sh runs F9_PlotReconNew alone on a quarter of the cores (important, CONFIRMED code, PLAUSIBLE saving)
File: 6jobs/plot.sh:28 (`ANA_NTHREADS=$(( NCPU / 4 ...))`), 36-52 (the other lanes only with ALL_PLOTS), 53 (`run 'F9_PlotReconNew.cpp' & wait`).
Problem: the thread count is divided by 4 for "5 lanes", but without ALL_PLOTS only F9 runs, so F9 gets 32 of 128 threads.
Failure scenario: default run_all.sh on 128 cpus: F9 (212 s at 1b, 126 s at 100M) uses 32 threads while 96 idle.
Estimated saving: F9 is the second largest macro (212 s of 347 s of plots, 13% of the chain). If its time is mostly the parallel column reads and fits, 128 threads could save up to about 100 to 150 s per 1b run; I don't know how much of F9 is serial (the fits in PErrorBudget-like Newton loops use MapRows, but I did not profile F9). Not measured.
Suggested check: rerun F9 on a finished 1b folder with ANA_NTHREADS=128 and compare "took" seconds.

### 5. Every run folder pays about 100 to 150 s of macro compile, serial, in the run_all.sh path (important, CONFIRMED)
File: 6jobs/run_all.sh:11-18, 6jobs/plot.sh:15-25, 6jobs/run_lib.sh:6, 6jobs/SubmitEvents.sh:18, 6jobs/Analysis.pbs (rsync line, `zsh run_all.sh`).
Problem: rsync excludes `*_cpp.*`, so a new run folder has no .so. ReconAngleAll, CutPlots (twice), CalcAPandT are each built inside `run` one after the other; plot.sh then builds F8, PErrorBudget and F9 in parallel (56 s "compile step" at 1b, 53 to 67 s in all logs). Plot.pbs already precompiles the macros in parallel at the top and the plot macros beside the analysis (Plot.pbs `precompile`), run_all.sh does not.
Evidence the fixed cost is large: at 100k events the macros took ReconAngleAll 239 s (misalign on, so not pure compile), CutPlots events 49 s, CalcAPandT 37 s, CutPlots count 12 s; at 45.5M events CutPlots events 70 s, CalcAPandT 64 s, count 14 s. So most of 49, 37 and 12 s is fixed (build and startup), not event work.
Failure scenario: a block scan with 16 run folders submitted through Analysis.pbs pays about 56 s + the in-`run` builds 16 times.
Estimated saving: at least the 56 s compile step if started in the background at the top of run_all.sh (3% of a 1b chain, 13% of a 100k chain: 53 of about 409 s), plus part of the in-`run` builds if all 7 macros are built in parallel at the start (about 40 s each, serial now, so up to about 100 s). Estimated from the log differences above; the split between compile and startup inside "took" is not printed.
Suggested check: print `date` before and after the `.L` of each macro in a fresh folder, or add `>>> compile` timing to run().

### 6. run_all.sh runs the small steps one after the other at 128 threads each (minor to important by run size, CONFIRMED code)
File: 6jobs/run_all.sh:12-17; compare 6jobs/run_norecon.sh:18-24, 5rootMacros/CeTracks.h:12.
Problem: CutPlots events (70 s at 1b), CutPlots count (14 s) and CalcAPandT (64 s) run in series. run_norecon.sh already runs count and CalcAPandT side by side. CeTracks.h:12 says ReconAngleAll no longer waits for cuts/cut_CE.root, so CutPlots events could also run beside ReconAngleAll (the recon fit phase uses 12% of its time).
Failure scenario: 1b run: 70 + 14 + 64 = 148 s serial, of which count and CalcAPandT could overlap (about 14 s saved) and CutPlots events could hide inside the 1178 s (about 70 s saved).
Estimated saving: about 85 s of 1670 s (5%) at 1b; at 100k about 60 s of 409 s (15%). Both macros read the raw files at once, so I expect some disk contention; not measured.
Suggested check: run CutPlots events in the background at the start of run_all.sh and compare ReconAngleAll's group read time with and without it.

### 7. ScanBlockAnalysis.sh chains whole-node analysis jobs one after another (minor, PLAUSIBLE)
File: 6jobs/ScanBlockAnalysis.sh:15-22, 6jobs/SubmitEvents.sh:21-23.
Problem: each Analysis job waits (afterany) for the previous one, on a 128 cpu request. With finding 1 (CPU mostly idle during read and write) the node is under-used, and the plot jobs of the earlier runs run beside it anyway.
Failure scenario: 8 runs of 1b size take 8 x about 1500 s = 3.3 h of analysis wall time in a line, though the limit is about 70 jobs.
Estimated saving: with two chains (even and odd runs) up to about 1.5x on a scan if the disk allows it; I don't know the disk limit that made you chain them.
Suggested check: submit two chains for one small scan and compare the group read times.

### 8. The sim's ChargeExchange_values and EventSummary are read by several steps (minor, PLAUSIBLE)
File: 5rootMacros/CutPlots.cpp:33-45, 5rootMacros/CeTracks.h:15-17, ReconAngleAll.cpp:186-222.
Problem: the carbon CE selection is computed from ChargeExchange_values in CutPlots events and again by CarbonCeTracks in ReconAngleAll; EventSummary is read once more in ReconAngleAll before the group loop.
Failure scenario: two reads of the same small tree per run. I don't know the tree sizes, so I can't give a saving; likely seconds to tens of seconds of the 68 s outside the loop.
Suggested check: time the part of ReconAngleAll before the first group (add a printf after line 222).

### 9. PErrorBudget took 269 s in ErrB_100m but 30 s inside the full chain at the same event count (minor, PLAUSIBLE)
File: 6jobs/run_errbudget.sh:12-15, 5rootMacros/PErrorBudget.cpp:59-62, log 6jobs/ErrB_100m.o7891813 vs Ana_mis100m.o7891715.
Problem: the same 100M-event macro is 9 times slower in one job. I don't know the cause (different folder, different ANA_NTHREADS, a cold page cache for the 100 GB class file, or the misalign table read are all possible); I did not open the job script that produced it.
Suggested check: compare NCPUS and the folder of the two jobs; run `PErrorBudget` with the cache cold and warm.

Not verified: hyperthreads (nproc 128 on the node; the physical core count is unknown), memory per slot (preflight reports 250 GB, I did not measure the bucket memory), ACLiC rebuilds on an unchanged folder (rsync -a keeps mtimes, so I expect none, not tested).
