# fix_4 round 2 (6jobs speed)

Checked with `zsh -n` (all four scripts) and `bash -n` (run_lib.sh). run tested with a fake root exiting 3: prints `!!! ... exited with status 3`, returns 3.

## Changes
- run_lib.sh:6-8 and the retry: root's status is saved through a temp file (it was lost behind `| tee`), the retry's status replaces it, `run` returns it after the "took" line. Callers decide what a failure means. plot.sh and the plot steps do not check, so they stay best effort.
- run_all.sh: ReconAngleAll and CutPlots events now `|| exit 1` with a message. The count / CalcAPandT check (wait ... status) can now fire.
- run_all.sh: CutPlots removed from the background compile list (D3, no race with the foreground compile).
- run_all.sh: CalcAPandT precompiled by its own background job (cap_pid), waited in the foreground just before the two lanes (D4). Waiting happens in the main shell, not the lane subshell, since wait on a non-child pid does not work.
- run_all.sh and run_norecon.sh: count gets NCPU/8 threads (min 1), CalcAPandT the rest (D5). Reason: count is the 4 s lane. Overrides COUNT_THREADS, APT_THREADS. run_norecon.sh also now has the same status check as run_all.sh (it had none).
- run_all.sh: exports PLOT_COMPILED=1 after the background compile wait; plot.sh skips its compile step then (D7).
- plot.sh: F9 lane default threads NCPU when ALL_PLOTS is unset (F9 is the only lane), the quarter otherwise. F9_THREADS still overrides (D2). Risk: the old comment says F9 can die out of memory on a 100 GB cut_angles_all.root; the AddFriend cause is gone, but I did not measure RSS per slot. The scan_stats.csv check at the end of plot.sh still reports a death. Set F9_THREADS=$((NCPU/4)) to go back.

## Skipped
- D6 (start background compile after ReconAngleAll): no g++ RSS measured, left as is.
- D8 CalcAPandT.cpp pool size: 5rootMacros, not mine.
- Stale comment "half of the cores each" in run_all.sh left in place (comments are not shortened); the new line below it says the real split.
- Not touched: MoveToNPol.*, SubmitMoveNPol.sh, move_*, run folders. All speed gains are unmeasured.
