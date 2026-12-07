# fix_3 (6jobs speed, round 4)

Done
- D2 CutPlots precompile: run_all.sh top (cut_pid, background `.L CutPlots.cpp+O`, nice 10, before the CalcAPandT build) and a `wait $cut_pid` just before `run 'CutPlots.cpp("events")'`. Nothing else builds CutPlots (plot.sh skips with PLOT_COMPILED), so no race. CUTPLOTS_BG=0 turns it off. A failed build is redone by `run`. Saving up to about 45 s, unmeasured. Stub test in /private/tmp/claude-501/t3 passed (order of compile and runs correct).
- Extra bug: `status` is a read-only special variable in zsh ("read-only variable: status"), so `wait ... || status=1` never recorded a count or CalcAPandT failure. Renamed to `chain_status` in run_all.sh (lines ~50-53) and run_norecon.sh (lines 28-31). Stub test passed.

Skipped
- D3 prefetch: lives in ReconAngleAll.cpp (other agent), saving unmeasured.
- D1 ANA_FILES_PER_PASS: not set in any 6jobs script, default left to the other agent.
- D4 F8 beside CutPlots events, D5 thread counts (ANA_NTHREADS 32/64/128): unmeasured, no blind change.
- D8 `|| missing=1` for F8/PErrorBudget in plot.sh: not speed, could turn today's exit 0 into 1; left for the user.
- run_norecon.sh CutPlots precompile: CutPlots events is its first step, nothing to overlap with.
