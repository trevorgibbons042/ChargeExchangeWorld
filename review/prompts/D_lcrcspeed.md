# Reviewer D, LCRC speed: how to make the analysis chain faster on LCRC

Scope: 6jobs/*.sh (run_all.sh, run_norecon.sh, run_lib.sh, plot.sh, SubmitEvents.sh, SubmitPlots.sh, run_errbudget.sh, misalign.sh, Analysis.pbs use), the pass structure of 5rootMacros/ReconAngleAll.cpp (TBufferMerger, ANA_FILES_PER_PASS, TTreeProcessorMT, shards), CutPlots.cpp, CalcAPandT.cpp, PErrorBudget.cpp, F9_PlotReconNew.cpp, FitCore.h NThreads().
You may read LCRC read-only: `ssh lcrc` (shared connection after MFA, BatchMode=yes, ConnectTimeout=20) to read job logs and timings in /lcrc/project/eic/tgibbons/G4ChargeExchange/6jobs, run folders under build/root, and `qstat -u tgibbons`. Never qsub or write on LCRC. NEVER run find over /lcrc/project or ~ (it hangs for minutes).
Known limits: at most about 70 jobs at once (submit chains in levels, about 5 runs at a time); fast runs first, slow thick ones last.
Questions to answer:
- Where does the wall time go per macro (use the ">>> ... took N s" lines in logs)? Rank the macros by time.
- Is anything run twice that could run once (reading the same raw files, rebuilding the same cut files, recomputing the same fits)?
- Is anything serial that could run as parallel jobs, or parallel with too many threads for the node (NCPUS, ANA_NTHREADS, hyperthreads, memory per slot)?
- I/O: file sizes, compression level (zlib 6), TBufferMerger buffering, page-cache prefetch, number of output files, reading with RDataFrame versus TTree loops.
- ACLiC (+O) recompiles: is a stale or missing build cost paid in every job?
- Give a concrete estimated saving per finding (percent or seconds) and say how it was estimated.

## Rules
- Read-only. Write ONLY your one findings file (named at the bottom). Never edit code, macros, scripts or notes. Never submit a job (no qsub). Never write on LCRC.
- Repo: /Users/trevorg04/G4ChargeExchange. Read CLAUDE.md, CUTS.md and 5rootMacros/CLAUDE.md first. Analysis macros are in 5rootMacros/, job scripts in 6jobs/.
- Every finding cites file:line, gives the concrete failure scenario (inputs or state, then wrong output), and is marked CONFIRMED (you traced it in the code or a log) or PLAUSIBLE.
- Say "I don't know" for anything you did not verify. Do not guess numbers. Do not praise the code. No recap.
- A fit more than 1 sd from truth is a bad measurement, never "consistent".
- Rank findings: important (changes a result or time a lot), minor. At most 12 findings, most important first.
- Format per finding: `### N. title (important|minor, CONFIRMED|PLAUSIBLE)`, then File, Problem, Failure scenario, Suggested check.
- Keep your final chat reply to 3 lines: the file you wrote and the count of findings.
