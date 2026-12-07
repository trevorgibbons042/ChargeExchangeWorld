# fix_2 (round 2, FitCore.h / F9 / PhiErrFits.h side)
Syntax check rc=0: F9_PlotReconNew.cpp, CalcAPandT.cpp, PErrorBudget.cpp, DtrackCheck.cpp.
## Changes
- FitCore.h (before NewtonP): new `PSplit` and `SplitPErr(const PFit&)`: stat = errFit, tot = err, syst = sqrt(err^2 - errFit^2). One function for the phi fit page, scan_stats.csv.
- FitCore.h phi fit page (pSyst, pTot): now from SplitPErr. Old pSyst added biasPhi (a corrected bias counted as an error again, against CLAUDE.md) and left out errAStat.
- F9_PlotReconNew.cpp (systV): same SplitPErr. Old systV left out errARange2 and added biasPhi; page and csv disagreed (B2, B10). The :517 WARNING now only fires on a real mismatch.
- PhiErrFits.h (NewtonP call in AvgCosPages): passes clamped and prints a WARNING when a step was cut at +-1.
## Skipped
- B2 label/errARange2 in PErrorBudget, B1, B4, B5, B9 sigStat, B11: PErrorBudget.cpp (not mine). B9 note: stat of PErrorBudget should use errFit only (bootstrap/errFit 1.037).
- Misalign/ReconAngleAll items: not mine. D3 run_all.sh, not in 5rootMacros.
- D8 CalcAPandT.cpp:50 TThreadExecutor: UNCLEAR, unmeasured, no result change.
- A/B detail files were truncated by tool output for me; only items verified in code were changed. Truth P keys already use settings PPValue. A6 UNCLEAR.
