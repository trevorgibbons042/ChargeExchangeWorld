# Round 1 fix verification

## What changed (from fix_1 to fix_4)
- PErrorBudget.cpp: delta_cuts root sum added to delta_syst, smearAll and DactAll over all CE truth rows, bootstrap sd / errFit warning, truth note rows for PPSigma, IPAxis, PrecessDeg, AnglePrecess.
- FitCore.h: AMean::RangeErr2 into errA, PFit.err = sqrt(errFit^2 + errA^2) (errPhi separate), PFit.atBound flag. F9_PlotReconNew.cpp: WARNING when errAll differs from sqrt(stat^2 + syst^2) by more than 1 percent.
- Misalign.h, ReconAngleAll.cpp: ANA_MISALIGN_ZSCALE, linearity summary line, dThetaNDeg and dPhiNDeg branches.
- run_all.sh: background ACLiC build, CutPlots count and CalcAPandT in parallel. plot.sh: F9_THREADS override. misalign.sh also edited.

## Verified
- Syntax: `c++ -std=c++17 -fsyntax-only` with `root-config --cflags` plus the vdt include (spack vdt-0.4.6 include dir): F9_PlotReconNew.cpp, PErrorBudget.cpp, DtrackCheck.cpp, ReconAngleAll.cpp rc=0, 0 errors (they pull in FitCore.h and Misalign.h).
- FitCore.h and Misalign.h compiled alone give errors (redefinitions, undeclared Error). They are not self-contained headers, covered by the .cpp checks above, not a fix regression.
- `zsh -n` and `bash -n` on run_all.sh, plot.sh, misalign.sh: rc=0 all.
- Scratch copy of build/root/newPhysics_801_1m_xs100_0.4m/25GeV/4block with the new macros: PErrorBudget.cpp rc=0, DtrackCheck.cpp rc=0 (f0 0.9656, Dtrack whole run CE 0.9724).
- P_result.csv old 181 rows, new 187 rows, no old row missing. New rows: P_syst/delta_cuts, P_stat/bootstrap sd / errFit, Dphi/D_actual all rows A weighted, Dtheta/smearBias all rows A weighted, Dtheta/rows with CE truth, delta_phi/half P span of the rigid +-h shift.
- Changed values: P delta_syst 0.0414 -> 0.1688, sigma_total 0.1329 -> 0.2108, pull -0.655 -> -0.413. P_Dcon_fixed delta_syst 0.0431 -> 0.1749. P_all_fixed P 0.6795 -> 0.6880, factor 1.1086 -> 1.1224, delta_syst 0.0462 -> 0.1896, pull -0.139 -> -0.051 (Dtrack dropped from the factor). P_syst delta_phi 0.0038 -> 0.0294, delta_phi_nframe 0.00027 -> 0.0292. P_chi2_2d pull -0.791 -> -0.495. Cut-variation rows (KE, theta, planes, hits, fit range): error column 0.1309 -> 0.1325 and small shifts in the statistical size of each shift. P itself 0.61295 unchanged.

## Not verified
- Generator P about 0.5 gap not examined.
- B12 missing sources not added.
- D3 compression not addressed.
- Misalignment runtime: new branches, linearity line and ZSCALE=0 never run (macro cannot run on the Mac).
- FitCore.h RangeErr2 only effective when callers fill sLo2/sHi2. F9_PlotReconNew.cpp and ReconAngleAll.cpp not run end to end.
- run_all.sh: the new failure check cannot fire because `run` always returns 0. Background ACLiC and parallel lanes not run.
- Scripts only parsed, not executed.
