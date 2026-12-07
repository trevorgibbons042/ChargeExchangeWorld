# Round 2 fix report (verifier)

## What changed
Notes in fix_1.md to fix_4.md. Files: 5rootMacros/PErrorBudget.cpp, FitCore.h, F9_PlotReconNew.cpp, PhiErrFits.h, ReconAngleAll.cpp, Misalign.h; 6jobs/run_lib.sh, run_all.sh, run_norecon.sh, plot.sh.
PErrorBudget: delta_align in the N frame (lab frame kept as rows), one all rows smear and D_actual (`wMean`), block theta range error `dRange2` in the syst, `dSmearUse` (shift if not applied, sem error if applied), `dPhiBlk` = |P| std(D_block)/D_block, P_all_fixed factor `u.dil / DactAll` with its own `dSystFix`.
run_lib.sh: `run` returns root's exit status.

## Verified
- `c++ -std=c++17 -fsyntax-only` rc=0, 0 errors: PErrorBudget, DtrackCheck, F9_PlotReconNew, ReconAngleAll, CalcAPandT, F8_TrackerFits. (`spack load /6a5jph6` fails here with "matches multiple packages", so root-config and vdt were called by their spack paths; same ROOT 6.38.04 6a5jph6.)
- `bash -n` and `zsh -n` rc=0 for run_lib, run_all, run_norecon, plot.
- run_lib.sh `run` with a fake root: exit 3 gives "!!! X.cpp exited with status 3" and return 3 (bash and zsh); exit 0 gives return 0.
- PErrorBudget.cpp interpreted in scratch (verify2/run, copy of newPhysics_801_1m_xs100_0.4m/25GeV/4block with the 5rootMacros files), 9.7 s, finished, wrote P_table.md and P_result.csv. No cuts/misalign_tracks.root there: printed "delta_align skipped" and "delta_align not computed", no crash. The lab frame fallback printf was therefore not reached (it needs a Misalign tree without N branches).
- P_result.csv: old 180 rows, new 211. Every old row key is kept (0 missing). 31 new rows (per class smear and D_actual, delta_cuts, rigid shift, bootstrap ratio, ...).
- Changed values (old to new):
  - P: 0.61295 unchanged; sigma_stat 0.132542 (was 0.130855, from the changed smear)
  - delta_syst 0.0414 to 0.1765, sigma_total 0.1329 to 0.2170, pull -0.655 to -0.401
  - delta_phi 0.0038 to 0.0343 (nframe 0.0003 to 0.0292, block 0.0038 to 0.0179), delta_AP 0.0412 to 0.0636, delta_t 0.0318 to 0.0579, delta_theta_smear 0.0231 to 0.0493 (smearBias -0.0039 to -0.0081)
  - P_all_fixed P 0.6795 to 0.7197 (factor 1.1086 to 1.1741), delta_syst 0.0462 to 0.1950, pull -0.139 to +0.080
  - P_Dcon_fixed delta_syst 0.0431 to 0.1828, pull -0.474 to -0.290; P_chi2_2d pull -0.791 to -0.481
  - cut variation base P error 0.1309 to 0.1325 and the per cut shifts accordingly

## Doubts (not fixed)
1. The delta_syst jump is mostly `delta_cuts` 0.161 (planes cut 0.161), a row that the old P_result.csv does not have in P_syst. Looks like the old csv predates the round 1 delta_cuts, so the jump is not all round 2. Confirm the old csv date. It makes syst 29% of P; the planes cut shift is the whole of it.
2. dPhiBlk = |P| std(D_block)/D_block: dimensionally fine, but it is first order only if the fit used the mean D. If the fit already uses the per track D_block (B.q2), a per track spread averages out and the true effect is much smaller (second order), so this is conservative. It also overlaps delta_phi n frame (D_actual includes the block grid), as fix_1 says.
3. P_all_fixed: the phi factor is `u.dil / DactAll`, applied once, `1/D_block` not used, so no double count with u.dil as long as P has u.dil divided out (FitCore.h:545). dSystFix removes dPhi, dPhiBlk and the smear shift from dSq and adds the sem errors; consistent. The all rows D_actual (0.953) is nearly the CE only (0.952), but evClass 1 and 2 rows have D_actual 0.73 and 0.023, smear -0.077 and -0.113, so the all rows value is class 0 dominated; class 1/2 weights are small here.
4. delta_align fallback is only tested for "file missing".

## Not verified
- Runtime of the ReconAngleAll NaN row path (the misalign refit was not run).
- F9_PlotReconNew memory on all cores, and its runtime.
- The count / CalcAPandT split (the chain order in run_all.sh was only syntax checked).
- Generator CEPolY 0.9 gap (not looked at).
- delta_align with real Misalign data (N frame values, joined/NaN counts).
- No qsub, no LCRC writes, nothing run inside build/root run folders.
