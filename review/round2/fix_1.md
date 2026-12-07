# fix_1 (round 2), PErrorBudget.cpp

Syntax check rc=0. Nothing run (no ROOT data). Line numbers are of the new file, search by the "round 2" comments. Backup of the old file: scratchpad PErrorBudget.orig.cpp.

## Changed
- B1 delta_align reads dThetaNDeg and dPhiNDeg (join, `cols`, shiftFit groups g 0 to 2). NaN or missing is unshifted and counted. If the tree has no N branches, falls back to lab with a printf. Lab frame numbers kept as rows `delta_align_labframe` (and `delta_P_total_labframe` in misalignment_P.csv), groups g 3 to 5. New rows: rms N frame, finite joined rows, duplicate keys. Warnings for unjoined rows (B8) and duplicate keys.
- B7 delta_align: rms about nominal now takes sd^2/n out of the squared mean shift, error by the delta method (`rmsOf`), labels fixed ("rms about the nominal", mean shift "included"). theta and phi only rows get errors.
- B2 `dRange2 = u.errARange2` in `deltas`, `pT`, `aT` (aRng2 = RangeErr2), tree rows, csv rows. The tree row labelled "block grid θ range" that printed dSmear now prints dRange2, smear has its own row.
- One smear and one D_actual: `wMean` (all rows with a CE truth, A weighted, with sem). `sm0` is now the all rows smear (was CE rows) and feeds the baseline fit, bootstrap, cut variations, misalignment fits, dSmear, aSm, P_all_fixed. CE only values stay as `smCE`, `Dact`/`mCos` and rows. Per evClass 0/1/2 smear and D_actual printed and in csv (B6 check, mechanism NOT applied, see below).
- B5 bias vs error: `dSmearUse` (full shift if not applied, only sem error if kApplySmearBias) is in delta_syst. P_all_fixed uses `dSystFix` = dSyst without delta_phi, delta_phi_block and the smear shift, plus the errors of the corrections (sem of D_actual, sem of the smear). Headline P syst is unchanged in kind (P is raw, bias not corrected there, so the shift stays an uncertainty).
- A1 P_all_fixed phi factor is `u.dil / DactAll`, not `1 / D_block`. Reason: P already has the applied range dilution u.dil divided out (FitCore.h:545), D_actual (est n phi vs true n phi) contains range and block grid together, so dividing by D_block again would double count. Smear factor is 1 when kApplySmearBias is true (P has it already).
- B4 `dPhiBlk` = |P| std(D_block)/D_block (spread over the fit tracks). The rigid shift is kept as `dPhiBlkShift` row. Choice of the spread measure is mine, the referee gave no formula, flag it. It overlaps delta_phi n frame (D_actual includes the block grid), conservative.
- B9 only a warning and csv row `sigma_stat / bootstrap sd` (sigStat is not changed).
- A3 rows only: <A>_CE, <A>_all, f0 <A>_CE/<A>_all.
- Text/csv: P_all_fixed notes, dilution lines, P_table.md labels extended (nothing shortened).

## Skipped, why
- delta_cuts exclusions, headline P raw: as told.
- B6/A9 (all rows smear and D_actual include non-CE tracks vs the CE proton): UNCLEAR, and the task says use all rows. Per class numbers are printed so it can be decided from one run. If class 1 and 2 differ, switch `wMean` to cls 0 only (one line) and the whole budget follows.
- A3 amplitude dilution (f0 vs f0 <A>_CE/<A>_all): not applied, rows only.
- B3 delta_cuts mechanism (max of noisy shifts, u.err vs errFit, purity shifts), A4 problem 1, A5, A6 to A8, A10, B10 (F9 side lives in FitCore.h/F9), B12, D*: not this file or not confirmed.
- B9 sigStat double counting: not changed, size not measured.

## To check on the next run
- delta_align before/after (misalign.sh), the new delta_align_labframe row, joined/NaN counts.
- P_all_fixed value and pull (factor now u.dil/DactAll, was 1/Dblk), per class rows.
