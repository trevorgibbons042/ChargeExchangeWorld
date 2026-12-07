# Round 4 verification report

## What changed
- PErrorBudget.cpp: Misalign reader skips NaN rows (nBad), nJoin counts finite rows only, duplicate (fEvent, trackNo, seed) keys counted (nDupMis, first kept), warnings printed, delta_align sd-of-sd printed, new info rows in P_result.csv (finite rows joined, failed refit rows, duplicate keys, delta_align_rel_P).
- ReconAngleAll.cpp / Misalign.h: `badFit` branch, "join check" line in WriteSummary, prefetch moved after the read, ANA_FILES_PER_PASS comment only.
- 6jobs/run_all.sh, run_norecon.sh: `status` renamed `chain_status` (zsh read-only variable); run_all.sh builds CutPlots in the background (CUTPLOTS_BG, default on).
- Earlier this session: FitCore.h BlockPhiKept drops only exactly 0 and 360; used by PErrorBudget.cpp and DtrackCheck.cpp.

## Verified
- Syntax (`c++ -std=c++17 -fsyntax-only` with ROOT flags, spack /6a5jph6): PErrorBudget, DtrackCheck, F9_PlotReconNew, ReconAngleAll, CalcAPandT, F8_TrackerFits all rc=0, 0 errors, 0 warnings. Note `spack load /6a5jph6` prints a harmless "root@6.38.04+webgui matches multiple packages" message for a dependency, root-config still resolves.
- `zsh -n run_all.sh`, `zsh -n run_norecon.sh` rc=0.
- Tail of both scripts with a stub plot.sh: exit 0 gives rc 0, exit 1 gives rc 1. chain_status wait logic with stub jobs (0 0 ok, 1 0 FAIL rc 1, 0 1 FAIL rc 1). chain_status used consistently (4 lines per script); no remaining `status=` assignment (plot_status is a different name).
- PErrorBudget.cpp interpreted on a scratch copy of newPhysics_801_1m_xs100_0.4m/25GeV/4block (fresh 5rootMacros, copied cuts/ and settings.csv; scratch /private/tmp/claude-501/-Users-trevorg04/d01667e9-414a-4a90-a6a4-6a218937d39a/scratchpad/verify4/run). Ran to the end, P_result.csv written, no errors. This run has no misalign_tracks.root: ">>> PErrorBudget: no usable cuts/misalign_tracks.root, delta_align skipped" printed, no crash, no division by zero.
- P_result.csv old vs new: 180 old rows, all 180 kept, 30 new rows (210 keys, 212 lines), 0 missing.
  - Changed values (old to new): P delta_syst 0.0414 to 0.0698, sigma_total 0.1329 to 0.1443, pull -0.655 to -0.603; P_Dcon_fixed delta_syst 0.0431 to 0.0724, pull -0.474 to -0.436; P_all_fixed P 0.6795 to 0.7197, factor 1.109 to 1.174, sigma_stat 0.1400 to 0.1483, delta_syst 0.0462 to 0.0475, pull -0.139 to +0.126; P_syst delta_phi 0.0038 to 0.0288, delta_phi_nframe 0.0003 to 0.0288, delta_phi_block 0.0038 to 0.0179, delta_AP 0.0412 to 0.0636, delta_t 0.0318 to 0.0579, delta_theta_smear 0.0231 to 0.0493; A_eff delta_AP 0.0072 to 0.0108, delta_t 0.0055 to 0.0097; Dtheta smearBias -0.00395 to -0.00811; P_chi2_2d pull -0.791 to -0.727; base P error in the cut-variation rows 0.1309 to 0.1325 (value unchanged 0.61295); cut-variation shifts differ in the 4th digit.
  - The old csv predates several earlier session changes (smear, phi range, BlockPhiKept), so these differences are not attributable to round 4 alone. Round 4 itself only adds rows and the misalign reader, which was not exercised here.

## Read-through of the Misalign reader (PErrorBudget.cpp ~356-408)
- NaN skip: test is on dThetaDeg and dPhiDeg (v[3], v[4]) before the duplicate flag, so a NaN row does not mark the slot as seen. Good. The later `isfinite(v[3])`/`v[4]` checks are redundant.
- Seeds 1..nSeed map to slot sd-1; nSeed from GetMaximum("seed"), bounds checked. No off-by-one found.
- Finite count vs expected: expected = nSel x nSeed; missing = expected - min(expected, finite + bad). The percentage divides by nSel x nSeed, which is non zero because the branch requires nSel > 0 and nSeed >= 1. With no misalign file the whole block is skipped (tm null), so no division at all.
- Duplicate keys: per-slot atomic flag, first row kept, count printed. Duplicate keys in the selection itself (nDup) are a separate existing warning; with such keys only the first selected track gets the row, so "missing" would also count them.
- BUG (not fixed, source edits not allowed): lines 412-415 compute rmsTh and rmsPh with Sum over every row of the tree, including the NaN badFit rows. One NaN row makes rmsTh and rmsPh NaN (the est n frame ones are filtered by isfinite, these are not). They are written to P_result.csv (rms dTheta deg, rms dPhi deg) and misalignment_P.csv (sigma_theta_deg, sigma_phi_deg). Fix: add the same `Filter("std::isfinite(dThetaDeg) && std::isfinite(dPhiDeg)")` before the count and sums.
- Also not run: the misalign path itself (needs a run with ANA_MISALIGN_NSEED set).

## Not verified
- ReconAngleAll badFit branch and the join check line at runtime (compile only).
- Prefetch move timing (results claimed unchanged, not measured).
- CUTPLOTS_BG: only syntax and logic read; no real ROOT background build ran, saving unmeasured. Note it is skipped when ACLIC is set to empty.
- ANA_FILES_PER_PASS 16: memory not measured, default stays 8.
- Plots from the scratch PErrorBudget run were not rendered.

## Open items for the user
- Smear definition: all rows (sm0) versus CE rows only (smCE); P_result.csv now carries both (Dtheta smearBias all rows, CE rows only, per evClass), decision not made.
- Additive false asymmetry term: needs a P = 0 sim and a quoting decision; the theta part of delta_align scales with P, the phi part is additive.
- delta_align rms rows are NaN when any refit failed (see bug above).
- plot.sh `|| missing=1` for F8 and PErrorBudget (D8) left for the user.
