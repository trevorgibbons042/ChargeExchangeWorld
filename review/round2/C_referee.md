# Reviewer C, referee, round 2

Scope note. My tool output cut the A, B and D files short. I fully read B 1-2 and 9-12, A 3-4 and D 3-8. I only saw headings for A 1-2, 5-10, B 3-8 and D 1-2. Items I did not trace are UNCLEAR. Nothing was run.

## 1. CONFIRMED, ranked
1. B1 (important). `dThetaNDeg` and `dPhiNDeg` are written (ReconAngleAll.cpp:382, Misalign.h:33) but never read. grep over 5rootMacros finds no use in PErrorBudget.cpp. The join at PErrorBudget.cpp:337 reads only `dThetaDeg` and `dPhiDeg`, so delta_align is still the lab-frame shift. Action: read the N columns, treat NaN as unshifted and count those rows. Check: misalign.sh at ANA_MISALIGN_MM 0.2 with ZSCALE 0 and 1, compare delta_align before and after.
2. B2 (important). `dRange = u.errARange` (PErrorBudget.cpp:189) leaves out `errARange2`. FitCore.h:532-534 puts `errARange2` in PFit.errA and FitCore.h:1109 puts it in the F9 pSyst, so the two pages carry different syst. The row at :534 is labelled "δ_θ block grid θ range" but prints dSmear. Action: add errARange2 to `deltas` (:406), pT and pAP (:485-487), and fix the label. Check: print errARange2 and dSyst before and after.
3. A4 problem 2 and B5 (important). dSmear (:301) and dPhi (:290) are signed biases that sit in `deltas` (:406). `yFix` (:511) reuses the same dSyst after pFix has already corrected smear and Dblk, so the bias is counted as both a correction and an error. Action: drop them from yFix. Check: recompute the pull.
4. B4 (important). dPhiBlk (:292-298) is the rigid ±h2 shift of every track, half the P span. It is near zero by construction. This confirms the round 1 C finding 3 is not closed. The D_block dilution has no error. Action: take the error from the spread of D_block, not from a rigid shift.
5. B9 (important, mechanism only). sigStat adds sigPhi1, sigPhi and sigTheta on top of errFit (:311, :438). fix_1 gave bootstrap/errFit 1.037, so errFit alone is about the full statistical error. The size is not measured.
6. D3 (important only with ALL_PLOTS). run_all.sh:14 puts CutPlots in the background compile list. run_all.sh:26 compiles the same CutPlots_cpp.so in the foreground. Action: drop it from the list. No result changes.
7. B12, B10 and D7 (minor, confirmed in code). ZSCALE is opt-in. F9 and PErrorBudget quote different syst for one P. plot.sh still starts its compile step after run_all.sh.

## 2. REFUTED
None found.
- A6: nothing in the code shows the generator polarization is wrong. 5generator.cc:122-125 draws the polarized fraction with probability |PPNumber|, so the mean polarization is PPValue by construction.

## 3. UNCLEAR, with what is missing
- A6 (CEPolY 0.632). 9stepping.cc:97 and :113-114 fill column 13/14 from `track->GetPolarization()` at the CE step, so the mean can be below PPValue only if the neutron's polarization has changed or is zero before the CE. I found no `SetPolarization` in 1cc/. Candidate (a), zero-polarization secondary neutrons, is plausible but unproven. Missing: the CEPolY mean split by creator process (column 12 is already written) and by `ceNDir`. Candidate (b), the 0.81 residual, I did not trace. Run: tree draw of CEPolY by process, and compare with PPValue.
- B3, A1, A2, A3, A5 and A7-A10, B6-B8, B11. B3 and B11 cover the two smear values. `smearOf` (:115, CE rows, `sm0`) feeds the cut variations (:217) and `smearAll` feeds fAll (:508), so there are two definitions, but I did not trace the effect on any P. Today kApplySmearBias is false, so P is unaffected. A3 asks whether f0 is the amplitude dilution. The missing check is a print of <A>_CE against <A>_all. B6 and the rest I did not trace.
- D4, D5, D6 and D8. All speed claims are unmeasured by their own authors. Missing: timings from the `>>> took` lines and g++ RSS. D8 is at CalcAPandT.cpp:50 (`ROOT::TThreadExecutor pool;` takes no NThreads(), unlike nShards at :49). Changing the thread count alone should not change a result. D1 and D2 I did not see.

## 4. Verdicts
- Physics: ITERATE. The generator P test needs the CEPolY split by process before the 0.51 versus 0.7 gap can be assigned.
- Systematics: ITERATE. B1 to B4 are real code gaps that change delta_syst and delta_align. After that, ESCALATE only the question of whether delta_cuts (up to 0.161 of P) should count as syst.
- Speed: PASS. Remove CutPlots from the run_all.sh:14 background list. The rest is measure-first and none of it changes results.
