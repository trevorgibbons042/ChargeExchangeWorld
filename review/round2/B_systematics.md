# Reviewer B round 2, systematics

Read: PErrorBudget.cpp 100-415, 500-516, 640-700; FitCore.h 470-600, 1105-1112; ReconAngleAll.cpp 440-520; Misalign.h grep; round1 B, C, fix_report, fix_1 to fix_4. Nothing run. The round 1 B file on disk is a stub pointer, I read its content through the tool-result copy. No numbers below are measured by me, except those quoted from fix_report.md.

## Round 1 fix verification (code only)
- delta_cuts: present at PErrorBudget.cpp:404-406, in dSyst through `deltas`. Correct as coded, but see finding 3.
- Dtrack out of P_all_fixed: PErrorBudget.cpp:507-509, correct (useTrk false, rAll without sigTrk).
- smearAll, DactAll all rows A weighted: PErrorBudget.cpp:260-265, used in fAll at :508. DactAll is not used anywhere in the budget (see finding 4, 5).
- errPhi out of err: FitCore.h:549, correct for err. errARange2: FitCore.h:505, 532, 534, 547, correct inside PFit, but not reaching PErrorBudget's delta_syst (finding 2).
- delta_align rms about nominal: PErrorBudget.cpp:394-396, correct definition. delta_phi n-frame: :290 changed to D_actual versus range model, :282-288 rigid shift kept as a row only.
- ZSCALE: Misalign.h:34, 39, 44, 49 correct, default 1.0 so the isotropic 3D model is still the default.
- dThetaNDeg, dPhiNDeg: written, ReconAngleAll.cpp:382, 495-499, but not consumed (finding 1).

### 1. The est-n-frame misalignment shifts are written but delta_align still uses the lab frame ones (important, CONFIRMED)
File: PErrorBudget.cpp:315, 337, 343-344, 362-366; ReconAngleAll.cpp:382, 495-499.
Problem: ForEachRowMT reads {"fEvent","trackNo","seed","dThetaDeg","dPhiDeg"}. `dThetaNDeg` and `dPhiNDeg` (round 1 finding 7d fix) appear nowhere in PErrorBudget.cpp. The comment at :315 still says lab frame deltas added to est n frame theta and phi, small angle approximation.
Failure scenario: a track at small lab theta gets a large lab dPhi, while the est n frame phi shift of the same offset is different. P(phi shifted) is built from q.ph (est n frame, :363) plus the lab dPhi, so delta_align, delta_align_phi and the per seed cos(phi) check are the same as before the fix. Round 1 finding 7 is not closed in the number that matters.
Suggested check: read dThetaNDeg, dPhiNDeg (skip NaN rows, treat NaN as unshifted and count them) and rerun misalign.sh at ANA_MISALIGN_MM 0.2 and ZSCALE 0 and 1, compare delta_align.

### 2. errARange2 (block grid theta range) is in PFit.errA but not in delta_syst of PErrorBudget (important, CONFIRMED)
File: PErrorBudget.cpp:189, 406, 485-487; FitCore.h:532-534, 1109.
Problem: dRange = u.errARange only (:189). F9's pSyst at FitCore.h:1109 includes errARange2, PErrorBudget's deltas list (:406) and pT/pAP (:485-487) do not. fix_2 says the sum "sees it", which is true only for the F9 page line.
Failure scenario: the F9 pages quote a syst that includes the block theta range and the P_summary syst (and P_all_fixed yFix, :511) does not. Same sample, two different delta_syst. In addition u.err (:214, :218, used as the base error of every cut variation) now contains errARange2 through errA, so the "statistical size" sd of a shift picks up a systematic term that scales with P (see finding 3).
Suggested check: print errARange2 next to dRange; add it (quadrature with dRange, they are one source) to deltas, pT and pAP, or state why not.

### 3. delta_cuts is a one-sided shift of one sample versus another, added as a spread, and it is correlated with the other terms (important, CONFIRMED mechanism, PLAUSIBLE size)
File: PErrorBudget.cpp:210-237, 404-406.
Problem: (a) Each variation is a different (nested) sample, so dP is a shift, not a sd; the code floors sqrt(max(0, dP^2 - sd^2)) and takes the max over variations, which biases a noisy small shift up (max of noisy estimates, never negative) and drops the sign. (b) sd = sqrt|u.err^2 - r.uf.err^2| uses err, which carries errA (P-scaled, beam, model, range) and not just errFit (round 1 finding 11 suggested u.errFit, not changed). Two samples with different P differ in errA by a systematic amount that is then read as statistics. (c) The theta cut and KE cut variations change A_eff range, smear and phi range, so delta_cuts is not independent of dRange, dSmear, dPhi, dModel, dBeam, yet all are summed in quadrature. (d) fix_1 reports 0.161 of delta_cuts, all from the even planes cut, 1.3 times the stat error 0.126. A shift that large between two nested samples is a candidate cut edge false asymmetry or a selection bias, to be understood, not a Gaussian systematic.
Failure scenario: delta_syst goes 0.0414 to 0.1688 and the pull -0.655 to -0.413 by adding one cut shift. The number now hides whether P is biased or the cut is just noisy. Re-running on another seed changes it by the max-of-noise effect.
Suggested check: use r.uf.errFit and u.errFit in sd (and the exact nested formula only when the variation is a subset), report the planes shift separately, rerun with another sample or bootstrap the variation shift to get its error.

### 4. delta_phi block grid is still the rigid +-h2 shift, near zero by construction, while the D2 dilution has no error (important, CONFIRMED)
File: PErrorBudget.cpp:292-299, 406, 508.
Problem: dPhiBlk = |P(+h2) - P(-h2)|/2 with every track moved the same direction, the same construction round 1 finding 3 called near zero (second order in cos h). Round 1 fix replaced only the n-frame part (:290, D_actual versus range) and kept the rigid shift as a row for n-frame, but dPhiBlk (:298) still goes into deltas (:406) and dPhiTot. Block D2 (kApplyBlockPhiDilution false, FitCore.h:488) is neither corrected in P nor given a D_actual-style error.
Failure scenario: P is low by 1/Dblk (P_all_fixed divides by Dblk at :508, so Dblk is far from 1 if the 45 degree grid piles phi), and delta_syst carries a term close to 0 for it. dPhi at :290 uses D_actual of the CE rows with d1.mean only, there is no block counterpart.
Suggested check: print dPhiBlk next to |P(1/Dblk - 1)| and Dblk against the actual cos(block phi - true phi) of the CE rows.

### 5. Bias is both corrected and added as an error in P_all_fixed and in the F9 syst (important, CONFIRMED)
File: PErrorBudget.cpp:301, 508, 511; FitCore.h:543, 548-549, 1109.
Problem: pFix divides by smearAll and Dblk (:508) and keeps the full dSyst, which includes dSmear (the same smear shift, :301) and dPhiBlk, scaled by fAll in yFix (:511). F9's pSyst (FitCore.h:1109) adds uf.biasPhi, the full size of the phi correction, to a P that was already divided by d1 (:543), so the shift is corrected and used as an error. Removing errPhi from err (:549) moved it into pSyst, it did not remove it.
Failure scenario: P_all_fixed is the "corrected" P and its syst still has the smear and block dilution as widths. Smear in dSyst is also a different number: dSmear uses sm0.mean, CE rows only (:137, :301, 0.00395 in fix_1), while fAll uses smearAll, all rows A weighted (-0.00811). One budget has two smear values, a factor 2 apart. P headline raw is accepted, but this is the fixed P.
Suggested check: for P_all_fixed use uncertainties of the corrections only (sem of smearAll, D_actual error), and use one smear in both places.

### 6. smearAll and DactAll over all rows with a CE truth row compare non-CE tracks to the CE proton of the event (important, PLAUSIBLE)
File: PErrorBudget.cpp:260-265, 508, 192.
Problem: ceIdx is the event's CE truth (:107-ish join by eventID). For evClass 1 or 2 rows the recon track is not the CE proton, so q.a - A(ce theta) and cos(ph - ce phi) measure track mismatch, not smear. P_all_fixed already divides by f0 (:506) to remove the non-CE fraction, then also applies a smear that contains the same mismatch.
Failure scenario: smearAll twice the CE value (-0.0081 vs -0.0040) is a mix of smear and impurity; the P_all_fixed factor 1.1224 counts impurity in f0 and again in A/(A - smearAll). I did not check the class split.
Suggested check: print smear and D_actual per evClass (0, 1, 2) and the A weights; if class 1 and 2 differ much, the all rows number is not a smear.

### 7. delta_align error and mean shift handling (minor, CONFIRMED)
File: PErrorBudget.cpp:393-396, 657, 693-695.
Problem: al.d = sqrt(sd^2 + pShift^2) is now the rms about nominal, but dErr = d/sqrt(2(n-1)) is the error of a Gaussian sd. When the mean shift dominates, d is a mean with error sd/sqrt(n), not an sd-of-sd. The sample mean shift also carries noise sd^2/n added into pShift^2, so d is high by about sd/sqrt(n). The row labels at :657 and :693-695 still say "sample sd of P over the seeds"; the mean row is "note only; not added to the error" (:659, :696), now false. dErr is not propagated into dSyst.
Failure scenario: 20 seeds, shift 0.02, sd 0.005: reported error 0.02/6.2 = 0.0032, true error of the mean about 0.001, of the rms about 0.0011. A reader of the csv is told the shift is not in the error when it is.
Suggested check: correct the labels, report error of d by the right formula per regime (or by bootstrap over seeds), and subtract sd^2/n from the shift.

### 8. Join exactness still not enforced (minor, PLAUSIBLE)
File: PErrorBudget.cpp:331-347; ReconAngleAll.cpp:495-499.
Problem: round 1 finding 8 not fixed. nJoin++ at :345 counts a row even when dTheta or dPhi is non finite (:343-344 skip the store), so nJoin == nSel*nSeed does not prove every shift was read. Missing rows and NaN rows stay 0 (unshifted) silently; ReconAngleAll `continue` on a non finite refit (:495-ish) makes a missing row. Duplicate keys in s0 (two tracks with the same eventID*4096+trackNo from merged threads or runs) get only the first by lower_bound.
Failure scenario: a fraction f of rows zero filled lowers delta_align by about the same fraction; the printed joined count looks complete.
Suggested check: count finite stores, count duplicate keys in `keys`, abort or print the zero fill fraction.

### 9. Bootstrap sd is the complete statistical error, but sigStat adds three more statistical terms on top (important, PLAUSIBLE)
File: PErrorBudget.cpp:182, 311, 438, 459.
Problem: round 1 finding 4 not fixed, only a 20 percent warning added. fix_1 reports bootstrap/errFit 1.037, so errFit alone is about the full statistical error of the refit (the bootstrap also refits with A and phi per track). sigStat still adds sigPhi1, sigPhi (sem of D) and sigTheta (std(A)/sqrt(N)) in quadrature. The :459 warning cannot fire for this overlap, because it compares only bs.sd with errFit, not with sigStat.
Failure scenario: sigStat is inflated by the added terms; the pull and the P_summary stat are conservative by an amount I did not measure.
Suggested check: print bs.sd, sigFit and sigStat in one line and warn when sigStat exceeds bs.sd by more than 10 percent.

### 10. Round 1 fixes were applied only to PErrorBudget and F9 sums, other P pages carry the old syst (minor, PLAUSIBLE)
File: PErrorBudget.cpp:787, 878-879, 892, 898, 957; FitCore.h:1109.
Problem: pages call Chi2CellPages, AvgCosPages and the scan with dSyst, which now includes delta_cuts (0.161 on fix_1's run) and delta_align, while the F9 pages build pSyst without cuts, smear or align (FitCore.h:1109). The same P gets different syst on the F9 pages and the 11_errorBudget pages. fix_2 added a WARNING at F9_PlotReconNew.cpp:517 for errAll versus sqrt(stat^2+syst^2) at 1 percent, which will fire for any run where delta_cuts or delta_align is present.
Failure scenario: warning noise on every run with delta_cuts, and a reader compares two quoted syst for one P.
Suggested check: name the components on each page, or move the F9 syst to the one function PErrorBudget uses.

### 11. Cut variations are exact per row but not bit identical to P when the A weighted smear changes (minor, PLAUSIBLE)
File: PErrorBudget.cpp:217, 368.
Problem: variation() passes smearOf(sv).mean (CE only) as smear to fit(), shiftFit passes sm0.mean. smearBias only enters P when kApplySmearBias is true (false now), so P is unaffected today, but the day it is set the cut variations and misalignment fits use CE only smear while P_all_fixed uses smearAll (finding 5).
Failure scenario: setting kApplySmearBias true makes variation dP include a smear change between samples that the base P does not.
Suggested check: pick one smear definition in smearOf and fAll before the flag is turned on.

### 12. ZSCALE and linearity untested, and the default keeps the unphysical isotropic model (minor, CONFIRMED)
File: Misalign.h:39, 44-49; fix_3.md "Not tested".
Problem: the fix is opt-in; default zScale 1.0 gives the old isotropic offsets (z a third of the squared draw), and ZSCALE=0, the linearity line and the new branches were never run (macro cannot run on the Mac). No code compares delta_align at two ANA_MISALIGN_MM values.
Failure scenario: delta_align quoted at 1 mm with z offsets of the same size as xy; scaling to a surveyed value is by an assumed linear law (the linearity line prints rms per mm but nothing checks it).
Suggested check: run misalign.sh at 0.1, 0.3, 1.0 mm with ZSCALE 0.1 and check delta_align/mm is constant.
