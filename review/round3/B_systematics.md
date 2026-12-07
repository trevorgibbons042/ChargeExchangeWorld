# Reviewer B round 3, systematics
Read only. Not run: no ROOT data, no Misalign tree, so every number below is from the code. Headline P raw is accepted (README). Round 2 fix status first, then findings.

## Round 2 fixes checked in code
- delta_align est n frame, NaN handling, join counts: PErrorBudget.cpp:370-396, shiftFit :415-431, writer ReconAngleAll.cpp:499-516. Logic is right (unshifted when NaN, counted, group 0-2 est n, 3-5 lab). Gaps in findings 5 and 6.
- errARange2 in delta_syst: :212 and :479, matches FitCore.h:534 (errA holds errARange2). OK.
- One all-rows smear: sm0 :158 via wMean :122-139, used in baseline, boots, variations, align. OK. One all-rows D_actual: NOT done for the headline delta_phi (finding 1).
- dSystFix :489: removes dPhi, dPhiBlk, dSmearUse, adds the correction errors. Consistent with P_all_fixed factor u.dil/DactAll (u.dil = d1 only, FitCore.h:545, block D2 not applied, so DactAll holding the grid is not double counted).
- SplitPErr: not re-read in detail (FitCore.h); only the label point in finding 9.
- dPhiBlk formula: wrong, see finding 2.
- delta_cuts: partly a fair check, partly double counting, see findings 3 and 4.

### 1. delta_phi (headline) still uses the CE-only D_actual (important, CONFIRMED)
File: PErrorBudget.cpp:303 `Dact = mCos.mean` (CE rows only, unweighted), used at :315 `dPhi = |P (Dact/d1.mean - 1)|`. The all-rows A-weighted `DactAll` (:287) is used only in P_all_fixed and dPhiCorrErr.
Problem: round 2 said one all-rows smear and D_actual. The smear moved (sm0), D_actual for the headline dPhi did not. P_all_fixed divides by DactAll while the headline error is built on Dact: two different D_actual in one budget. Also d1.mean (:277) is the mean of Dof over ALL s0 rows (Dof of a row without est n range is presumably 1; I did not read Dof) while u.dil is built from q1, which only gets r1 rows (:147), so the model D in the ratio and the D the fit divided out can differ.
Failure scenario: class 1/2 rows are many and have different D_actual (round 2 fix_report: 0.73 and 0.023 vs 0.952). Headline dPhi uses 0.952, the P sample is class 0 dominated but not only class 0, so dPhi and the P_all_fixed shift (factor u.dil/DactAll) disagree on the same effect.
Suggested check: print dPhi with DactAll, and d1 over r1 rows only (q1.D()), next to the current one.

### 2. dPhiBlk = |P| sd(D_block)/D_block is not a sound uncertainty (important, CONFIRMED)
File: PErrorBudget.cpp:325, d2 from Stats at :274, sigPhi at :305.
Problem: the P amplitude is linear in the per track D_i, so only the sample mean of D_i matters. A per track spread averages out; the uncertainty of the mean is sd/sqrt(N) and is already sigPhi (:305, in sigStat). dPhiBlk = sigPhi * sqrt(N): N independent, grows with the sample size relative to the stat error. It measures the width of a distribution, not an error on P. It is not first order either way, it is zero order in what the fit does (the fit uses the mean D). Round 2 fix_report doubt 2 already says conservative; it is worse than conservative, it is the wrong quantity. Also the block grid is already inside Dact (est n phi against true n phi), so dPhi and dPhiBlk in quadrature (:326, :479) count the grid twice.
Failure scenario: N 1e5 and sd/mean 0.05 gives dPhiBlk about 0.05|P| independent of N, versus sigPhi about 0.0002|P|. Reported 0.0179 (round 2 report) is about a third of delta_phi.
Suggested check: drop dPhiBlk from dSq, keep the Dact term (which contains the grid); or only the bias shift pPhiBLo/Hi if the block D2 is later applied (kApplyBlockPhiDilution false now).

### 3. delta_cuts counts the purity shift of the cuts as an uncertainty and hides a 1 sd result (important, PLAUSIBLE)
File: PErrorBudget.cpp:250-260, :478, 241-243.
Problem: the hits cut is excluded because it changes the CE purity f0 (comment :477). The planes cut (dPl, 0.161, 29% of P per round 2 doubt 1) and the KE cut change f0 in the same way, so the shift beyond statistics is a dilution change, which is the accepted raw bias, not a systematic. The justification used for dHit applies to dPl and dKE. Raw P is accepted and f0 is corrected later, so including these shifts counts the same dilution again in the error after the correction. If instead the shift is real (same purity), then the baseline P is cut dependent beyond 1 sd and that is a bad measurement that an error bar hides.
Failure scenario: even planes cut removes mostly class 1/2 tracks (f0 up), P rises by 0.16, error 0.16 is added, later P is divided by f0 and the error is kept: P too small error large, pull flattering.
Suggested check: print f0 and the per class counts for each variation row, and compare P(var)/P(base) with f0(var)/f0(base). Put in delta_cuts only variations at matched f0.

### 4. delta_cuts overlaps the theta and phi terms (minor, PLAUSIBLE)
File: :252-260 against :479.
Problem: the theta cut variation (dTh) moves the A_eff(theta) weighting, which is what delta_theta (dRange, dRange2, dSmear) and delta_align theta already bound. dFr (phi 1 to 359) overlaps delta_phi (the grid piles at 45 degree steps). All added in quadrature as independent. The nested-sample sd uses |u.err_var^2 - u.err_base^2| (:241), u.err includes errA parts (range, beam, model) that are common to both samples, so the statistical size of the shift is not errFit-only; use errFit.
Suggested check: recompute sd with errFit; report the sum with and without dTh and dFr.

### 5. Join overfill and failed-refit rows not flagged correctly (minor, CONFIRMED)
File: PErrorBudget.cpp:376-390 and :394-395, ReconAngleAll.cpp:499-503.
Problem: warning only for nJoin < nSel*nSeed (:394). A Misalign tree with duplicate (fEvent, trackNo, seed) rows (e.g. a rerun appended, or event ids repeated across files) gives nJoin > nSel*nSeed, last row wins, no warning. The key `fEvent*4096 + trackNo` has no check that trackNo < 4096. Failed refit rows (NaN, ReconAngleAll.cpp:501) are counted in nJoin and then reported at :395 as "no est neutron", which mislabels a failed refit; both are treated as unshifted, which biases delta_align low by that fraction. Also dTh/dPh are stored per component but nFinN needs both finite.
Suggested check: assert nJoin == nSel*nSeed, print the failed-refit count (nRowsBadFit from Misalign.h) separately.

### 6. Misalignment keeps the selection and hit assignment fixed (minor, PLAUSIBLE)
File: PErrorBudget.cpp:420-426, ReconAngleAll.cpp:489-504.
Problem: only the line fit is redone on the same hits. Tracks are not re-selected (theta 0 to 1 degree cut, KE, even/planes cut, seed road 5 mrad, tube cut), so migration across the theta cut and seed finder loss/gain are not in delta_align. Tracks missing from the nominal selection but entering after misalignment are not added. I did not read Misalign.h again; the single scale ANA_MISALIGN_MM (default 1.0) is an assumed size, not tied to a survey or alignment precision, so delta_align scales with a free input. I don't know the real alignment precision.
Suggested check: state the mm assumption next to the number and run seeds at 0.5 and 2 mm to see the slope.

### 7. Correlated terms in quadrature (minor, PLAUSIBLE)
File: :479, :483.
Problem: dRange, dRange2, dSmearUse, delta_align (theta) and dTh all come from the same recon theta versus truth A_eff(theta) mismatch; dPhi, dPhiBlk, dFr and delta_align phi from the same est n phi blur. Added as independent. Not the same as double counting every one, but the sum is an upper bound. No correlation matrix or a combined refit with all shifts together was done.
Suggested check: one refit with theta ranges at max, smear applied and phi shift together versus the sum in quadrature.

### 8. sd of sd and few seeds (minor, CONFIRMED)
File: :457-467.
Problem: rmsOf gives dErr (delta method) but al.d enters dSq (:483) with no error and with n seeds unknown here; with n small the sd of P is itself +-sd/sqrt(2(n-1)) (n 5 gives 35%). Also rmsOf takes sd^2/n out of the squared mean shift, which can lower d below the sd of the seeds for a real shift; the same estimator is not used for dPhiBlk/other terms. Not wrong, but quote the error and the seed count in P_table.
Suggested check: print n seeds and dErr beside delta_align in P_table.md.

### 9. Label of syst differs between F9 and PErrorBudget (minor, PLAUSIBLE)
File: FitCore.h:552 (syst = sqrt(err^2 - errFit^2), holds errAStat) against PErrorBudget.cpp:343 (errAStat in sigma_stat via sigTheta).
Problem: the same errAStat is "syst" on the F9 phi page and "stat" in PErrorBudget; no cuts, align, dPhi, dSmear on F9. The page P +- stat +- syst and the budget P table do not match term by term. I did not run both.
Suggested check: print errAStat in both and state the split once.

### 10. Missing sources (minor, CONFIRMED in code, not computed)
File: :261-267 lists efficiency, false asymmetry, seed road, plane weights, tube sigma, target H/C as "not computed". Not listed at all: ZDC KE smearing (the KE cut variation only moves the threshold, not the resolution), tracker position resolution (only misalignment is varied), analysing power scale beyond model A and k (kModelAFrac), beam polarisation PP truth uncertainty (README says PPValue). I don't know the sizes.
