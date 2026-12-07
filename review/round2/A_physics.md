# Reviewer A, physics, round 2

Read-only. Code read: FitCore.h, PErrorBudget.cpp, 1cc/5generator.cc, 1cc/9stepping.cc, CalcAPandT.cpp, CUTS.md, round 1 A, C and fix notes. I ran no ROOT, read no run data, so every number below is quoted from round 1 and any claim not traced in code is PLAUSIBLE. Headline P raw is accepted (README) and not reported.

## Round 1 physics fixes, checked in the code
- Dtrack out of P_all_fixed: OK. PErrorBudget.cpp:506-509 (`useTrk = false`, factor is fCon / Dblk x smear only).
- errPhi out of err: OK. FitCore.h:548-549 (`err = sqrt(errFit^2 + errA^2)`), field comment :481.
- RangeErr2 into errA: OK. FitCore.h:505, 532, 534. Effective only if callers fill sLo2/sHi2; `Add(a)` and `Add(a, lo, hi)` set them equal to a (:491-492), so the term is 0 for those callers (not verified which callers use the 5 argument Add).
- atBound: OK. FitCore.h:553-559, 591.
- delta_cuts: present, PErrorBudget.cpp:404-406. See finding 4.
- all-row smearBias and D_actual: computed at :259-265 (`smearAll`, `DactAll`) and used for P_all_fixed at :508 only (smear). See findings 1 and 2.
- est-n-frame misalignment: delta_phi now |P (Dact / d1.mean - 1)| at :290. See finding 2.
- delta_align rms about nominal: OK. PErrorBudget.cpp:394-396.

## Findings

### 1. P_all_fixed still divides by D_block, not by the measured est-n phi dilution (important, CONFIRMED in code, size from round 1 numbers)
File: PErrorBudget.cpp:508 (`/ (Dblk > 0 ? Dblk : 1.0)`), :265 (`DactAll` computed, never used), :290.
Problem: the factor takes D_block (0.9969) and ignores D_actual (0.9524, round 1 C finding 1). The 4.8 percent est-n dilution is in the raw P, in no correction, and in the syst only as the half difference `dPhi`.
Failure scenario: xs100 megaCut, P_all_fixed 0.688 / 0.9524 = 0.722, 0.022 above 0.7 and the closure at 100M events (stat about 0.013) is then a 1.7 sd miss in the other direction. The label "P_all_fixed" says all dilutions fixed and it is not.
Suggested check: print P / (f0 x DactAll x A/(A - smearAll)) next to P_all_fixed. If it sits on 0.7 the closure is the sum of the corrections, if not the gap is in finding 3 below.

### 2. delta_phi uses the CE rows D_actual and the model D of the sample, while the correction would use all rows A weighted (minor, CONFIRMED)
File: PErrorBudget.cpp:278 (`Dact = mCos.mean`, CE rows, unweighted), :265 (`DactAll`, all rows, A weighted), :290.
Failure scenario: non-CE rows (about 3.4 percent, f0 0.9656) carry no cos(phi_true) with their own phi, so their D is not 0.95; the fit amplitude is a weighted mean over rows, and `dPhi` and the correction disagree by whatever DactAll differs from Dact. Size unknown, I did not compute it.
Suggested check: print Dact and DactAll together in the P_result.csv rows (already in the summary string :460) and use one.

### 3. Count based f0 is not the amplitude dilution of a fixed A_eff fit (important, PLAUSIBLE)
File: PErrorBudget.cpp:186 (`f0 = nCls[0] / nCls[2]`, counts), :285 (fit with fixed mean `B.a`), FitCore.h:569, 577.
Problem: with one fixed A (mean over the sample) the expected raw amplitude is P_true x f0 x <A>_CE / A_fixed, with A_fixed the mean over all rows, and the smear term is separate. Non-CE tracks have their own theta distribution and so their own A. f0 x <A>_CE/<A>_all is not f0 unless A is flat across the classes.
Failure scenario: if <A>_all differs from <A>_CE by a few percent (non-CE tracks at other theta), `fCon` over or under corrects by that amount, and the pull moves by that fraction of P.
Suggested check: print <A>_CE and <A>_all on the megaCut sample and compare f0 to f0 x <A>_CE/<A>_all. If they differ, define the dilution as sum_CE A / sum_all A.

### 4. delta_cuts mixes real P shifts from purity with systematic uncertainty, and bias terms are added to dSyst and also corrected (important, PLAUSIBLE)
File: PErrorBudget.cpp:210-226 (`variation`), :405-406, :508-511.
Problem 1: a cut change (KE 85/95, theta 0.8/1.2, even planes, hits) changes f0 and so the raw P by f0 (cut) / f0 (base). `variation` (:218-219) subtracts only the statistical size of the shift. A purity driven shift is a known correction (P / f0 per sample), not an uncertainty.
Problem 2: `dSmear` (:301) and `dPhi` (:290) are signed biases that are added to dSyst as uncertainties (:406), and `pFix` corrects the smear and Dblk and then uses the same dSyst (`yFix` :511). The bias is counted once as a correction and once as an error.
Failure scenario: dSyst is inflated, so the pull of the corrected P is too small (round 1 note: dSyst 0.0414 to 0.1688, mostly delta_cuts). A real 3 sd offset would be hidden.
Suggested check: do `variation` on P / f0 of each variant (f0 from the same rows) and drop dSmear and dPhi from yFix; recompute the pull.

### 5. Cut variations take the maximum of several noisy shifts (minor, CONFIRMED in code)
File: PErrorBudget.cpp:218-220, 224.
Problem: sd is `sqrt(|err_var^2 - err_base^2|)`, which assumes nested samples; the KE, theta and even plane cuts are nested but 85 percent KE and 1.2 degree theta variants add events with errors below base, so |.| hides the sign. dMax is the maximum over 2 variants.
Failure scenario: the quoted delta_cuts is biased upward by taking the largest of noisy numbers. Size unknown.
Suggested check: bootstrap each variant, or use the paired difference over the shared rows.

### 6. Generator level P 0.51 against 0.7: most likely code side causes, in the order to test (important, PLAUSIBLE, cause not proven)
File: 1cc/9stepping.cc:97-99 (`cePol = track->GetPolarization()` of the neutron track at its CE step), 1cc/5generator.cc:114-135 (spin draw), CalcAPandT.cpp:79-82 (CE angles in the neutron frame).
Numbers from round 1: carbon CE, N 24,922, <CEPolY> 0.632, fit with LastAP 0.513 +- 0.060 (C) or 0.523 +- 0.076 (A). By code the generator mean polarization is exactly PPValue (5generator.cc:122-125, unpolarized part has zero mean y by the symmetric phi, :128-133; PPSigma 0 in this run). The per event scatter of CEPolY is about 0.5, so its mean error is about 0.003 and 0.632 is not a fluctuation: the neutron spin read at the CE step is already 10 percent low.
Causes to test, ranked:
 a. Zero polarization neutrons. A neutron created in an earlier inelastic interaction is a new G4Track with default polarization (0,0,0) unless the model sets it. If about 10 percent of the CE neutrons are such secondaries, <CEPolY> falls to 0.63 and the fit amplitude falls by the same factor (0.7 x 0.903 = 0.632). Test: tabulate <CEPolY> and P by `CECreator` (column 12, 9stepping.cc:95-96, "primary" against others) and by vertex z (column 15, :100); in the P = 1 run <CEPolY> should be 1 for primary and 0 for the secondaries.
 b. Remaining factor 0.513 / 0.632 = 0.81 is not the spin. Candidates: the model's phi (`LastPhinew`, column 6) is measured against another axis than the neutron frame of `CEAnglesNeu` (CalcAPandT.cpp:80), or the model's modulation uses another A than `LastAP`, or the model uses only the spin component normal to its own scattering plane with the neutron direction not along z (beam divergence, earlier scatters). Test: fit the CE rows three ways, phi = LastPhinew (model phi), LastPhiLab and neutron frame phi, each with LastAP. The one that gives P = 0.632 shows the right frame. With P = 1 the same fits give the modulation response of the model directly (sign, size, offset phase of cos).
 c. Phase offset. Fit cos(phi - delta) with delta free on the CE rows. delta far from 0 means the spin axis in the neutron frame is not +y, and a fixed cos fit then loses cos(delta) of P.
 d. P = 0 run: P must be 0 +- stat for every sample and frame. A significant nonzero P there is a false asymmetry from the analysis (acceptance, frame), not from the generator.
 e. Dilution by neutrons that already scattered elastically: spin stays along lab y while the direction tilts, so the transverse component is P cos(tilt); small unless tilts are tens of degrees. Test: restrict to CE rows with CENDir within 1 degree of z.

### 7. Truth P used in the comparison is PPValue only (minor, CONFIRMED)
File: 1cc/5generator.cc:118-125, 137-141; PErrorBudget.cpp:73 (`pTrue = settings.at("PPValue")`).
Problem: unchanged from round 1 finding 5 (PPSigma, IPAxis, SolenoidDeg, PrecessDeg, AnglePrecess unused in pTrue); the truth note rows were added (fix report) but pTrue is still PPValue. With the defaults of this study it is correct.
Failure scenario: a run with SolenoidDeg 30 compares to 0.7 instead of 0.606.
Suggested check: write PTrue to settings.csv from the generator and read it in PErrorBudget.cpp:73.

### 8. Unpolarized spin draw is not isotropic (minor, CONFIRMED, no effect on P by code)
File: 1cc/5generator.cc:128-133.
Problem: RandomTheta uniform in (-pi, pi) used as a polar angle gives |sin| weight on the poles (spin concentrated along +-z), not cos(theta) uniform.
Failure scenario: no change in mean y, so P is unaffected for a spin linear model. If the model has a term that depends on the spin magnitude in the transverse plane (spin^2), the unpolarized fraction is not a clean zero. I do not know whether the model has one.
Suggested check: use cos(theta) uniform and see that P at P = 0 does not move.

### 9. Rows with CE truth but not the CE proton enter D_actual and smear as if they were CE (minor, PLAUSIBLE)
File: PErrorBudget.cpp:259-265 (loop `q.ceIdx >= 0`, no cls test).
Problem: a non-CE track of an event that has a CE truth row is compared with that event's CE proton phi and theta. Its est phi has no relation to the CE phi, so cos(ph - ce phi) is about 0 for those rows and `DactAll` and `smearAll` are lower or noisy compared with the CE only numbers.
Failure scenario: DactAll differs from the CE value by the share of such rows times 1; if this share is the 3.4 percent of f0 the A weighted factor shifts by up to 3 percent and the printed "all rows" row is not a dilution of the CE modulation.
Suggested check: print the count of rows by cls inside the loop and the two means by cls.

### 10. Phi fit range and normalization (minor, no failure found)
File: FitCore.h:571-585. N(P) uses the full range from lo to hi and the density is 1 + P A cos(phi) over it, so excluded phi (the 0 trim, `phiTrim`) is consistent. The sign, the fixed A and the Newton step are as derived in round 1. Not verified for a non flat acceptance in phi beyond the round 1 numbers (cos mean +0.0003 +- 0.0004, no cuts, N 2.96M).

## Not verified
- Anything about the model source (G4ChargeExchange, not in the repo), so 6a to 6c are tests, not conclusions.
- No numbers recomputed, no macro executed.
