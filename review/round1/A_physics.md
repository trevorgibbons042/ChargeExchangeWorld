# Reviewer A, physics, round 1

Method: derived the fit myself (density (1 + P A cos phi) / N(P), score and curvature in `UnbinnedPFromCos`, FitCore.h:564-590, are correct; Newton step, sign of A, and fixed mean A all give P unbiased to first order when the acceptance is flat). Then checked numbers in `build/root/newPhysics_801_1m_xs100_0.4m/25GeV/4block` (settings.csv PPValue 0.7, 1M neutrons) with small ROOT scripts of my own (scratchpad only, nothing written to the repo).

### 1. Headline P, pAll, pCE and every pull leave out biases the code itself measures (important, CONFIRMED)
File: FitCore.h:487-488, 536-548; PErrorBudget.cpp:292, 403, 441-455; plots/11_errorBudget/P_result.csv (xs100 run, 6_megaCut).
Problem: `kApplySmearBias = false` and `kApplyBlockPhiDilution = false`. The purity f0, Dtrack and the actual est-n phi dilution are "shown, not in the sums" and never applied.
Failure scenario: measured factors are f0 = 0.9656, Dtrack = 0.9724, D_actual = 0.9524, A_model / A_block = 0.9645. Product 0.862, so the expected raw fit is 0.7 x 0.862 = 0.603. Headline P = 0.613 +- 0.126, which matches. The row `P_all_fixed` (f0, Dtrack, D_block and smear applied) gives 0.679, and 0.679 / D_actual = 0.714. So the quoted P is low by about 12 to 14 percent and the quoted syst (0.041, 6.8 percent of P) cannot cover it. The pull of -0.66 only passes because sigma_stat is 0.126. At 10x the events the same code gives a pull near -6.
Suggested check: apply all four factors in one place and rerun the closure on the xs100 run; or add the measured shifts to delta_syst. Quote the pull only against the corrected P.

### 2. The applied est-n phi dilution is 18x smaller than the measured one (important, CONFIRMED)
File: FitCore.h:508-516 (`PhiRange`), 540-546; PErrorBudget.cpp:271, 451.
Problem: `PhiRange::D` assumes the true phi is uniform inside +-h with h the worst-case envelope of the tube corners. The measured dilution of CE rows is `D_actual = <cos(phi_est - phi_true)>`.
Failure scenario: xs100 megaCut, P_result.csv: D from the range model is about 0.9997 (delta_phi_nframe 0.00027), D_actual = 0.9524 +- 0.0022. Correction applied is 0.03 percent, real dilution 4.8 percent. P stays low by 4.8 percent and the quoted `delta_phi` (0.004) is also 12x too small.
Suggested check: replace D with the measured `D_actual` (per sample, from CE rows, A-weighted), or show that the envelope model agrees on a P = 0.7 high-statistics run.

### 3. "pull" and the best-BDT-cut choice compare a purity-diluted P with PPValue (important, CONFIRMED)
File: FitCore.h:1107 (pull vs `gPTrue` on every `PhiCosFit` page); F9_PlotReconNew.cpp:523-530 (best cut = pAll closest to ppv); F9_PlotReconNew.cpp:514, 520 (scan_stats pAll).
Problem: the all-recon sample contains non-CE tracks with no asymmetry, and pAll is not divided by f0.
Failure scenario: scan_stats.csv xs100: 1_noCuts nB = 2,959,757 against nS = 24,694, pAll = -0.0001 +- 0.0009 (pull -784 against 0.7); 4_Theta0_1 pAll 0.079 +- 0.022 (pull -28); 6_megaCut 0.613 (pull -0.7). The pull printed on the plot is meaningless below purity near 1. Choosing the BDT cut with pAll nearest the truth uses the truth to pick the cut, so the later "closure" is circular and picks the cut with the highest purity, not the best P.
Suggested check: divide by f0 (and the other dilutions of finding 1) before the pull, and pick the cut by sigma_P or FOM.

### 4. Generator level closure already fails at truth angle and truth A (important, CONFIRMED measurement, cause unknown)
File: 1cc/5generator.cc:115-135, 1cc/9stepping.cc:93-99 (LastAP, CEPolX/Y); I fitted `cuts/cut_CE.root` ChargeExchange_values.
Problem: with no reconstruction at all, all 24,922 carbon CE events at CEPHI_NEUFRAME and their own LastAP (mean -0.1178) give P = 0.523 +- 0.076, 2.3 sd below 0.7. The recon-free `pCE` columns in scan_stats.csv are all below 0.7 (0.549 +- 0.084 noCuts, -1.8 sd; 0.635, 0.554, 0.589, 0.580, 0.576, 0.609 in the others). Mean CE track polarization <CEPolY> = 0.632, not 0.7.
Failure scenario: any correction applied downstream (finding 1) would overshoot, since part of the deficit is upstream of the analysis. Cause I do not know. Candidates I did not test: depolarisation of the neutron before its CE (earlier interactions or CE in an upstream block), the G4ChargeExchange model's use of the spin (source not in the repo, so I could not check the sign and linearity), the clamped Gaussian when PPSigma > 0.
Suggested check: fit the CE sample per block and per previous-interaction flag; print the neutron spin at the CE pre-step; run PPValue = 1 and PPValue = 0.

### 5. Truth P is only PPValue; PPSigma, IPAxis, Solenoid, Precess, PolarizationIndex are not used (important, CONFIRMED that they are unused; failure PLAUSIBLE)
File: 1cc/5generator.cc:115-157; 1cc/7run.cc:138-143 (written to settings.csv); 5rootMacros/*.cpp, *.h (no read of these keys, grep empty); FitCore.h:1052, F9_PlotReconNew.cpp:163, 586, 637; PErrorBudget.cpp:73.
Problem: the fit is a pure cos(phi) with y spin. With `/Polarization/PPSigma` > 0 each event gets clamp(Gauss(PPValue, sigma), -1, 1), whose mean is not PPValue near +-1. A SolenoidDeg rotation about x leaves P cos(SolenoidDeg) along y; a nonzero IPAxis x component or precession shifts the phase of the cos(phi). With `PolarizationIndex` > -1 PPValue is ignored but settings.csv still carries PPValue (default 0).
Failure scenario: PPValue 0.9, PPSigma 0.2 gives an input mean below 0.9; SolenoidDeg 30 gives a truth projection of 0.866 P. The pull and the BDT cut choice compare to the wrong number.
Suggested check: compute the truth from CEPolX/CEPolY or from the generator (mean of the drawn PPNumber times the axis projection) and write it to settings.csv as PTrue; refuse a run whose phase keys are nonzero.

### 6. Block grid theta range error is never computed (minor, CONFIRMED)
File: FitCore.h:481 (`errARange2`), 490-505 (`sLo2`, `sHi2`), 523-547, 1104.
Problem: `errARange2` is declared and summed in `pSyst` but never assigned in `AddAErrToP`, and `AMean::RangeErr` and `Err` ignore `sLo2`, `sHi2`. Every caller feeds them (F9:498, PErrorBudget:125).
Failure scenario: the block grid slope range of theta is dropped from `PFit.err`, `systAll` and the page syst. Size unknown, I did not compute it.
Suggested check: add `errARange2` from `|sHi2 - sLo2| / (2n)` or delete the field and the feed.

### 7. Quoted errors are inconsistent between sources (minor, CONFIRMED)
File: FitCore.h:546-547 (`errPhi` added to `err` while the same shift is already corrected in `p`), 1103-1105 (page stat = errFit only, page syst uses `biasPhi`), F9_PlotReconNew.cpp:514-515, 520 (scan_stats `err` = `uf.err` includes errAStat, `statAll`/`systAll` exclude it); PErrorBudget.cpp:302 (sigma_stat adds sigma_AP and sigma_phi as statistics).
Problem: CLAUDE.md says biases are corrected and not added to the error, but `err` holds `errPhi = |p|(1/D - 1)`. The same P gets three different "total" errors.
Failure scenario: scan_stats errAll (used for the BDT scan pulls) is not sqrt(statAll^2 + systAll^2); the page pull uses the page total and the budget pull another.
Suggested check: one function returning (stat, syst, total) used by the page, scan_stats and the budget.

### 8. Phi dilution uses the plain mean of D, the signal weights by A (minor, PLAUSIBLE)
File: FitCore.h:510-515, 540.
Problem: the cos amplitude is the A-weighted mean of D (sum A_i D_i / sum A_i). Tracks at small theta have the largest phi range and the smallest |A|.
Failure scenario: samples with a wide theta range (1_noCuts) correct P with a D too low. With D near 1 (megaCut) the effect is negligible.
Suggested check: accumulate sum A_i D_i in `PhiRange`.

### 9. Newton fit clamps P at +-1, errors not Gaussian at low N (minor, CONFIRMED numbers)
File: FitCore.h:549-562 (clamp at 556); PErrorBudget.cpp:157-182, 425-429.
Problem: with sigma(P) above about 0.5 the likelihood maximum is cut at +-1 and `errFit = 1/sqrt(-d2lnL)` is a local curvature.
Failure scenario: run newPhysics_801_1m_0.4m, N = 102 fit tracks: errFit 1.333, bootstrap sd 0.780. The quoted stat error is 1.7x the observed spread, and the mean of such fits over seeds is biased toward the middle. Block scan points with few events (PlotBlockScan.cpp) inherit this.
Suggested check: for N below a threshold quote the profile-likelihood interval, or drop the point. For the xs100 run (N = 10,738) errFit 0.1262 vs bootstrap 0.1309 vs sqrt(2/N)/|A| 0.1254 are consistent; I did not run multiple seeds, so I do not know the spread over seeds.

### 10. Recon CE only fits remain in F3 and F7 and are compared with the truth (minor, CONFIRMED)
File: F3_ReconCalcVals.cpp:216-222 ("Reconstructed CE protons", CalcVals trees), CalcAPandT.cpp:43, 100-113 (one `isFromCE` track per CE event), F7_SecondaryCE.cpp:255, F9_PlotReconNew.cpp:482-516 (sample 0, `pCE`, `pMix` columns).
Problem: the project rule is that recon samples are all recon protons. These fits use CE only, or CE plus mix, and PhiCosFit prints a pull against PPValue on them.
Failure scenario: they have no background and pass the closure at purity 1 (pCE columns), while the all-recon P of finding 3 does not, so the pair looks like a good closure for the wrong reason. Titles say "CE", so only the pull and the scan columns mislead.
Suggested check: tag these pages "CE only (not the recon sample)" and drop the pull on them.

### 11. smearBias measured on CE rows is applied to the all-recon sample (minor, PLAUSIBLE)
File: F9_PlotReconNew.cpp:354, 371-387, 511, 563, 585; PErrorBudget.cpp:115-118, 138.
Problem: `smearBias = mean(A(recon theta) - A(true CE theta))` over evClass 0 rows only, then used for `AMean` of samples 1 and 2 (all tracks). Non-CE tracks have no true CE theta, and their A should be zero-weighted in the signal anyway.
Failure scenario: if background rows have another recon theta distribution, the correction (3.7 percent of A in xs100, smearBias -0.00395) is wrong for them. Only matters once `kApplySmearBias` is turned on (finding 1).
Suggested check: apply it with weights f0, or correct only the CE part of the amplitude.

### 12. Beam constants come from the current directory at load time (minor, PLAUSIBLE)
File: FitCore.h:65-76 (`BeamSetting`, `kBeamMomentum`, `kBeamKE`, `kBeamMomentumSD`), F11_PhiMerged.cpp (merges several run folders, uses the cwd settings.csv).
Problem: a macro started outside the run folder, or a merge of runs at different energies, silently uses the cwd (or 25 GeV/c fallback; the warning exists only for `BeamMomentum`) for A_eff, t, the beam spread error and the KE cut.
Failure scenario: merging a 25 GeV and a 18 GeV run computes A_eff of both at one p.
Suggested check: read per-run beam in the merge, and error out instead of falling back.

## Checked, no failure found (numbers only)
- Flat acceptance in phi: mean cos(phi_est) of evClass 2 tracks, no cuts, N = 2,959,757 is +0.00029 +- 0.00041 (sin: +0.00027); CE only N = 23,639 is -0.0312 +- 0.0046 (sin +0.0048). The phi = 0 exclusion drops 19 rows, 15 rows sit at 180 degrees, no bias at this size.
- Cuts (KE on zdcKEAllD, theta 0 to 1 deg in the est-n frame, nRecoEv == 1, planes, hits per plane) act on quantities that do not depend on phi or on the sign of P, by the code at FitCore.h:201-207.
- A_eff by the code at the true CE theta matches LastAP: ratio 1.0004 (PErrorBudget delta_AP_tmismatch, 10,369 rows).
