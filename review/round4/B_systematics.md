# Reviewer B round 4, systematics

Files read: 5rootMacros/PErrorBudget.cpp (all of :90-610), ReconAngleAll.cpp :430-530, Misalign.h, FitCore.h :976-979. LCRC (read only): build/root/errBudget_P1_100m and errBudget_P0_100m plots/11_errorBudget/P_result.csv. No misalignment tree exists for those two runs (no delta_align rows), and I found no file with the delta_align 0.0385 +- 0.0065 test; that number is taken from the task text. Local build/root/misalign_test_local has cuts/misalign_tracks.root but no P_result.csv; not opened. Accepted items (headline P raw, CEPolY 0.9, P0 0.183 statistics, delta_cuts information only) are not reported.

## Round 3 fixes checked
- dPhiBlk out of delta_syst: PErrorBudget.cpp:328-329 (dPhiBlk information only, dPhiTot = dPhi), :483 deltas list has no block term, :493 dSystFix subtracts only dPhi and dSmearUse. OK. Numbers reproduce: P=1 run delta_syst 0.0860 = sqrt(0.0322^2 + 0.0676^2 + 0.0424^2) (delta_phi, delta_t, delta_model; delta_t = sqrt(0.0030^2 + 0.0229^2 + 0.0529^2 + 0.0351^2) = 0.0676). P=0 run 0.0176 = sqrt(0.0070^2 + 0.0161^2). No leftover block term.
- Headline delta_phi on all rows D_actual: :317 uses DactAll; :318 keeps the CE only value as dPhiCE, only in the csv (delta_phi_nframe_CE_rows 0.0363 against 0.0322). OK. P_all_fixed divides by the same DactAll (:591), so one D_actual now.
- Window drop: :104 drops 0, 180, 360 (1e-9 deg). Same rule as FitCore.h:979 BlockPhiKept. OK. It is a copy of the rule, not a call of BlockPhiKept; a change in one is not seen by the other (minor, not a finding).
- Round 3 finding 5 (join overfill, failed refit mislabelled) is NOT fixed, see finding 7. Round 3 finding 4 (cut sd uses u.err not errFit, :242) not changed; delta_cuts is information only now, so no result change.

## Every term in delta_syst (P_result.csv numbers, P=1 run, P raw 0.9885)
All terms are added in quadrature as independent (:483-490). Terms 1 to 4 and 7 are measured shifts or spans in the recon A_eff/phi; 5 and 6 are input parameter uncertainties.
1. delta_phi 0.0322 (:317). |P (D_actual all rows / D_range - 1)|, a signed bias (D_actual 0.967, range model about 1) taken as an absolute value. Correlated with 4 only through the est n frame. Not corrected in P raw, so counted once as an error. P_all_fixed corrects it and drops it (:493).
2. delta_theta est n range 0.0030 (dRange, errARange, FitCore.h).
3. delta_theta block grid range 0.0229 (dRange2, errARange2, :213).
4. delta_theta smear 0.0529 (dSmearUse = full signed shift when not applied, :331, :335). Same sign as 1 (both lower raw P).
5. delta_model 0.0424 (A, k corners).
6. delta_beam 0.0351.
7. delta_align (:487 only when the tree exists): sd about nominal P over seeds, mean shift included (:463). Not present in either LCRC run.
Not in delta_syst: delta_cuts 0.0683 (P=1) and 0.0194 (P=0), delta_phi_block 0.0200, delta_AP_tmismatch rows, Dtrack, f0 terms (those are in the P_Dcon_fixed and P_all_fixed rows only).
sigma_stat = errFit (+) sigma_phi1 (+) sigma_phi (+) sigma_theta (:346), with sigma_phi1 about 1e-6 and sigma_theta 0.0069, both negligible against errFit 0.129.

### 1. delta_theta_smear is the largest term and is mostly a track mismatch, not smear (important, CONFIRMED numbers, PLAUSIBLE cause)
File: PErrorBudget.cpp:159 (sm0 = wMean over all rows with a CE truth), :331, :335.
Problem: sm0 compares A(recon theta) with A(true CE theta) for every evClass 0 to 2 row that has a CE truth row. For class 1 and 2 rows the recon track is not the CE proton, so the difference is not a theta smear of that track. The P=0 run shows the effect: smearBias all rows -0.00705, CE rows only -0.00335 (factor 2.1). Class 1 rows alone give -0.026 to -0.036 with 32 to 38 rows. The P=1 CE-only value was not in the lines I read.
Failure scenario: delta_theta_smear 0.0529 is 38% of delta_syst^2 (0.0529^2 / 0.0860^2) and sets half of the P_all_fixed factor 1.21. If the CE-only smear (about half) is the real smear, the error is about 0.025 and P_all_fixed is about 2.5% lower.
Suggested check: print P_all_fixed and delta_syst with smCE.mean in place of sm0.mean, and the per class smear for class 2 (the csv lines were elided in my read).

### 2. The closure pulls do not validate the budget (important, CONFIRMED)
File: P_result.csv (both runs), PErrorBudget.cpp:491, :595.
Problem: P=1 raw pull -0.07 is small because raw P = 0.9885 is about +1.2 sd above what the known biases predict. f0 0.900, D_actual 0.967, smear factor 1/1.054 give an expected raw P about 0.83 (my arithmetic from the csv values, stat 0.129). With the corrections applied P_all_fixed = 1.197, pull +1.13, which is more than 1 sd from truth and above the physical bound 1. P=0: P = 0.183, stat 0.1298, delta_syst 0.0176, pull +1.40, also a bad measurement by the user's rule. Both runs are single 100M samples, so one 1.1 to 1.4 sd shift each is possible, but the budget cannot cover it: at P=0 every term in delta_syst scales with P and vanishes (finding 5).
Failure scenario: quoting "pull -0.07 at P=1" as a validation of delta_syst. The raw pull measures nothing about delta_syst, which is 0.086 against stat 0.129; dropping all of delta_syst changes sigma_total only from 0.155 to 0.129.
Suggested check: report the pull of the P-bias-corrected values (P_all_fixed 1.13, Dcon fixed 0.57) next to the raw one and say which is the closure test.

### 3. Known signed biases are added as errors in the headline total (important, CONFIRMED)
File: PErrorBudget.cpp:317, :331, :483, :493.
Problem: delta_phi and delta_theta_smear are corrections (P_all_fixed applies both and then drops them at :493), but in the headline P they are |shift| terms in quadrature. Both push the same way, so the shift on P is 0.0322 + 0.0529 = 0.085, while the quadrature adds only 0.062 to the total and the sign is thrown away. A bias is therefore both an error (headline) and a correction (P_all_fixed), depending on the row. This is deliberate for raw P, but the summary line at :525 prints "P = x +- stat +- syst" with these as symmetric errors.
Failure scenario: a reader takes P +- 0.086 syst as a two sided uncertainty; the real situation is P about 0.085 low from these two alone (plus f0). Quadrature sum is 27% below the linear one.
Suggested check: print "P raw, known downward shift 0.085 (phi 0.032, smear 0.053), uncertainty on the shifts" next to the headline, and use the sem of the corrections (dPhiCorrErr 0.0026, dSmearErr 0.0044) as the error once they are applied.

### 4. Overlap of three terms for the block theta grid (minor, PLAUSIBLE)
File: PErrorBudget.cpp:483 against csv rows delta_AP_tmismatch_block and delta_theta_block_range.
Problem: delta_theta block grid range (errARange2) 0.0229, the smear (recon block theta against true theta) 0.0529 and the row delta_AP_tmismatch_block 0.0249 (A_model/A_block = 0.975) are three views of the same A_eff(block theta) mismatch. delta_syst keeps two of them in quadrature as independent; the third is shown only. With the smear measured on block theta, the grid width is already inside it.
Suggested check: refit once with the block grid range at max and the smear applied together; compare with the quadrature of 3 and 4.

### 5. No additive systematic, and the false asymmetry is now computable (important, CONFIRMED)
File: PErrorBudget.cpp:264 (delta_false_asym "needs a P = 0 sim"), :445-453 (own comment: a coherent phi shift fakes a cos phi asymmetry).
Problem: every delta in the list is proportional to |P|. At P=0 delta_syst is 0.0176 only because P raw is 0.183; at truth 0 the same budget would give 0. The P=0 sim exists (P = 0.183 +- 0.130, 1.4 sd, bad measurement by the 1 sd rule, statistics accepted). The row at :264 still says not computed. An additive false asymmetry (misalignment, grid pile up at the 45 degree grid values that are not dropped, tracker acceptance) has no entry.
Failure scenario: a data P of 0.2 would get delta_syst about 0.02 while the P=0 sim, with its 100M events, can only bound an additive term at about 0.13 (1 sd) to 0.18 (central); the budget quotes nothing.
Suggested check: fill delta_false_asym with the P=0 result and its stat error (a limit, not a value); run misalign.sh on the P=0 sim, where delta_align is purely additive.

### 6. delta_align: not scaled with P, 1 mm assumed, sd-of-sd not carried (minor, CONFIRMED)
File: PErrorBudget.cpp:460-468, :487; Misalign.h:18-49.
Problem: rmsOf now gives dErr (sd of sd and mean shift, :464) as required in round 3, but :487 adds al.d alone, so delta_syst loses the error. 0.0385 +- 0.0065 (17%, consistent with about 20 seeds) moves delta_syst for the P=1 run from 0.0860 to 0.0943; +1 sd on it gives 0.0955, so no change in any conclusion. Larger points: (a) delta_align was measured at the P of whatever run it came from (the earlier test was P 0.7), the phi part is additive and the theta part scales with P (finding 5), but :487 uses it unscaled in a P=1 or P=0 budget; (b) the offsets are a fixed 1 mm isotropic vector per plane (Misalign.h:48-49), rigid planes, no tilt, no alignment residual from a track based alignment. I don't know the real alignment precision, so 0.0385 scales with an assumed input (round 3 finding 6 stands).
Suggested check: print n seeds and dErr beside delta_align in P_table.md; run 0.5 and 2 mm to get the slope.

### 7. Join key exact in principle, overfill and failed refits still unflagged (minor, CONFIRMED)
File: PErrorBudget.cpp:370-399; ReconAngleAll.cpp:432, :458, :499-510.
Problem: key = fEvent*4096 + trackNo, both from the same loop index trackNo of one pass (ReconAngleAll.cpp:432, :458, :500, :509), written before any later row drop, so selected rows always have their Misalign rows when both trees come from the same ReconAngleAll run (misalign.sh reruns it, so it does). Still: (a) :397 warns only for nJoin < nSel*nSeed; a rerun that appended rows or repeated event ids gives nJoin larger and the last row wins silently; (b) failed refit rows (NaN, ReconAngleAll.cpp:499-503) are counted in nJoin and printed at :398 as "NaN est n frame shift (no est neutron)", so the two causes are mixed and both are treated as unshifted, which biases delta_align low by that fraction; (c) trackNo < 4096 and ev vs fEvent type equality are not checked. I did not verify that ev equals the fEvent branch value of AnglesRaw (types not read).
Suggested check: assert nJoin == nSel*nSeed, print nRowsBadFit separately, assert max trackNo < 4096.

### 8. Bootstrap sd and errFit differ by 1.8 at P=1 (minor, CONFIRMED)
File: P_result.csv P_stat rows (P=1 run): errFit 0.1290, bootstrap sd 0.0717, ratio 0.556, flagged; P=0 run: 0.1298 against 0.1252, fine.
Problem: raw fit 0.9885 sits next to the bound, so the clamped bootstrap is truncated and errFit (curvature, sqrt(2/N)/|A| = 0.130 agrees) is the right number; the flag at :517 reads like a problem. The sd of the bootstrap itself (200 resamples, 5% relative) is not quoted. After correction (P_all_fixed 1.197) the stat error 0.156 is applied to a value outside the physical region.
Suggested check: use a profile likelihood interval at P=1, not errFit times factor.

### 9. delta_model and delta_beam enter a closure pull on a sim built with that model (minor, PLAUSIBLE)
File: PErrorBudget.cpp:213, :483; csv rows delta_AP_tmismatch (0.0002 +- 0.00046).
Problem: the sim measured the mean t of the model against the analysis: 0.03329 against 0.03331, ratio 0.99979. delta_beam 0.0351 and delta_model 0.0424 are parameter uncertainties for data, not a mismatch present in the sim. Inside a sim closure pull they widen the denominator (0.155 total, stat 0.129; without them 0.138) with no matching bias. The A and k corners (A+sA, k+sk) and (A-sA, k-sk) assume full positive correlation; I don't know the real covariance.
Suggested check: print the closure pull with and without delta_model and delta_beam, and say which is the sim closure.

### 10. Missing sources, unchanged (minor, CONFIRMED in code)
File: PErrorBudget.cpp:262-269, not in the list at all: ZDC KE smearing (the KE cut variation moves a threshold, not a resolution), tracker hit resolution (hitSigmaMm; only misalignment is varied), tracker efficiency (listed, not computed), cross-section factor (CEXS enters only the f0 dilution, not P), polarisation truth PP. I don't know their sizes.

Count: 10 findings.
