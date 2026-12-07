# Reviewer B round 1, systematics

Read: PErrorBudget.cpp (all), Misalign.h lines 1-120 only (the tool truncated the rest; the per-track join and refit were checked in ReconAngleAll.cpp 455-500), F8_TrackerFits.cpp header, FitCore.h lines 477-545, run_errbudget.sh, misalign.sh. No errBudget_P07* folder exists under build/root. I did not run anything and did not see any P_result.csv numbers, so no finding below quotes a size.

Term list (what dSyst and sigStat contain, PErrorBudget.cpp:300-402)
- sigStat = errFit (+) sigPhi1 (+) sigPhi (+) sigTheta, all quadrature, treated independent.
- dSyst = dPhi (+) dPhiBlk (+) dRange (+) dSmear (+) dModel (+) dBeam (+) dAlign, all quadrature, treated independent.
- Outside the sum, own rows only: five cut/fit-range variations, t mismatch (dTmis, rTB), bootstrap sd, Dcon, Ddelta_CEXS, Dtrack, D_actual.

### 1. Cut variations and t mismatch are measured and then left out of delta_syst (important, CONFIRMED)
File: PErrorBudget.cpp:301 (comment), 395, 227-237, 198-199, 209.
Problem: dKE, dTh, dPl, dHit, dFr and the t-mismatch ratio (rT, rTB, "P_code = P_true * A_model / A_code") are computed, written to P_result.csv, and never enter `deltas`. The t mismatch is a known bias of P (ratio of model A to analysis A on the CE rows), neither corrected nor added.
Failure scenario: rTB differs from 1 by several percent, or a cut variation moves P by more than its statistical size. The headline "P +- stat +- syst" and the pull in P_summary stay unchanged, so a biased P looks closed at a small total error.
Suggested check: print dSyst with and without max(dKE,dTh,dPl,dHit,dFr) and |P*(rTB-1)|; decide per item correct (bias) or add (uncertainty).

### 2. Known biases that are not applied are reported as uncertainties (important, CONFIRMED)
File: PErrorBudget.cpp:292, 395; FitCore.h:487-488, 541-543.
Problem: dSmear = |P (A/(A-smear) - 1)| and dPhiBlk (half span from shifting phi by +-h2) are added to dSyst, but kApplySmearBias and kApplyBlockPhiDilution are both false, so P is not corrected for either. Both are signed, one-sided, measured shifts. The summary itself prints "would shift P by ... (not applied)" and "both in delta_syst".
Failure scenario: smear shifts A_eff by a fixed sign. P sits low by that shift and the total error is widened by the same amount in quadrature. Pull looks fine with an error twice what it needs, or hides a real offset (a +-1 sd rule would flag the bare P).
Suggested check: set both flags true, rerun, compare P to pTrue; keep only the uncertainty on each correction (sem of the smear mean, sem of D_block).

### 3. delta_phi (+-h coherent shift) probably does not measure the phi dilution uncertainty (important, PLAUSIBLE)
File: PErrorBudget.cpp:275-290.
Problem: every track's phi is moved by -h or +h (same sign for the whole sample) and P refit with a cos fit. A coherent shift of a symmetric distribution changes the fitted cos amplitude only at second order (cos h) and the sin part is not fitted, so P(+h) and P(-h) are nearly equal and |P(+h)-P(-h)|/2 is near zero. The real dilution is a random smear (sin h / h), which is what the correction D1 already applies to P.
Failure scenario: dPhi comes out far smaller than the true uncertainty of the D1 correction. The D1 correction assumes a uniform miss over the estimated range, while Dact (actual mean cos of est-n phi minus true-n phi, line 257-258, 271) is computed, shown as "not applied" and its difference from D1 is in no error.
Suggested check: print P(-h), P(+h) (already in P_result.csv delta_phi rows) and D1 against Dact; use |P/D1*Dact - P| or an h-smeared refit as delta_phi.

### 4. sigma_AP added to errFit double counts the A_i spread (important, PLAUSIBLE)
File: PErrorBudget.cpp:300-302, 300 vs FitCore.h:527.
Problem: sigTheta = errAStat = ap * std(A_i)/sqrt(N)/mean(A). The unbinned likelihood already uses each track's own A_i, so errFit already carries the spread of A over tracks. The table text says "sigma_AP may overlap errFit". It is then added in quadrature to errFit and to sigPhi (std(D_block)/sqrtN), which is also a sampling error of a mean that the likelihood sees track by track.
Failure scenario: sigStat is larger than the bootstrap sd (bs.sd, 200 resamples, computed at 180-182 and printed but not used). Pull and the stated stat precision are inflated.
Suggested check: compare sigFit, bs.sd and sigStat in the printout; if bs.sd is near errFit, drop sigTheta, sigPhi and sigPhi1 from sigStat.

### 5. delta_theta range and delta_theta smear describe the same recon-versus-true theta error and are both added (important, PLAUSIBLE)
File: PErrorBudget.cpp:189, 292, 395, 463.
Problem: dRange is half the A_eff span over the est-n frame theta range (the allowed miss of the theta). dSmear is the mean A(recon)-A(true) of the CE rows (the actual miss). Both are the same source and are added independently. dBeam and dModel (k in A(p)) are also correlated through the (1-exp(-k p)) factor, and are summed in quadrature as independent.
Failure scenario: syst overstated if the range covers the smear, or the correlated sum is wrong by the sign of the covariance. I did not verify the sizes.
Suggested check: refit with theta moved by the true-n theta (CE rows) and with the range; see whether the range already brackets the smear.

### 6. delta_align takes sd of P around the seed mean and leaves the mean shift out (important, CONFIRMED)
File: PErrorBudget.cpp:384-387, 399.
Problem: al.d = mP[0].sd, the sample sd over seeds about the mean of the seeds. The mean shift (al.pShift = mean(P_seed) - P_nominal) is printed as "note, not in the error". With one seed the code uses |shift|, with 2+ seeds it uses the sd, so the definition changes with nSeed. A misalignment bias is a coherent cos(phi) effect (the code's own per-seed print at 373-382 says so), so the mean shift is a systematic, not noise.
Failure scenario: mean shift of -0.02, sd 0.005. delta_align reported as 0.005, P effectively biased by 0.02 per realisation. Added to dSyst at 0.005.
Suggested check: use sqrt(sd^2 + pShift^2) (rms about the nominal) and report it for every nSeed; apply the sd/sqrt(2(n-1)) error to that rms.

### 7. Misalignment model: isotropic 1 mm per plane, theta and phi shifts transferred from the lab frame (important, CONFIRMED model, PLAUSIBLE effect)
File: Misalign.h:18-20, 41-49; ReconAngleAll.cpp:466-494; PErrorBudget.cpp:348-358.
Problem: (a) The offset scale is a free parameter (ANA_MISALIGN_MM, default 1.0 mm) with no link to a survey or sensor spec. (b) Isotropic 3D means z gets 1/sqrt(3) of each draw and xy get the same, but real plane offsets are xy tens of um and z hundreds. (c) No plane tilt or rotation, no tracker-to-beam-axis or target offset (a global tilt makes a coherent cos phi shift, the dominant fake P). (d) dTheta and dPhi are lab-frame block-fit differences, added to est-n frame theta and phi (comment at 306, "small angle approximation"). Phi shift in the lab frame equals the transverse shift divided by theta_lab. The n-frame phi shift is the same transverse shift divided by theta_n. For tracks with theta_lab != theta_n the shifts differ by their ratio, and for tiny theta_lab the lab phi shift is large (up to +-180) and this is not the n-frame shift. (e) abs(thDeg + dth) at 357 folds a negative theta, and the theta cut and the 1-hit and plane cuts are not re-applied to shifted tracks, so migration across the 0 to 1 degree edge is lost.
Failure scenario: tracks at small theta_lab get large dPhi while the same transverse move in the n frame is small, so phi-only P spread is overstated; tracks near theta 1 degree never migrate out of the cut.
Suggested check: apply the shifts as vectors in the (tx, ty) plane before the n-frame rotation; rerun with 0.05 mm and 0.2 mm and check delta_align scales linearly.

### 8. Join of Misalign to AnglesRaw: exact only if (fEvent, trackNo) is unique and every row exists; nothing checks it (minor, PLAUSIBLE)
File: PErrorBudget.cpp:322-337; ReconAngleAll.cpp:457, 490; Misalign.h:23.
Problem: key = fEvent*4096 + trackNo is collision free for trackNo < 4096. Rows with no Misalign match get shift 0 silently (the nJoin print is compared with nSel*nSeed only in a printf, no abort). The Misalign rows are filled before AnglesRaw rows, but skipped when a seed refit is non-finite (line 485 `continue`), so some seeds give 0 shift for a track instead of a missing value. Uniqueness of fEvent across threads and across multiple runIDs in one folder is assumed and I did not verify it (Geant4 event IDs are unique inside one run, 7run.cc writes per thread files).
Failure scenario: a missing seed row counts as dTheta = dPhi = 0, which lowers the P spread slightly. Two runs merged in one folder would collide keys, and byEvent.emplace at line 82 keeps the first.
Suggested check: assert nJoin == nSel*nSeed; fail or print fraction of zero-filled tracks.

### 9. P is corrected by Dcon and Dtrack in P_all_fixed, but Dtrack is an efficiency, not a dilution (important, PLAUSIBLE)
File: PErrorBudget.cpp:263-269, 482-488.
Problem: fAll = (1/f0) (1/Dtrack) (1/Dblk) A/(A-smear). f0 is the CE-only fraction of the fit tracks (evClass 0 over all, the P sample), so mixed or impure CE tracks already sit in class 1 and lower f0. Dtrack = pure CE tracks over true CE tracks with 2+ hits is a loss of CE tracks, which lowers N, not P. Dividing P by it applies an impurity (which f0 already measures) twice.
Failure scenario: P_all_fixed overshoots, for example P_all_fixed > P_true by about 1/Dtrack on top of 1/f0. Its error terms (yFix) are built on the same factors.
Suggested check: compute f0 only on the sample (it is) and drop 1/Dtrack, or define Dtrack inside the megaCut sample; compare P/f0 to P_true.

### 10. Dtrack and Dcon use selections that differ from the P sample (important, CONFIRMED)
File: PErrorBudget.cpp:263-269 (no cuts, CE protons only), 184-186, 117, 257-258 (CE rows only), 138 (all recon rows).
Problem: Dtrack sums nPureCEEv, nTrueCEEv over all events with no KE, theta, hit or plane cuts, and only for CE child protons. The P fit uses all recon protons of the megaCut sample. smearOf and D_actual use CE rows only. dSmear and D_block apply to all rows. The user rule says recon samples use all recon protons, not CE only.
Failure scenario: Dtrack of the whole run (including large angle, low KE tracks) is not the purity of the theta 0 to 1 degree, KE 90% sample. Smear is measured on CE rows but background tracks have a different recon-to-true theta relation.
Suggested check: tally Dtrack on events passing the megaCut event cuts (nTrueCEEv per event with the same row filter).

### 11. Uncertainty on an uncertainty: only delta_align gets it, and the others have none (minor, CONFIRMED)
File: PErrorBudget.cpp:387, 663-664, 218-220.
Problem: al.dErr = d / sqrt(2 (n-1)) is right for a Gaussian sd with n seeds (n = 20 gives about 16%). It is written to dAlign only. dKE etc. use sd = sqrt|err_var^2 - err_base^2| and floor at zero (sqrt(max(0, dP^2 - sd^2))), which biases small shifts to zero and has no error. nSeed = 1 gives |shift| with an empty error. u.err in the variation function (line 218, "base P" row) includes errA (model, range, beam terms), so sd is larger than the pure statistics of the nested sample and "shift beyond statistics" is understated.
Failure scenario: a variation shift of 1.2 sd of its own noise reports 0. The default of 20 seeds reports delta_align with a 16% error that is never propagated into dSyst.
Suggested check: use u.errFit (not u.err) in the nested sd; give the variation shifts an error.

### 12. Missing systematic sources (important, CONFIRMED by the not-computed list and by absence in the sum)
File: PErrorBudget.cpp:238-245, 440.
Missing from delta_syst: tracker efficiency (not computed, needs another sim), false asymmetry from a P = 0 sim (not computed; this is the check that would catch the coherent-shift and cut-edge fakes in findings 1, 7), seed road, plane weights, kTubeSigmas, H/C target mix. Not mentioned at all: tracker pixel resolution, ZDC energy smearing (/zdc/resStochastic, resConstant, only the KE cut variation touches it, with no change of the smear itself), the analysing power scale `apScale` (read from settings at 73 and used only as input, so an apScale error is not varied), and NPCrossSectionFactor (enters only through dCEXS in the Dcon rows, not in delta_syst).
Failure scenario: P closure on P_true looks acceptable because the sum holds only the items that are cheap to compute; a >1 sd miss is then attributed to missing terms instead of a bias.
Suggested check: run the P = 0 sim and the +0.7/-0.7 pair first; it measures the false asymmetry for all terms at once.
