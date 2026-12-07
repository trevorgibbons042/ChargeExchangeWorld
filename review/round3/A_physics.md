# Reviewer A, physics, round 3

Limits: round2/A_physics.md and C_referee.md contain only context-mode search stubs (no findings text), so round 2 fixes were checked from fix_report.md and the code. I did not read the G4ChargeExchange model source (outside the repo), did not open the LCRC run, and did not run anything.

## Round 2 fixes in the code
- P_all_fixed uses all-rows D_actual: PErrorBudget.cpp:587 (`u.dil / DactAll`, applied once, smear via `A/(A-smearAll)`). CONFIRMED present.
- dPhiBlk: PErrorBudget.cpp:479 (in deltas) and :763 (row text "|P| std(D_block)/D_block"). Present; first order, overlaps delta_phi n frame (as fix report doubt 2). Not re-derived.
- est-n-frame delta_align: PErrorBudget.cpp:348 (N-frame shifts used, lab frame kept as *Lab rows). Present; not run with real Misalign data.
- Failed refits write NaN rows: ReconAngleAll.cpp:499. Present; runtime not verified.
- SplitPErr: FitCore.h:551-554, stat = errFit, tot = err, syst = sqrt(tot^2 - stat^2). Present and consistent with AddAErrToP (FitCore.h:549).

## Findings

### 1. CEPolY mean 0.900 at P=1: most likely secondary neutrons have polarization 0 (important, PLAUSIBLE)
File: 1cc/9stepping.cc:97-99 (CEPolX/Y = `track->GetPolarization()` of the neutron at the CE step), 1cc/5generator.cc:122-126 and :159 (only the primary gets SetParticlePolarization), 5rootMacros/F7_SecondaryCE.cpp:75-76,104-105 (beam neutron vs secondary histogram, TrackID==1).
Problem: the generator sets the spin of the primary only. Geant4 gives hadronic secondaries (neutronInelastic, protonInelastic, ...) polarization (0,0,0), and nothing here copies or transports spin to them. A secondary neutron that does CE therefore has CEPolY = 0 and, in the model, presumably no analysing power direction. The all-CE mean is (1-f)*1 + f*0 with f the secondary share of CE (F7 prints it as `fracSec`). A mean of 0.900 means f of about 10 percent if the primary is exactly 1.
Failure scenario: P=1, PPSigma=0, every primary has pol = IPAxis = (0,1,0), precession 0. Primary CE shows CEPolY = 1; secondaries show 0; mean 0.9. Truth-angle P 0.936 is then near the same dilution (0.936 +- 0.058 is 0.9 within 1 sd, not 1).
Suggested check: read the hYprim and hYsec means in plots/2_polarization/3_CEpolY_distribution.pdf legend. Primary must be 1.000, secondary 0. Then truth P of beam-neutron CE only, and compare nSec/(nPrim+nSec) to 10 percent.

### 2. PPSigma clamp would also give mean pol below 1 (minor, PLAUSIBLE)
File: 1cc/5generator.cc:119-120.
Problem: `clamp(Gauss(PPValue, PPSigma), -1, 1)` with PPValue = 1 has mean 1 - 0.399 PPSigma (the upper half of the gauss is folded onto 1). Default PPSigma is 0 (5generator.cc:12), so no effect unless the P=1 run set it.
Failure scenario: PPSigma 0.25 would give mean pol 0.90, exactly the observed gap. I did not find a mac setting it (grep of 3mac/nColsnRows/51.mac and 1cc only), I did not check the P=1 run's settings.csv.
Suggested check: `PPSigma` in build/root/<P=1 run>/settings.csv. PErrorBudget.cpp:539 prints a note but its pull still uses PPValue, so with PPSigma != 0 the truth P is wrong by the clamp bias.

### 3. Fit range drops phi exactly 0 or 360, not 180 (important, PLAUSIBLE)
File: FitCore.h:976 (`kBlockPhiLo = 0, kBlockPhiHi = 360`, comment "protons with phi exactly 0 or exactly 360 are left out"), likelihood normalisation FitCore.h:575-583 (flat acceptance over [lo,hi]).
Problem: the block grid piles recon phi on multiples of 45 degrees (CLAUDE.md). Excluding the spike at phi = 0 (cos = +1) but keeping the spike at exactly 180 (cos = -1) removes only the +cos side. Unbinned model 1 + P A cos(phi) assumes a flat acceptance, so the missing +x spike reads as a negative cos modulation.
Failure scenario: a fraction s of tracks sits exactly at phi 0 and is dropped, while the 180 tracks stay; fitted P is shifted by about -2 s A-weighted (sign negative). It cannot explain the positive +0.18 at P=0, and would make a corrected analysis move P up, not down. Size not computed.
Suggested check: count rows with phi == 0, == 180, == 90, == 270 in the all-recon P=0 sample; refit with the same exclusion at 0 and 180 (and 90, 270, symmetric).

### 4. Recon P0 = 0.183 vs truth-angle -0.035: not explained by anything I verified (important, PLAUSIBLE)
File: F9_PlotReconNew.cpp:1100 (`UnbinnedP(phiAll, aMean, kBlockPhiLo, kBlockPhiHi, ...)`), FitCore.h:571-599.
Problem: truth 0 +- 0.060 (CE only) versus recon 0.183 +- 0.130 (all recon protons) is +1.39 sd from 0, a bad measurement by the project rule. The recon sample contains the truth-angle CE sample plus non-CE tracks, so the two are strongly correlated and the independent noise is about sqrt(0.130^2 - 0.060^2) = 0.115. The difference 0.218 is then about 1.9 sd, mild but in the direction of a recon-specific bias, not a pure fluctuation.
Candidate causes in the code, none confirmed: (a) flat-in-phi acceptance assumption, any x-asymmetric tracker or ZDC acceptance, beam offset (5generator.cc:88-91 gives x sigma 5.5 micron, negligible) or misalignment gives a cos component; (b) the non-CE recon protons get the same A_eff as CE protons (A fixed to A_eff, FitCore.h:573), so any cos(phi) in the background is read as P; (c) grid pile-up (finding 3).
Failure scenario: a flat true phi with a 5 percent x-acceptance asymmetry, A_eff about 0.4, gives P_fit about 0.05/0.4*2 of order 0.2 with no polarization.
Suggested check: fit cos(phi) amplitude of the non-CE recon protons alone and of the recon protons whose truth is CE, in the P=0 run; compare to the truth-angle CE value. Repeat on a few seeds, a bias stays, a fluctuation does not.

### 5. Truth P of the comparison is PPValue only (minor, CONFIRMED)
File: 1cc/5generator.cc:122-125, PErrorBudget.cpp:515-539.
Problem: truth for P=1 is the beam fraction PPValue, but the CE-neutron mean polarization is lower (finding 1), so with a P=1 run the "truth" P of the pull is above the polarization of the neutrons that actually did CE. A 0.9 truth shifts the pull of the recon P=0.9885 by about +0.1/err.
Suggested check: use mean CEPolY of CE events (the F7 number) as the reference truth next to PPValue.

### 6. Unpolarized spin draw is not isotropic (minor, CONFIRMED)
File: 1cc/5generator.cc:128-133. RandomTheta uniform in (-pi, pi) with sin/cos is not uniform in cos(theta). Mean of each component is still 0, so no bias on P, only on any later use of the z or the spin length distribution (all unpolarized spins have unit length).
