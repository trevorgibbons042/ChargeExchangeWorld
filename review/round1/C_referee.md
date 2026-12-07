# Reviewer C (referee), round 1

Checked against code, `build/root/newPhysics_801_1m_xs100_0.4m/25GeV/4block` (P_result.csv, scan_stats.csv, cut_CE.root) and one scratch ROOT macro (scratchpad p.C, nothing written to the repo by it).
Process error to disclose: while preparing that macro I ran `cp 5rootMacros/*.h .` inside the run folder above, which overwrote its header copies (FitCore.h, CeTracks.h, ...) with the current 5rootMacros versions. Those copies are what rsync puts there, so I expect no change, but I cannot prove the old copies were identical. Re-run the rsync from CLAUDE.md for that folder if in doubt. No other write outside this file and scratchpad.
Not verifiable here: the LCRC logs cited by D (Full_50GeV_4block.o7885285, Ana_mis100m.o7891715, ErrB_100m.o7891813 etc.) are not in the repo or ~/Downloads, so every D timing number is UNCLEAR. Raw sim files of the 1b run are gone, so D2 cluster counts are unchecked.

## (1) Ranked VERIFIED findings with the action

### 1. Headline P is raw: measured dilutions are not applied (important, CONFIRMED) [A1, B2, A2]
File: FitCore.h:487-488, 540-546; PErrorBudget.cpp:263-292, 395, 440-455.
Evidence: P_result.csv xs100 megaCut: P = 0.6130, f0 0.9656, D_actual 0.9524 (+-0.0022), D_block 0.9969, smearBias -0.003947 (shift of P +0.0231), "total applied dilution" 0.999997, `delta_phi_nframe` 0.000267. So the est-n phi dilution really present (4.8 percent) is not corrected and not in the error (applied 0.0003 percent), while `delta_theta_smear` 0.0231 is a known signed shift, added to dSyst as if it were an uncertainty (B2 true: deltas list at 395 holds dSmear and dPhiBlk, both flags false).
Failure scenario: any sample with more events. Stat 0.126 hides it now (pull -0.66); the shortfall is a bias, so at 10x events (stat 0.04) the pull is about -2 to -3 from the 0.087 shortfall alone.
Number that changes: P, P - P_true, pull, delta_syst (the smear term 0.023 and dPhiBlk 0.0038 leave the quadrature sum, 0.0414 becomes about 0.033).
Smallest check: set `kApplySmearBias = true`, replace D by D_actual (A-weighted, see 8) in `AddAErrToP`, rerun only `root -l -b -q 'PErrorBudget.cpp+O'` in a copy of the folder, compare P and pull. Do it in a copy, not the run folder.
Caveat on A's arithmetic: A multiplies f0 * Dtrack * D_actual * ratio = 0.862 and gets expected raw 0.603. Finding 2 below shows Dtrack should not be in that product; without it the product is 0.887, expected raw 0.621 (measured 0.613). The size of the shortfall is therefore about 11 percent, not 12 to 14. The error scale of the run (0.126) cannot tell these apart.
A's "18x" in the title of A2 is loose: 4.76 percent (D_actual) against 0.31 percent (D_block) is 15x, against D from the n-frame range model (0.0003 percent) it is far more. Direction and conclusion hold.

### 2. Dtrack divided out in P_all_fixed is not a dilution of P (important, VERIFIED by logic, size not run) [B9, also invalidates part of A1]
File: PErrorBudget.cpp:263-269, 482-488; P_result.csv `P_all_fixed` ("P / (f0 * Dtrack * D_block) and the A_eff smear shift", factor 1.10856).
Evidence: f1 - f0 = 0.0006 (CE + CE mix 0.9662 against CE only 0.9656), so almost none of the 2.8 percent of CE protons without a pure track sits in a fit track as a mixed track. They are lost (N) or already inside the 1 - f0 non-CE part. A lost CE proton does not dilute the cos modulation of the others.
Failure scenario: P_all_fixed carries an extra factor 1/0.9724 = 1.028 above the truth. With f0, D_actual and 1/0.9645 only, P = 0.613 / (0.9656 * 0.9524 * 0.9645) = 0.691, closer to 0.7 than the quoted 0.679/0.9524 = 0.714.
Smallest check: tally nPureCEEv/nTrueCEEv only for events passing the megaCut event cuts and compare to f0 of the same sample (CE-in-fit-sample fraction); if nothing changes, drop 1/Dtrack from `fAll`.

### 3. delta_phi measured by a coherent +-h shift is near zero by construction (important, CONFIRMED numbers) [B3]
File: PErrorBudget.cpp:275-290.
Evidence: P_result.csv delta_phi: P at -h 0.613211, P at +h 0.612676, half span 0.00027. D_actual says P is low by 4.8 percent (about 0.03).
Failure scenario: delta_phi (0.0038 incl. block) understates the phi term by about 8x; the true effect is a random smear, not a rigid shift.
Number that changes: delta_syst phi term; with item 1 applied, the remaining uncertainty is the error of D_actual (0.0022 relative, 0.0014 on P), not the half span.
Smallest check: replace by |P / D_est * D_actual - P| or a refit with phi smeared by the measured (phi_est - phi_true) distribution of CE rows; print next to the half span.

### 4. Generator level CE sample already gives P about 0.5, truth 0.7 (important, CONFIRMED, cause unknown) [A4]
File: 1cc/5generator.cc:115-135, cut_CE.root `ChargeExchange_values`.
Evidence, my own fit: unbinned density 1 + P A cos(phi), phi = CEPhiNeu(LastTheta, LastPhiLab, CENDir*), A = LastAP, carbon CE rows, N = 24,922: P = 0.513 +- 0.060 (A got 0.523 +- 0.076; error differs, both more than 2.4 sd below 0.7; mine is 3.1 sd). <CEPolY> = 0.632, <CEPolX> = 0.002. scan_stats pCE (recon CE) 0.549 +- 0.084, 0.589 +- 0.097, 0.609 +- 0.136: all below 0.7 as well.
Failure scenario: item 1's "corrected P should come out at 0.7" is an unproven target. If the CE sample itself is at about 0.73 of PPValue, corrected P of 0.69 to 0.71 overshoots, i.e. the closure would be a coincidence of two errors. Raw P 0.613 divided by the product 0.887 gives 0.691; with a generator level factor 0.73 it would be 0.94 (not seen either), so the two cannot both be right at this statistics. I do not know which.
Smallest check (run on the Mac, read only): same fit per block and per `CECreator`; then a P = 1 run and a P = 0 run of the sim at 100k (user decision, needs sim time).

### 5. Best BDT cut and pull are picked against the truth with a purity-diluted P (important, CONFIRMED) [A3]
File: F9_PlotReconNew.cpp:523-530, FitCore.h:1107.
Evidence: scan_stats.csv xs100: 1_noCuts pAll -0.00009 +- 0.00089 (nB 2.96M); 4_Theta0_1 0.0792 +- 0.0224; 6_megaCut 0.6130 +- 0.1309. `best` = the BDT cut with |pAll - ppv| smallest, using the true P to choose the cut.
Failure scenario: selection by the quantity to be validated; picks the highest purity cut, not the best sigma_P, and the later closure on that cut is circular.
Smallest check: change the criterion to smallest errAll (or highest FOM) and see whether the chosen index changes on a finished BDT scan; no sim needed.

### 6. delta_align uses the sd over seeds, mean shift is left out, definition changes with nSeed (important, CONFIRMED) [B6]
File: PErrorBudget.cpp:384-387 (`al.d = one ? |pShift| : mP[0].sd`), summary string "mean P shift ... (note, not in the error)".
Failure scenario: a plane offset set that tilts the whole tracker gives a coherent cos(phi) shift that is the same for all tracks of a seed; the sd over seeds about their mean removes the part common to the sample average only if shifts average to zero over seeds. With 20 isotropic seeds the mean is near the nominal shift only on average; the quantity wanted is the rms about nominal, sqrt(sd^2 + shift^2). Output changes from |shift| (1 seed) to sd (2+), inconsistent.
I did not run it (no misalign output with seeds was inspected), so the size is unknown.
Smallest check: `ANA_MISALIGN_NSEED=20 ANA_MISALIGN_MM=1.0` in a copy of the 100k folder, print pShift and sd; if |pShift| is above sd/sqrt(n) use the rms.

### 7. Misalignment model is not a physical alignment model (important, CONFIRMED model) [B7]
File: Misalign.h:18-20, 41-49; ReconAngleAll.cpp:462-494; PErrorBudget.cpp:350-358.
Evidence: isotropic 3D vector of 1.0 mm (`ANA_MISALIGN_MM` default, no survey tie), same size in z as in xy; lab-frame block-fit dTheta/dPhi added to est-n-frame theta and phi (comment at "small angle approximation"); `std::fabs(q.thDeg + dth)` folds negative theta; shifted tracks are not re-cut (`a track with no row is not shifted`).
Failure scenario: for a track with small lab theta the lab dPhi is large while the n-frame phi shift for the same transverse move is not; delta_align overstates (or understates, by ratio theta_lab/theta_n) depending on track. The size is not known.
Smallest check: rerun with 0.05, 0.2 and 1.0 mm and check delta_align scales linearly; then redo with (tx, ty) shifts applied before the n-frame rotation.

### 8. Block-grid theta range error is declared and summed but never assigned (minor, CONFIRMED) [A6]
File: FitCore.h:481 (errARange2), 490-505 (sLo2, sHi2), 1104 (pSyst sums errARange2).
Evidence: grep for errARange2 gives only declaration and the sum at 1104, no assignment; `AMean::RangeErr`/`Err` do not use sLo2/sHi2. CLAUDE.md and the AMean comment say the second range is "added in quadrature".
Failure scenario: page syst and PFit.err omit the block-grid slope range. Size unknown.
Smallest check: print |sHi2 - sLo2| / (2n) for the megaCut sample (one line in PErrorBudget.cpp, in a copy), compare to RangeErr (A_eff delta_theta 0.0003).

### 9. Quoted errors are inconsistent between sources (minor, CONFIRMED) [A7]
File: FitCore.h:546-547, 1103-1105, F9_PlotReconNew.cpp:514-520.
Evidence: `r.errPhi = |p|(1/d1 - 1)` is put in `err` although the same shift is already corrected in `p` (CLAUDE.md: biases are not in the error). scan_stats megaCut: errAll 0.130855 vs statAll 0.126220 and systAll 0.034188: sqrt(0.12622^2 + 0.03419^2) = 0.1308, so here they agree to 4 digits. They differ by the A-error terms in other rows I did not compare, so I only confirm the code path, not a visible difference.
Smallest check: for every scan_stats row compare errAll against sqrt(statAll^2 + systAll^2).

### 10. Cut variation shifts beyond statistics are measured and not in delta_syst (important, CONFIRMED for the cut part; the t-mismatch part is REFUTED) [B1, partly]
File: PErrorBudget.cpp:301 (comment), 395.
Evidence: P_result.csv delta_planes_cut: even planes cut P 0.828 +- 0.194 against base 0.613, shift 0.215 against statistical size 0.143, "shift beyond statistics" 0.1605, "largest shift beyond statistics" 0.1605. Not in `deltas`, so P +- stat +- syst (0.0414) stays unchanged. That shift is 1.1 sd of its own noise (0.215/0.143 = 1.5 of the nested error). Others are 0 by the floor at zero.
REFUTED part: "t mismatch is a known bias left out". The t-only ratio is 1.0004 (value on P 0.00024, negligible). The block ratio 0.9645 is the same quantity as smearBias (A_block -0.110052 vs A_model -0.106147, difference 0.003905 vs smearBias 0.003947), which is already in dSyst as `delta_theta_smear`.
Failure scenario: the "even planes" cut is a different sample (N 4833 of 10738), so part of the shift is the loss of events with fewer planes; a flat 0.16 would be too much, a judgment for the user.
Smallest check: user decides whether the planes cut is a systematic; if yes add `max` of beyond-statistics terms, rerun PErrorBudget only.

### 11. Dtrack and smear are measured on a sample that is not the P sample (important, CONFIRMED) [B10, A11]
File: PErrorBudget.cpp:263-269 (tally, no cuts, CE protons only), 117 (smearOf: `q.cls == 0 && q.ceIdx >= 0`), 257-258 (cosD: cls 0 and `q.r1`).
Evidence: Dtrack from the whole run, D_actual and smearBias from CE rows (cls 0) with `r1` for D_actual, then applied to all rows of the P sample (cls up to 2). Recon is all recon protons by project rule.
Failure scenario: the 3.6 percent smear and 4.8 percent D_actual are assumed to hold for non-CE tracks (3.4 percent of the sample here: f0 = 0.9656), so the effect is small at this purity but not zero.
Smallest check: tally the three quantities on the cut sample, A-weighted by sum(A_i D_i)/sum(A_i); compare.

### 12. Newton clamp and local curvature at low N (minor, CONFIRMED code; numbers PLAUSIBLE) [A9]
File: FitCore.h:549-562 (clamp at 556), PErrorBudget.cpp:157-182.
Evidence: code clamps to [-1, 1] and `errFit = 1/sqrt(-d2lnL)`. P_result.csv has `atBound` warning logic at 440. The 0.4m run numbers (errFit 1.333, bootstrap 0.78) I did not reproduce; for xs100 errFit 0.12622 vs bootstrap 0.130936 agree.
Smallest check: bootstrap sd of the 0.4m 1M folder (the number is already in its P_result.csv).

## (2) REFUTED

- B1 part "t mismatch left out": the t-only ratio is 1.0004, the block ratio is the smear, which is in dSyst (see item 10).
- B4 "double counting makes sigStat inflated, important": the mechanism (errFit and sigma_AP) is real but sigma_AP is 0.0039 against errFit 0.1262, so sigStat changes by about 0.00006. Demote to minor; bootstrap 0.1309 is not smaller than sigStat. Not a result-changer.
- A's product 0.862 as the expected dilution: not refuted as arithmetic, but wrong to include Dtrack (item 2).

## (3) UNCLEAR and what is missing

- B5 range and smear same source: dRange 0.0017 and dSmear 0.0231 differ by a factor 13, so double counting is at most 0.0017 in quadrature on 0.0414 (about 0.04 percent); dBeam and dModel correlation through the same A(p) is plausible but I did not trace it. Minor either way.
- B8 join key: code reads as stated (`continue` on non-finite refit, unshifted track on missing row); I did not check uniqueness of fEvent across thread files or the nJoin printf of a real run.
- B11 variation floor, B12 missing sources: B12 confirmed by the `not computed` rows in P_result.csv (efficiency, false asymmetry, seed road, plane weights, kTubeSigmas, H/C target). B12 extras (tracker pixel resolution, ZDC smearing, apScale) I did not check. No numbers available.
- A5 truth P keys unused: PPSigma clamp is in 5generator.cc:116-124 as stated; I did not grep the macros for the other keys. Default values give no failure here.
- A8 plain mean D vs A-weighted, A10 recon CE only fits in F3/F7, A11 smear on CE rows only (see 11), A12 beam constants from cwd (code at FitCore.h:65-76 confirmed; the merge failure not run): all PLAUSIBLE, no number.
- A: pCE 0.549 (scan) against 0.513 (my generator fit): different samples (recon CE, 23,639 vs 24,922 rows), the errors overlap.
- Speed D1, D2, D3, D7, D8, D9: no logs available, saving unverified. D1 (pipelining) is a large code change and needs a second set of buckets in memory (an out of memory risk the F9 comment in plot.sh already mentions at 100 GB+); cannot change results if read and write use independent buffers, but I did not read the bucket code.

## (4) Speed findings

- D4 plot.sh:28 CONFIRMED: `ANA_NTHREADS=$(( NCPU / 4 ...))` set before `run 'F9_PlotReconNew.cpp' &`, and without `ALL_PLOTS` no other lane runs, so F9 gets a quarter of the cores while the comment says "5 lanes". The saving is not credible as a number (F9 serial share unknown, no log) and the same file notes F9 can die with no message on a 100 GB+ cut_angles_all.root out of memory, so more threads might trigger that. Result effect: none expected (thread count changes only the order of floating point sums, as under implicit MT already). Verdict: do the one test run D proposes on a finished folder, not a blind change.
- D5 compile in the `run_all.sh` path CONFIRMED by code (run_lib.sh `+O` per macro, one after the other, rsync excludes `*_cpp.*`). The about 100 to 150 s per folder rests on logs I cannot see. Starting the three plot macros' `.L` in the background (nice) at the top of run_all.sh cannot change a result and is the safest change in D's list; plot.sh's own compile step then finds them up to date.
- D6 run_all.sh serial: CONFIRMED that count and CalcAPandT could run side by side (run_norecon.sh does). Saving about 14 s is credible. The claim that CutPlots events can run beside ReconAngleAll is contradicted by the comment in run_all.sh (39 s alone and 4 s alone against 61 s side by side on a test) and they read the same raw files; they write different files (cut_CE.root, cut_blocks.root vs cut_angles_all.root, cut_events.root) so results do not change, but the saving is unproven and likely negative. Only the count||CalcAPandT part is safe.
- D2 evidence: the comment in ReconAngleAll.cpp:47-48 (11.6 s cold, 3.3 s cached for 8 files) is in the code as D says; the 38.9 s per group is only in the logs I cannot read.
- D3 (compression level or zstd): changes the file size and read time, not values; it does change the output file. Needs the 100k test D proposes.

## Verdicts
- physics: ESCALATE (A4 generator-level P 0.513 +- 0.060 against 0.7 has no known cause and decides what "closed" means; needs the user for a P = 0 / 1 sim)
- systematics: ITERATE (items 1, 2, 3, 6, 10 are code changes plus one rerun of PErrorBudget.cpp; apply dilutions first, then recheck the budget)
- speed: ITERATE (only the compile start and count||CalcAPandT are safe to apply now; the rest needs measurements on LCRC that this review cannot make)
