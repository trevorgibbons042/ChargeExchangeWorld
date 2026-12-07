# Reviewer C, referee, round 4

Read first: both A and B describe BlockPhiKept as dropping 0, 180 and 360. The code on disk now keeps 180 again (FitCore.h:975-980, "undone on the user's request"; only 0 and 360 within 1e-9 deg are dropped). PErrorBudget.cpp:104 now calls BlockPhiKept. So the round 3 "180 dropped" statements in A and B are stale, and any P_result.csv from the LCRC errBudget runs (made with 180 dropped) no longer matches the current code. Rerun before quoting numbers.
Accepted items (headline P raw, CEPolY 0.9, P0 0.183 statistics, delta_cuts not in delta_syst, 45/135 spikes) not reported. The deleted delta_align 0.0385 test file is not counted.

## Verdicts per finding

### A
- A1 window rule copied, not shared: REFUTED now. PErrorBudget.cpp:104 calls `BlockPhiKept(ph)`; F9_PlotReconNew.cpp:345 and DtrackCheck.cpp:48 call it too. One rule in three places.
- A2 other grid spikes stay: REFUTED as a finding (45/135 accepted by the user, neutron spread smooths them). The 90 and 270 values were not covered by the acceptance note; no evidence either way, I did not run the histogram.
- A3 three row selections, nRecoEv recomputed in F9 vs stored column: UNCLEAR. Not traced by me (F9 passes() not read). Check is cheap, see below.
- A4 "not verified" items: closed for :483 (no block term, B and I read it: deltas list at :483 holds dPhi, dRange, dRange2, dSmearUse, dModel, dBeam).

### B
- B1 smear 0.0529 uses all rows: CONFIRMED in code (PErrorBudget.cpp:121-129 wMean over every row with ceIdx >= 0 and cls <= 2; :159 sm0; :161 fit and :331 use sm0, smCE at :160 is rows only). The "about twice the CE only" number I did not reproduce (needs the csv on LCRC; did not read it). Whether it is wrong is UNCLEAR as physics: the all-rows choice was a round 2 decision (comment :121) and the fit itself runs over all rows (:146 maxCls 2), so the A_eff mismatch of those rows is what enters P. B's "not a smear, a mismatch" is a labelling issue. Action: if the user wants the CE-only definition, one line change at :159; otherwise relabel the row. Changes: delta_theta_smear (0.0529), delta_syst (0.0860), P_all_fixed factor. Smallest check: print P_all_fixed and delta_syst with smCE.mean in place of sm0.mean on the existing P=1 folder (rerun PErrorBudget only).
- B2 closure pulls do not validate the budget: CONFIRMED as a reporting point, no code change. P_all_fixed above 1 (1.197) is a statistic outcome of 1.1 sd with corrections; I did not verify the 0.83 expectation. Minor.
- B3 signed biases as errors in headline: CONFIRMED in code (:331, :335 with kApplySmearBias false at FitCore.h:487, :317, :493). It is deliberate (comment :332). Reporting minor only.
- B4 overlap of block-grid range, smear and tmismatch rows: UNCLEAR. Plausible double count of 0.0229 with 0.0529; not traced. Check: refit with range at max and smear together.
- B5 no additive systematic / delta_false_asym not computed: CONFIRMED (row at :264 says needs P=0 sim; every delta scales with P). Needs user decision, see ESCALATE.
- B6 delta_align no sd-of-sd, no P scaling: PARTLY CONFIRMED. dErr is computed (:468) and written to the csv rows (:747, :788) but `deltas.push_back({..., al.d})` at :487 adds al.d only; adding an error on an error to a quadrature sum is a convention, not a bug, so not a defect. No P scaling: CONFIRMED (al.d is a P shift from the run's own P, :456-468). At P=1 irrelevant; at P=0 the phi part is additive so scaling would be wrong anyway. Fixed 1 mm input: CONFIRMED assumption (Misalign.h), already round 3 finding 6.
- B7 (round 3 finding 5) join overfill and failed refit labelling: CONFIRMED unfixed. :397 only warns when nJoin < nSel*nSeed; a duplicated Misalign row (rerun that appended) makes nJoin larger, the last write wins silently (:383-392 writes slot, nJoin++ regardless). Failed refits are written as NaN rows (ReconAngleAll.cpp:499-503, `nRowsBadFit`) but the reader prints them at :398 as "no est neutron", mixing two causes; both stay unshifted. nDup (:396, :399) covers duplicates in the selection only, not in the Misalign tree. Result changes: delta_align biased low by the NaN fraction (size not measured, I don't know). Smallest check: after a misalign run, print nJoin, nSel*nSeed, nRowsBadFit; assert equal.
- B8 bootstrap vs errFit at P=1: CONFIRMED, harmless (bound clamp). Minor.
- B9 delta_model/beam in sim closure pull: PLAUSIBLE, reporting only.
- B10 missing sources: CONFIRMED list, sizes unknown.

### D
- D1 ANA_FILES_PER_PASS, about 12 s fixed per group: CONFIRMED in code that default is 8 (ReconAngleAll.cpp:248) and each group makes nShards = NThreads() shard files and trees (:251, :309-310, :878). The 12 s fixed cost comes from the 38k-event log; I did not open the log. Saving 12 s x groups removed is credible; 38M run 96 s at 16, 144 s at 32. Result safety: the comment at :242 says each event lives in one output file, so tracks of a group are complete; grouping by files does not change rows. Caveat: bucket memory per group scales with files per pass, not measured; and row order across groups changes the order of rows in cut_angles_all.root. If any macro relies on entry order matching between runs (WithEntryNumber users, Misalign key uses fEvent so safe), that needs a check. Best saving, lowest risk. Do it with an env var only first.
- D2 CutPlots precompile: CONFIRMED as unused chance. run_all.sh:11 says CutPlots is not on the bg list for fear of two builds of one .so; CutPlots.cpp is only built at :31 and nothing else builds it (plot.sh skips compile with PLOT_COMPILED, :49), so a build started at t=0 and waited before :31 cannot race. Saving up to about 45 s is plausible, not measured (49 s fixed on 38k events could include ROOT start). Cannot change results (same macro, same flags). Also the CalcAPandT bg compile at :15 is the pattern.
- D3 prefetch started at top of group: CONFIRMED in code (:253-254 starts it before the read, joined at :880). Saving of about 120 s is PLAUSIBLE only; read times flat across groups (11.3, 12.5, 11.6 s) suggest the cache is not helping, or the read is CPU bound, which would give no gain. Move the start after the read (after tFit0, :311) is safe for results. Measure first.
- D4 F8 beside CutPlots events: PLAUSIBLE, core contention makes real saving smaller. Results unchanged. PErrorBudget needs cut_CE.root so only after CutPlots events.
- D5 128 threads slower than 32 for F8 and PErrorBudget: UNCLEAR, confounded with script version, as D itself says. Test with ANA_NTHREADS 32/64/128.
- D6 to D9: minor, D8 (lane failure not reaching exit status) CONFIRMED in code reading of run_all.sh:50-54 (status is plot.sh's only); not re-read in plot.sh.

## Ranked CONFIRMED findings
1. B7 misalign join overfill and NaN refits not separated (PErrorBudget.cpp:383-399): add asserts and separate bad-fit count. Changes delta_align, not run in current LCRC budgets.
2. Stale numbers: the LCRC errBudget P_result.csv files predate "180 kept" (FitCore.h:975-980). Rerun PErrorBudget and F9 on both before reading any number in A, B.
3. D1 ANA_FILES_PER_PASS 16 or 32: about 100 to 150 s on a 38M run; test RSS first.
4. B1 smear definition (all rows vs CE rows): decision for the user, one-line switch at :159.
5. B5 additive false asymmetry not in the budget; P=0 sim available (needs user decision on how to quote).
6. D2 CutPlots background build before :31 in run_all.sh: up to about 45 s, no result change.
7. D3 prefetch after the read: up to about 120 s only if the cache holds; measure.
8. B6 delta_align at P scaling and 1 mm assumption: minor, reporting.

## Verdicts
- physics: PASS (A1 refuted, A3 a cheap check; rerun with 180 kept to refresh numbers).
- systematics: ESCALATE (B1 smear definition and B5 additive systematic are the user's call; B7 to fix in code).
- speed: ITERATE (do D1 and D2, measure D3 before changing).
