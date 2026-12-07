# Reviewer A, physics, round 4

## Round 3 fixes verified in code
- BlockPhiKept: FitCore.h:978-980, drops 0, 180, 360 within 1e-9 deg plus the open (0,360) window. OK.
- F9 inFit: F9_PlotReconNew.cpp:345 uses BlockPhiKept. OK.
- PErrorBudget select: PErrorBudget.cpp:103-104, same three values, 1e-9 deg. OK (inline copy, not the function, see 1).
- DtrackCheck: DtrackCheck.cpp:48 now calls BlockPhiKept (the earlier "0/360 only" note in fix_2 is stale). Same EventCut as Cuts{} (ke 0.90, theta 0 to 1, avgOne, firstTrack, no even). OK.
- dPhi on all rows: PErrorBudget.cpp:288 DactAll, :316; dPhiTot = dPhi at :329; dPhiBlk is information only (:328, :559). Not in deltas at :483 by the grep, I did not read :483 in full. OK as far as read.
- run_all.sh:51-54 and run_norecon.sh:34-37 exit with plot_status. OK.

## Findings

### 1. Window rule is duplicated, not shared (minor, CONFIRMED)
File: PErrorBudget.cpp:103-104 vs FitCore.h:978.
Problem: PErrorBudget re-types the 0/180/360 test instead of calling BlockPhiKept. Next change to BlockPhiKept (a 45/90 deg spike, a new tolerance) lands in F9 and DtrackCheck but not in the budget.
Failure scenario: someone adds 90 and 270 to BlockPhiKept; F9 P and PErrorBudget P_all then use different samples, delta_syst and P_all_fixed no longer refer to the plotted fit.
Suggested check: replace :103-104 by `BlockPhiKept(ph)` plus the phiTrim test.

### 2. Only the cos = +-1 grid spikes are removed, the other grid pile ups stay (minor, PLAUSIBLE)
File: FitCore.h:974-981, CLAUDE.md "recon block phi piles up every 45 degrees".
Problem: a phi dependent row cut at exactly 0, 180, 360 removes the largest cos leverage rows; piles at 45, 90, 135, ... stay. If a pile at 45 or 135 is as sharp as the one at 180, the same reasoning applies and the unbinned fit still weights those rows.
Failure scenario: P shifts when 45 or 135 spikes (cos = +-0.707) carry a different weight on the +cos and -cos side, the way 180 alone shifted P negative per fix_2.
Suggested check: histogram phiRelND in 0.01 deg bins, list every bin above 5x the neighbour mean; fit P with each removed in turn. I did not run this.

### 3. Fit sample is built from three separate row selections (minor, PLAUSIBLE)
File: F9_PlotReconNew.cpp:160 (nRecoEv recomputed from perEvent), PErrorBudget.cpp:89 and :101 (nRecoEv read from the row), DtrackCheck.cpp:41-46.
Problem: F9 recomputes nRecoEv per event from its own rows; PErrorBudget and DtrackCheck use the stored column. I did not verify the two agree under the loose/full cuts of each file.
Failure scenario: any difference in how the two count recon tracks per event gives a different row set for P_all in F9 and in the budget (same cuts, different N).
Suggested check: print N of the megaCut fit sample from F9, PErrorBudget and DtrackCheck for one run folder; they must be identical.

### 4. Not verified
- PErrorBudget.cpp:483 deltas list read only in the grep excerpt; I did not confirm dPhiBlk is absent there.
- F9 `passes()` was not read, so the F9 vs PErrorBudget cut equality (ke 0.90, theta 0 to 1, 1 hit per plane, even off) is assumed from the comment at PErrorBudget.cpp:93.
- Exact value of phiRelND at grid points (atan2 of 0 or -0, a possible 360 vs 0 wrap) not checked; the 1e-9 test covers only a clean 0, 180 or 360.
