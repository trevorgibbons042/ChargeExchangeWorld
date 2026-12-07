# fix_2 phi window drops 180 too

Reason for the 0 drop (FitCore.h comments): block grid pile-up, tracks along the x axis sit at exactly 0 (and 360). Same grid puts a spike at exactly 180.
Change: FitCore.h adds BlockPhiKept(ph) = within (kBlockPhiLo, kBlockPhiHi) and not within 1e-9 deg of 0, 180 or 360; BlockPhiNote text now names 180. F9_PlotReconNew.cpp inFit (line 345) uses BlockPhiKept.
Not changed: PErrorBudget.cpp (other agent), DtrackCheck.cpp (still 0/360 only, not owned), PhiErrFits.h. Headline P stays raw.
Syntax check rc=0 for F9_PlotReconNew, PErrorBudget, DtrackCheck, CalcAPandT.
