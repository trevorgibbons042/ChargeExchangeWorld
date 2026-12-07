# fix_2 (FitCore.h, F9_PlotReconNew.cpp)

(a) finding 8: FitCore.h:505 new `AMean::RangeErr2()` (|sHi2 - sLo2| / (2n), like RangeErr). AddAErrToP:532 assigns `r.errARange2 = ap * RangeErr2() / m` (same guard as errARange), :534 added to `rel` (so errA includes it), :547 scaled by f. The sum at pSyst (~1109) now sees it. AMean::Err() unchanged.
(b) finding 9: FitCore.h:549 `r.err = sqrt(errFit^2 + errA^2)`, errPhi stays its own field (:548). F9_PlotReconNew.cpp:517 printf WARNING when errAll differs from sqrt(statAll^2 + systAll^2) by more than 1 percent of errAll (only when nFitAll >= 10). Comments on PFit (:478, :481) still say errPhi is in err in the :478 header line (kept, not shortened); :481 comment now says it is not.
(c) finding 12: FitCore.h:481 new `PFit.atBound`; NewtonP gets an optional `bool* clamped` (default nullptr, old calls unchanged); UnbinnedPFromCos sets `r.atBound` at :591 when a step was clamped and |p| >= 1 - 1e-9. errFit value and all output columns unchanged. PhiErrFits.h call untouched (flag not used there).

Syntax check rc=0 for F9_PlotReconNew.cpp, PErrorBudget.cpp, DtrackCheck.cpp.
Note: P values change slightly in err/errA only when block grid range sLo2/sHi2 are filled by callers; err drops the errPhi term.
