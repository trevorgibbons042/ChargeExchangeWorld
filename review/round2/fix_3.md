# fix_3 (round 2): ReconAngleAll.cpp, Misalign.h, F8_TrackerFits.cpp

## Changes
- ReconAngleAll.cpp (~l.499, misalign seed loop): a failed refit (non finite bx, by) no longer `continue`s with no row. It now writes the Misalign row with dTheta, dPhi, dThetaN, dPhiN = NaN (same schema), counts `mt->nRowsBadFit`, and counts good rows in `mt->nRowsFilled`. Closes the "missing row stays zero silently" part of B finding 8 / round 1 finding 8.
- Misalign.h: `Totals` gets `nRowsFilled`, `nRowsBadFit` (merged in `merge`). `WriteSummary` prints `>>> Misalign rows: N finite, M failed refit, expected tracks x seeds`, so a missing or zero filled fraction is visible. Schema unchanged, no branch added.

## Skipped
- B1 (read dThetaNDeg/dPhiNDeg), B2, B4, B5, nJoin check at PErrorBudget.cpp:345, duplicate keys: all PErrorBudget.cpp, owned by another agent. That reader must skip NaN rows (it already skips non finite stores at :343-344) and should compare the count of finite rows to nSel*nSeed minus the `failed refit` line printed here.
- F8 purity tally: no CONFIRMED item in the referee list or in B/A for F8, nothing changed.
- ZSCALE (B12): code in Misalign.h judged correct by B; default 1.0 kept (changing the default alters results). Opt-in stays.
- A6 CEPolY, UNCLEAR items: untouched.

## Untested at runtime
- ReconAngleAll.cpp and F8 only syntax checked (ReconAngleAll rc=0, no errors). The NaN row path was never executed; no misalign.sh run. The Misalign tree then has NaN floats in the four shift columns on a failed refit; readers that used to see no row now see NaN.
