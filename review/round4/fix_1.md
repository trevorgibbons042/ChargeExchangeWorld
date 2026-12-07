# fix_1 PErrorBudget.cpp round 4

Done (B7, B6)
- Misalign reader: NaN rows (failed refits) skipped and counted apart (nBad), not mixed with "no est neutron".
- nJoin now = finite rows only; compared with selected tracks x seeds, warning prints finite, expected, failed, missing.
- Duplicate (fEvent, trackNo, seed) rows in the Misalign tree counted (nDupMis), first kept, warning printed.
- New P_result.csv rows (none removed): delta_align finite rows joined, failed refit rows, duplicate Misalign keys, delta_align_rel_P (information only).
- delta_align sd-of-sd (dErr) was already in the csv; now also printed with a FEW SEEDS note under 5 seeds. Not added to the quadrature sum (convention).
- P scaling: no scaling applied. Theta part scales with P, phi part is additive; ratio to |P| is information only.

Open, user decision (not implemented)
- B1 smear definition: all rows (sm0, line ~159) vs CE only (smCE).
- B5 additive false asymmetry term (needs P=0 sim and a quoting decision).

Not touched: B4 overlap of range and smear (unclear), B2/B3 reporting only. Syntax check run, see report.
