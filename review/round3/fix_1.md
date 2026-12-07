# fix_1 (PErrorBudget.cpp, round 3)
1. dPhiBlk removed from deltas (delta_syst), dPhiTot = dPhi, dSystFix no longer subtracts it; tree/table row kept labelled information. P_result.csv rows delta_phi_block and delta_phi_block_rigid_shift kept, with notes.
2. dPhi uses DactAll (all rows). CE only value kept as new row delta_phi_nframe_CE_rows (dPhiCE), not in delta_syst.
3. Window drop: FitCore.h kBlockPhiLo comment says phi 0 and 360 are dropped for the block grid pile up. Same rule applied to phi 180 at the Sel filter (:103), 1e-9 degrees tolerance for 0, 180, 360.
Syntax check rc=0.
