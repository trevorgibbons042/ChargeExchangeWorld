# fix_3 (finding 7, misalignment model)

Files: 5rootMacros/Misalign.h, 5rootMacros/ReconAngleAll.cpp. Syntax check rc=0, 0 errors.

## Changes
- Misalign.h Config: new field zScale, ReadConfig reads ANA_MISALIGN_ZSCALE (default 1.0).
- Misalign.h MakeOffsets: new arg zScale (default 1.0), dz = offsetMm * c * zScale. Random draws unchanged, so xy parts are identical between zScale 0 and 1.
- Misalign.h WriteSummary: new ">>> Misalign linearity" line, rms dTheta / offset and rms dPhi / offset in deg/mm (skipped when offsetMm is 0).
- ReconAngleAll.cpp: misCfg.zScale passed to MakeOffsets; branches dThetaNDeg, dPhiNDeg added after dPhiDeg (floats, NaN when the track has no block hit / idx < 0). Existing branches unchanged.
- ND shift: est neutron nCen = nominal block fit line (x0D, y0D, bxD, byD) at blockZ[idx] (idx from the first nonzero zD, same rule as the tube code), RelToDir on (bxD, byD, 1) nominal and on the misaligned refit (bx, by, 1) with the same nCen. dThetaN = difference in deg, dPhiN wrapped to [-180, 180]. No small angle approximation and no fabs fold in the ND shift.

## Bit identity
Recon outputs: all new code sits inside `if (misOn)` and the misalignment tree; nothing touches the Row or the AnglesRaw/Events trees, so NSEED 0/unset runs the same code path as before.

## Not tested
- No data run (macro cannot run on the Mac), so the branch values, the linearity line and ZSCALE=0 behaviour are untested at runtime.
- nCen uses the nominal fit for both frames, so the ND shift includes the est neutron frame rotation only through the direction change, as intended.
- Block hit rule (t.zD != 0) assumed the same as blockHits; not run against a track with no block hits.
- misalignment.csv unchanged (no linearity row added, to keep PErrorBudget parsing safe).
