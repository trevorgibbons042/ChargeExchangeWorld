# fix_2 notes (ReconAngleAll.cpp, Misalign.h)
Changes
- ReconAngleAll.cpp: new Misalign branch `badFit` (0/1, branch added only), set 1 on failed-refit rows (misBadFit decl ~:375, Branch ~:383, Fill ~:503). Separates failed refit from no est neutron.
- Misalign.h WriteSummary (~:130): "join check" line, written == tracks x seeds PASS/FAIL. Writer already wrote NaN rows and nRowsBadFit; Misalign tree is RECREATE so writer cannot duplicate.
- ReconAngleAll.cpp D3: prefetch moved after the read (after tFit0). Results unchanged.
- ReconAngleAll.cpp D1: comment only.
Skipped
- ANA_FILES_PER_PASS default stays 8: rows complete per group, but RSS at 16 (buckets/shardRows scale with files) not measured, row order across groups changes. Test via env var.
- F8_TrackerFits.cpp: no prefetch/ACLiC items live there; no change. Precompile (D2) is in run_all.sh, not mine.
- Reader side (PErrorBudget.cpp nJoin dup check, using badFit) belongs to the other agent.
Untested at runtime.
