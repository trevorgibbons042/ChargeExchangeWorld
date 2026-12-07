# Reviewer B, systematics: is the systematic uncertainty analysis correct?

Scope: 5rootMacros/PErrorBudget.cpp (delta_syst, delta_P, delta_align, Dtrack, dilution terms, P_table, P_result.csv, misalignment_P.csv), Misalign.h and the misalignment block in ReconAngleAll.cpp, F8_TrackerFits.cpp (track purity tally), the run scripts 6jobs/run_errbudget.sh and 6jobs/misalign.sh, build/root/errBudget_P07* folders if present.
Questions to answer:
- List every uncertainty term. For each: is it independent or correlated with the others, and is it added in quadrature, linearly or not at all? Is anything double counted (for example a dilution effect counted both as a shift in P and as an error)?
- Is the uncertainty on an uncertainty handled right (sd of P over seeds with n seeds: error of an sd is sd/sqrt(2(n-1)))?
- Misalignment: offsets are isotropic random vectors added to block positions (Misalign.h). Is that a fair model of misalignment, do theta and phi shifts get propagated to P properly, and is the join of Misalign rows to AnglesRaw rows by (fEvent, trackNo) exact?
- Do any terms use all recon protons versus CE only in a way that makes them inconsistent with the P measurement?
- Is a bias being reported as an uncertainty, or an uncertainty added when the bias should be corrected?
- Which systematic sources that matter are missing (tracker efficiency, resolution, ZDC smearing, cross-section factor, analysing power scale)?

## Rules
- Read-only. Write ONLY your one findings file (named at the bottom). Never edit code, macros, scripts or notes. Never submit a job (no qsub). Never write on LCRC.
- Repo: /Users/trevorg04/G4ChargeExchange. Read CLAUDE.md, CUTS.md and 5rootMacros/CLAUDE.md first. Analysis macros are in 5rootMacros/, job scripts in 6jobs/.
- Every finding cites file:line, gives the concrete failure scenario (inputs or state, then wrong output), and is marked CONFIRMED (you traced it in the code or a log) or PLAUSIBLE.
- Say "I don't know" for anything you did not verify. Do not guess numbers. Do not praise the code. No recap.
- A fit more than 1 sd from truth is a bad measurement, never "consistent".
- Rank findings: important (changes a result or time a lot), minor. At most 12 findings, most important first.
- Format per finding: `### N. title (important|minor, CONFIRMED|PLAUSIBLE)`, then File, Problem, Failure scenario, Suggested check.
- Keep your final chat reply to 3 lines: the file you wrote and the count of findings.
