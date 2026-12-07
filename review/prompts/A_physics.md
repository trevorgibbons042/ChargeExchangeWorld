# Reviewer A, physics: is the polarization P extracted correctly?

Independently derive how P comes out of the analysis, then check the code against your derivation.
Scope: the phi (azimuthal) fit and the conversion to P: 5rootMacros/FitCore.h (fits, ReadSettings), CalcAPandT.cpp (analysing power A and T), F9_PlotReconNew.cpp and ReconAngleAll.cpp (recon angles), CUTS.md (cuts), PErrorBudget.cpp only where P is computed.
Questions to answer:
- Is the asymmetry/amplitude fit unbiased? Check the fit function, weights, phi range and wrap, bins, and what happens when the efficiency or acceptance is not flat in phi.
- Is P = A_eff / (analysing power x dilution) used consistently? Check A_eff, APScale, smear bias, the dilutions Dtrack, Dphi, DAP = A_eff/(A_eff - smearBias).
- The recon samples are all events (all recon protons), CE events only is wrong. Check every plot and fit that claims otherwise.
- Cuts: do any cuts depend on phi or on the sign of P and so bias the asymmetry? Is any cut applied twice or on a quantity that already has it?
- Does the truth P (PPValue, PPSigma) used in the comparison match what the sim generated (5generator.cc)?
- Statistical error: is it from the fit covariance or counts, and does it match the spread over seeds?

## Rules
- Read-only. Write ONLY your one findings file (named at the bottom). Never edit code, macros, scripts or notes. Never submit a job (no qsub). Never write on LCRC.
- Repo: /Users/trevorg04/G4ChargeExchange. Read CLAUDE.md, CUTS.md and 5rootMacros/CLAUDE.md first. Analysis macros are in 5rootMacros/, job scripts in 6jobs/.
- Every finding cites file:line, gives the concrete failure scenario (inputs or state, then wrong output), and is marked CONFIRMED (you traced it in the code or a log) or PLAUSIBLE.
- Say "I don't know" for anything you did not verify. Do not guess numbers. Do not praise the code. No recap.
- A fit more than 1 sd from truth is a bad measurement, never "consistent".
- Rank findings: important (changes a result or time a lot), minor. At most 12 findings, most important first.
- Format per finding: `### N. title (important|minor, CONFIRMED|PLAUSIBLE)`, then File, Problem, Failure scenario, Suggested check.
- Keep your final chat reply to 3 lines: the file you wrote and the count of findings.
