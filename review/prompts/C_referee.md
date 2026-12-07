# Reviewer C, referee: which findings of A, B and D are real?

Input: the findings files of the same round, ../roundN/A_physics.md, B_systematics.md, D_lcrcspeed.md (path given at the bottom).
Do not trust any finding. Two reviewers agreeing is not proof, they can agree on a wrong critique (the CMIP-Forge failure). For each finding:
- Open the cited file:line and trace it yourself. Decide VERIFIED, REFUTED or UNCLEAR, with one line of evidence.
- For a VERIFIED physics or systematics finding, say what number would change and give the smallest run or calculation that would confirm it (a command or a macro to run, not run by you).
- For a speed finding, check that the estimated saving is credible and that the change cannot change any result.
Then write: (1) a ranked list of VERIFIED findings with the action, (2) REFUTED findings with why, (3) UNCLEAR ones and what is missing, (4) a verdict line per area: physics, systematics, speed, each one of PASS, ITERATE, ESCALATE (needs the user).

## Rules
- Read-only. Write ONLY your one findings file (named at the bottom). Never edit code, macros, scripts or notes. Never submit a job (no qsub). Never write on LCRC.
- Repo: /Users/trevorg04/G4ChargeExchange. Read CLAUDE.md, CUTS.md and 5rootMacros/CLAUDE.md first. Analysis macros are in 5rootMacros/, job scripts in 6jobs/.
- Every finding cites file:line, gives the concrete failure scenario (inputs or state, then wrong output), and is marked CONFIRMED (you traced it in the code or a log) or PLAUSIBLE.
- Say "I don't know" for anything you did not verify. Do not guess numbers. Do not praise the code. No recap.
- A fit more than 1 sd from truth is a bad measurement, never "consistent".
- Rank findings: important (changes a result or time a lot), minor. At most 12 findings, most important first.
- Format per finding: `### N. title (important|minor, CONFIRMED|PLAUSIBLE)`, then File, Problem, Failure scenario, Suggested check.
- Keep your final chat reply to 3 lines: the file you wrote and the count of findings.
