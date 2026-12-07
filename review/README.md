# Reviewer rounds

AI reviewers that check the polarization analysis, the systematic uncertainty analysis and LCRC speed, modelled on Klest's critique/round4A_physics, round4B_systematics, round4C_referee (see external/papers/JFC_2603.20179.pdf and external/adversarial-review/).

| id | reviewer | prompt |
|---|---|---|
| A | physics, is P extracted correctly | prompts/A_physics.md |
| B | systematics, is the uncertainty analysis correct | prompts/B_systematics.md |
| C | referee, verifies the findings of A, B and D | prompts/C_referee.md |
| D | LCRC speed | prompts/D_lcrcspeed.md |

A round is: A, B and D run on their own (read-only, in parallel), then C reads their findings and gives the verdict (PASS, ITERATE, ESCALATE per area). The findings go to `roundN/<id>_<name>.md`. You read C, decide what to fix, then the next round starts. Rounds 1 to 5. Reviewers never edit code and never submit jobs.

## Known and accepted (do not report)
- The headline P is raw on purpose. The dilution corrections (f0, Dtrack, Dphi, DAP, smear bias) are applied later, so P below the truth from those biases is expected. Still report any P shift beyond them.
