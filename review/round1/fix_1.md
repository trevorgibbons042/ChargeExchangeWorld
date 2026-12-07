# fix_1: PErrorBudget.cpp

Edited only 5rootMacros/PErrorBudget.cpp. Syntax check clean; interpreted run in scratch copy (xs100 0.4m 25GeV 4block) works. No P_result.csv row dropped (181 -> 187 rows).

- (a) finding 10: `delta_cuts` = root sum of dKE, dTh, dPl, dHit, dFr (the shifts beyond statistics already computed), first entry of `deltas`; row `P_syst,delta_cuts`, tree line in P_table.md, summary line. The t-mismatch part was not added.
- (b) finding 11: `smearAll` and `DactAll` over all rows with a CE truth row (cls 0 to 2), A weighted sum(A_i x_i)/sum(A_i). `smearAll` is used in the P_all_fixed factor. CE only numbers stay as rows. `DactAll` is a row and summary line only: P_all_fixed has no D_actual factor (it uses D_block), so there is nothing to apply it to.
- (c) finding 12: summary WARNING when |bootstrap sd - errFit| / errFit > 20 percent; row `P_stat,bootstrap sd / errFit`.
- (d) A5: reads PPSigma, IPAxisX/Y/Z, PrecessDeg, AnglePrecess (defaults 0, 0/1/0, 0, 0). NOTE line in the summary and `P_true_note` rows when any is not default. Truth P unchanged.

Numbers (before = run folder copy, after = scratch rerun):
- P 0.61295 both; sigma_stat 0.126281 both.
- delta_syst 0.0414178 -> 0.168849 (delta_cuts 0.161066, all from the planes cut).
- pull -0.655 -> -0.413; sigma_total 0.1329 -> about 0.2109.
- P_all_fixed P 0.679492 -> 0.68799, factor 1.10856 -> 1.12242, delta_syst 0.046179 -> 0.189584, pull -0.139 -> -0.051 (the before row was from older code that included Dtrack in the factor, so part of the change is not from this fix).
- smearBias CE only -0.00395, all rows A weighted -0.00811. D_actual CE only 0.9524, all rows 0.9530.
- bootstrap/errFit 1.037, no warning. Settings of this run are default (no truth note).
