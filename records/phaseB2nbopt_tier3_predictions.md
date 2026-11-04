# Tier 3 — full-GR spot checks: PRE-REGISTERED PREDICTIONS

Written Oct 27, 2026 (~05:25 CDT, overnight chain worker #4), BEFORE any
Tier 3 run has started, as required by the recorded plan
(`mapping-tiers-plan-2026-10-25.md`, Tier 3 section: "Predictions for
these cells are written down from Tiers 1-2 BEFORE any Tier 3 run starts
(pre-registration), in a separate file."). No Tier 3 driver exists yet
and no Tier 3 run has been launched. If this file is ever edited after a
Tier 3 run starts, the edit and its reason must be appended here, never
silently folded in.

Prerequisite check (plan: Tier 3 is blocked unless the gate passes):
gate (a) PASSED Oct 26, 2026 — convergence orders 4.37 / 3.00 / 3.80
across nx=32/48/64, all >= 1.5. Tier 3 is unblocked.

Classification definitions: the plan's pre-stated outcome definitions
(MERGE / CAPTURE-BOUND / PASS-THROUGH-ESCAPE / BOUNCE / DISPERSED /
UNCLEAR — UNCLEAR includes any NaN and any energy drift beyond the
tier's labelled tolerance) apply to Tier 3 verdicts. Weak-field results
are never quoted as full GR; these predictions are expectations, not
results.

## The cells and their predictions (plan's cells, verbatim scope)

1. **anti, slow (v=0.1), gravity on — PREDICTION: CAPTURE.**
   (The plan's own stated prediction, from Tiers 1-2.) Basis: Tier 1
   G=0 anti v=0.1 = CAPTURE (to t=600); Tier 2 G=0.001 anti v=0.1 was
   capture-like in dynamics (separation 13.8 -> 0.3, peaks merged at
   centre) though classified UNCLEAR on the 10% weak-field E-drift
   tolerance (14.10%).

2. **anti, v=0.2, gravity on — PREDICTION: CAPTURE-LIKE (the flip test).**
   (The plan's own stated prediction, from Tier 2.) Basis: Tier 1 G=0
   anti v=0.2 = PASS-THROUGH vs Tier 2 G=0.001 anti v=0.2 = CAPTURE
   (Phase 6 Phi-every-step; peaks +-2.1 at t=100; E drift +9.34%).
   This cell tests whether the weak-field gravity flip survives in
   full GR. It is the highest-information cell of the tier.

3. **in-phase, v=0.2, gravity on — PREDICTION: MERGE (control).**
   (The plan's own stated prediction.) Basis: Tier 1 flat in-phase
   v=0.2 = merge; Tier 2 G=0.001 in-phase v=0.2 = MERGE (entered from
   Phase 6).

4. **OPTIONAL: anti, v=0.05, gravity on — PREDICTION: CAPTURE.**
   The plan lists this cell as optional and states no prediction for
   it; the prediction recorded here is drawn from Tier 1 (G=0 anti
   v=0.05 = CAPTURE, to t=600) and is labelled as worker-recorded, not
   plan-stated. Slow cell: Tier 1 used t=600 for v<=0.1 anti cells.

## What Tier 2 changed since the plan was written (recorded, predictions unchanged)

- The plan's predictions above were stated on Oct 25, 2026, before
  Tier 2 ran. Tier 2 completed Oct 27, 2026 (11/11) and did NOT
  contradict any of them: the G=0.001 v=0.2 anti capture stands; the
  G=0.001 neighbours are UNCLEAR only on the drift tolerance; the
  in-phase G=0.001 control merged.
- All four G=0.005 Tier 2 cells went non-finite at overlap in the
  weak-field scheme (anti NaN onsets velocity-ordered t=20-50; the
  in-phase cell one interval after a finite merger print). That is
  recorded as a weak-field scheme limitation at merger amplitudes,
  NOT as evidence about full-GR behaviour at G=0.005, and it does not
  revise any prediction above.

## Open parameters the plan does NOT specify (recorded — not assumed)

- **G value for "gravity on":** the plan does not number it. The
  predictions' Tier 2 antecedents are all G=0.001 cells, and G=0.001 is
  the chain's production gravity; but running Tier 3 at G=0.001 (or
  any other G) is a design decision still to be recorded before the
  first run — it is NOT settled by this file.
- **Full-GR collision setup:** no Tier 3 driver exists. Grid, box
  (the Tier 2 collisions used z +-24 elongated boxes; the production
  BSSN family uses L=12 cubes), dx, duration (plan: "~hours each",
  checkpointed, one at a time), and the two-ball boosted initial-data
  construction in the optimized BSSN family all need a recorded design
  pass before cell 1 can launch.
- **Tier 3 energy-drift tolerance:** the plan's UNCLEAR definition
  references "its tier's labelled tolerance"; no numeric tolerance is
  labelled for Tier 3 in the plan. (Tier 1 used 1% on total-Q for
  CAPTURE in flat space; Tier 2 used 10%.) To be recorded in the
  design pass, before the first run.

## Deliverable (per plan)

Per-cell verdict vs its pre-registered prediction above, in a Tier 3
results file, with the full-GR caveat stated the other way: these are
the only collision cells in the map entitled to be quoted as full GR.
