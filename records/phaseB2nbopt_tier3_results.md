# Tier 3 — RESULTS (running record; judged against phaseB2nbopt_tier3_design.md + Revisions R1/R2)

Design + criteria: `phaseB2nbopt_tier3_design.md` (pre-stated;
R1/R2 recorded there before any production run). Predictions:
`phaseB2nbopt_tier3_predictions.md`. Convention: every number
below is printed by the named output file; verdicts cite the
design section they are judged under.

## Builds / smokes / probes (all Oct 27, 2026)

- **Smoke 0a** (t3flip anti G=0 v=0.2 T=3; `phaseB2nbopt_t3_smoke0a_output.txt`):
  t=0 gates ALL PASS — peaks ∓6.90 amp 1.0626; Q_L=+364.02/Q_R=−364.02
  (2% gate vs 365.45, opposite signs); sep 13.80; H_L2=0.
  Evolution: sep → 12.60 by t=3 (closing 0.4/t).
- **Smoke 0b** (t3flip anti G=0.001 v=0.2 T=3; `phaseB2nbopt_t3_smoke0b_output.txt`):
  t=0 printed, then the process was killed by a runtime restart
  before t=2.5 (checkpoint pattern protects production runs; the
  smoke's deliverable is its t=0 line). Gates: peaks ∓6.90 amp
  1.0627 ✓; sep 13.80 ✓; **D10 ceiling PASS by 50×**: H_L2=3.198e-04,
  H/maxrho=1.964e-04, M_L2=2.709e-04, GamC=0. Charge gate MARGINALLY
  EXCEEDED: |Q_L|=207.47 vs 202.81 target = +2.30% vs the 2% line —
  recorded, with cause identified (superposed-metric √γ weighting
  in the charge integral: the identical matter construction at
  G=0 printed −0.39% vs its target, so the excess is the GR
  measure on approximate data, not a build error). w_phys=0.8370 ✓.
- **Whole-box drain probes** (status file, Tier 3 R1 section):
  basis for Revisions R1 (masked accounting added) and R2
  (validity gates re-scoped to peaks + V6 constraint criteria;
  drift reported, not scored). Masked probe final (d=14, T=10):
  dE_m=−0.763%, dQmag_m=−1.315% vs R1's ≲0.5% expectation —
  expectation missed, recorded in R2.

## Dip E0 set (build-only, G=0, L=15; `phaseB2nbopt_t3_e0_G0_d*_output.txt`)

Same-code threshold: single-ball reference (d=0) E=336.7905,
Q=364.4566 — identical to the validated L-scan L=15 t=0 build to
all printed digits. Threshold 2E = **673.581** (NOT 674.72 — the
design's same-code rule).

| d | E(d) | depth E−673.581 | original (Phase 3/Tier 1) |
|---|---|---|---|
| 6 | 678.370 | **+4.79** | +5.24 |
| 6.5 | 659.192 | **−14.39** | −14.20 |
| 7 | 652.412 | **−21.17** | −21.13 |
| 7.5 | 652.522 | **−21.06** | −21.10 |
| 8 | 655.635 | **−17.95** | −18.02 |
| 9 | 663.016 | **−10.57** | −10.64 |
| 10 | 668.012 | **−5.57** | −5.61 |
| 14 | 673.004 | **−0.58** | −0.43 |

**E0 criteria (§4.4 a, b, d): ALL PASS.** Minimum at d=7 in the
[6.5, 8.5] window (d=7 and 7.5 tied within 0.11, as in the
original); depth −21.17 ≤ −15 bar (and within 0.04 of the
original −21.13); shoulders d=6 +4.79 (bar ±6) and d=14 −0.58
(bar ±3) both land. Point-by-point agreement with the original
curve is ≤0.5 everywhere — inside the design's ±3.5 error budget
by an order of magnitude. **The flat binding dip is CONFIRMED on
its build-only criteria in an independent production code**;
criterion (c) (evolution ordering at d=7.5/6/14) is pending the
evolution set (run table #5, #8, #9).

## GR dip references (build-only, G=0.001; `phaseB2nbopt_t3_e0_G0001_d*_output.txt`)

d=7.5: E=400.5161, H/maxrho=2.058e-04. d=14: E=400.2771,
H/maxrho=8.713e-05. Both D10-clean. **§4.3 t=0 leg:
E(7.5)−E(14) = +0.24 — the pre-stated GR shape criterion
(≤ −3) FAILS at t=0**; the well's shape is therefore NOT
reproduced in the BSSN GR energy measure at build level (the
difference is ~0.06% — the two builds are energetically
indistinguishable in this measure; the superposition's
common-mode inflation vs 2×196.001 is +8.5/+8.3, and no
−3-scale well exists on top of it). The d=7.5 GR evolution
(run #10) still runs per the table (bounded-structure
behaviour in full GR), but its §4.3 verdict is sealed by the
t=0 leg: **GR shape check: NOT CONFIRMED.** Caveat recorded for
the report: the check compares builds; a settled-vs-settled
comparison is a different (unregistered) experiment.

## Flip cells

Pending — production run #3 (G=0 control) launches next.

### Run #3 — FLIP CONTROL (anti, G=0, v=0.2, dx=0.30, L=15, T=100) — verdict (Oct 27, 2026)

**CLASSIFICATION: UNCLEAR (§3.1 — no category's conditions are met).
The registered control prediction (PASS-THROUGH, §3.4 / predictions
file) is NOT matched. Design §3.2 engages: the G=0 control did not
reproduce the map behaviour, so all GR flip verdicts are suspect and
judging of the GR flip cells stops for triage (see the R-class note
below).**

Run integrity: one runtime-restart kill at checkpoint step 850/1333
(t=63.75); relaunched identically (`anti 0 0.2 0.30 100 2.5 15`),
RESUMED from the cell-keyed checkpoint; first post-resume print
(t=64.3, sep=9.60, amp=1.1172) continuous with the pre-kill
trajectory. No science lost.

Validity (R2 gates): no NaN anywhere in the output; max|phi| finite
at every print (range 0.5775–1.1941); G=0 constraint sector
identically satisfied (H_L2 = 0 at print precision). VALID run.

What the run printed (driver
`phaseB2nbopt_t3flip_ckpt.py`, output
`phaseB2nbopt_t3_run3_flipcontrol_output.txt`): the pair approached
(sep 13.80 → 6.00 by t=12.4), overlapped repeatedly (minimum printed
sep 0.60 at t=29.7), and never separated: a sustained bound
oscillation for the full window. No CUTOFF line; no peak ever past
|z| = 7.80; maximum sep 15.60 (t=94.0). Final print (t=100.0):
Q = −0.00, E = 601.729 (dE = −12.485% vs t=0 688.108),
E_m = 556.823 (dE_m = −15.105%), |Q_L| + |Q_R| = 599.20 (t=0
728.04, dQmag = −17.698%), masked |Qm_L| + |Qm_R| = 582.62
(dQmag_m = −17.251%), max|phi| = 1.0472, peaks z = ∓6.30,
sep = 12.60, cen_z = −0.000. Per-ball charges exchanged repeatedly
and returned (Q_L: +364.02 → −308.94 at t=61.9 → −299.60 final;
Q_R mirror) — diagnostics only per §3.1.

Category tests (§3.1, final third = the 15 prints t = 66.8…100.0):
- MERGE: no — two distinct peaks at every print.
- CAPTURE: FAILS clause (i) — per-peak amps ≥ 0.638 at every
  final-third print (min 1.0213) and slope ≤ +0.05 both hold, but
  sep < 10 at every final-third print FAILS (14 of 15 prints have
  sep ≥ 12.00; range 9.60–15.60). Clause (ii): no.
- PASS-THROUGH: FAILS — sep > 20 before cutoff never occurs
  (max 15.60, no cutoff), and the final-third least-squares slope
  of sep is +0.0074 per unit time vs the required > +0.05.
- BOUNCE: FAILS the same slope condition (+0.0074 ≤ +0.05).
- DISPERSED: no (final max|phi| = 1.0472 ≥ 0.3).
- ⇒ UNCLEAR by the table's own remainder rule.

Reporting flag (R2): **bulk-compromised** — the masked |Q| sum's
loss passed 25% during the run (first at t=24.8; deepest printed
−63.3% at t=24.8–29.7 overlap phase), recovering to −17.251% at
t=100. Mechanism (recorded mid-run, unchanged): for a conjugate
pair the two radius-6 peak masks overlap during encounters and the
opposite charges cancel inside the shared volume, so the masked
|Q| sum is not a conserved diagnostic during overlap; the flag is
attached per R2's letter regardless.

#### R-class note to the parent (control discrepancy — triage item, not a criterion revision)

The production code and the Tier 1/2 map code disagree on the same
nominal cell (anti, v=0.2, G=0): map = PASS-THROUGH with charge
swap; production (dx=0.30, L=15) = sustained bound oscillation,
UNCLEAR by §3.1. Evidence bearing on the discrepancy, recorded
without a conclusion: (1) the production trajectory's first
encounter alone (approach → overlap → re-separation to sep ≈ 12–13.8
by t≈32) resembles one pass-through until the pair returns — the
outcomes differ over the full T=100 window; (2) the two codes
differ in resolution (map dx=0.50, L=12 vs production dx=0.30,
L=15), box, and boost/initial-data construction; (3) the flat-space
binding well confirmed in §4.2 (depth −21.17 at d=7) is, at this
fidelity, evidently strong enough to bind the v=0.2 pair after
radiative losses (whole-box E fell 12.5% over the window). Which
code's cell behaviour is the continuum behaviour is a
resolution/initial-data question requiring a design-level check
(e.g. map code at finer dx, or production run from map-style
initial data) — NOT decided here, and no criterion is revised
here. **Runs #4 (flip test), #6 (merge control), #7 (v=0.1,
T=200) are HELD unlaunched pending the parent's triage decision:
§3.2 declares their verdicts suspect against a non-PASS-THROUGH
control, and running ~11 h of cells whose classifications the
design itself suspends would be fake-running a dependent link.**
The independent dip-evolution runs (#5, #8, #9 — dip criterion (c);
#10 behaviour) proceed in table order.


## Triage T-A — pre-registered, QUEUED (Oct 27, 2026)

Skyler's tap (~4:06 PM CDT) chose Option A (map code at the
finer/production spacing) over Option B. Full registration —
premise correction, configuration, verdict criteria — is in
`phaseB2nbopt_tier3_design.md`, section **Triage T-A** (recorded
BEFORE the run; nothing below revises the R-class note above,
which stands as written).

Headline of the premise correction: the map PASS-THROUGH was
entered-from-file from **Step 8** in both tier sweeps, and Step 8
ran at **dx = 0.30 — the production spacing**. No dx = 0.50 map
anti run exists (the 0.50 traces to the V5 ladder's coarse leg).
The triage run therefore executes the map code itself
(`step8_triageA_ckpt.py`, a copy of `step8_collisions.py`, anti
cell verbatim) with the single change of production-grade
diagnostic cadence (every 2.5 vs the original 25) plus
checkpointing — fine sep(t) is what discriminates a true
pass-through from a bound oscillation sampled at a turning
point (in this code family a captured pair flips charges too:
Phase 3 anti v=0.1). Verdict criteria (final-third sep slope vs
the same > +0.05 bar as §3.1, turnaround test, Step-8
reproduction validity gate) are pre-registered in T-A.4.

**State: QUEUED behind run #5** (dip evolution d=7.5, pid 1644,
launched 19:45 UTC) — one heavy job at a time; NOT launched.
Runs #4/#6/#7 remain HELD (unchanged by this triage).

**Correction pointer (Oct 27, 2026, added when Triage T-A was
registered):** the R-class note above describes the map side of
the control discrepancy as "dx=0.50, L=12". The design's §T-A.1
check against the primary record shows that is wrong: the map
PASS-THROUGH for this cell is Step 8's run at dx = 0.30 in an
elongated reflecting box (z ∈ [−24,24], dt = 0.12, five diagnostic
prints) — the "0.50" was conflated from the V5 ladder's coarse
leg. The note above stands unedited (record discipline); this
pointer and §T-A.1 carry the correction. The live differences are
scheme, box/boundary, dt, cadence, and ID-construction details.

### Run #5 — DIP EVOLVE d=7.5 (G=0, dx=0.30, L=15, T=100) — completed (Oct 27, 2026)

Completed (DONE; output
`phaseB2nbopt_t3_run5_dipev75_output.txt`). One runtime-restart
kill, recovered from checkpoint step 150 (t=11.25) by identical
relaunch; the re-printed t=12.4 row matched the pre-kill row
exactly (E = 651.883, max|phi| = 1.1275). Validity: no NaN
anywhere; G=0 constraint columns at roundoff throughout.

What the run printed: t=0 reproduced the §4.2 build (E = 652.522
vs build 652.5199; max|phi| = 1.1677; Q_L/Q_R = ±342.08; the
tracker's t=0 peaks sit at z = ∓1.50 — the superposition's
overlap maxima — moving to the ball centres ∓3.90 by t=2.5). The
at-rest pair then oscillated in separation for the full window:
tracker sep ranged 0.60–13.80 with repeated central overlaps
(min sep 0.60 at t = 7.4, 14.9, 22.3, 29.7, 79.2, 86.6, 89.1),
peak amplitudes 0.3391–1.1968 (strong breathing; transient
low-amplitude wide phases at t=24.8/32.2 with half-space |Q|
dipping to ±76 — charge sloshing across the midplane, recovering
— not dispersal: max|phi| returned to ≥ 1.14 within one print).
Final (t=100.0): E = 616.018 (dE = −5.594%, radiative decline
through the open boundary), E_m = 563.943 (dE_m = −0.766% vs the
t=0 masked value, whose masks sat on the overlap maxima — not a
clean baseline; reported as printed), |Q_L| + |Q_R| = 474.40
(t=0 684.17, dQmag = −30.660%), masked |Qm| sum 451.23
(−27.073%), max|phi| = 0.9816, peaks z = ∓2.10, sep = 4.20,
cen_z = −0.000. End state: a bounded two-peak structure, neither
dispersed nor merged at the final print.

**Dip criterion (c) remains PENDING** runs #8 (d=6) and #9
(d=14) — it is an ordering across the three separations and is
judged when all three evolutions are in. Per the Oct 27
coordination queue, Triage T-A launches next (machine free),
then #8/#9.

### Triage T-A — launch crash + recorded environment-compat repair (Oct 27, 2026)

First T-A launch (after run #5 completed and freed the machine)
crashed at the t=0 diagnostics call, BEFORE any evolution:
`AttributeError: module 'numpy' has no attribute 'trapz'` at
`step8_triageA_ckpt.py` line 95 (`totals()`). Diagnosis: the
venv's numpy is **2.5.4** (the recorded 1.26.4 environment has
drifted — the production drivers avoid trapz, which is why the
Tier 3 cells ran); numpy 2.0 removed `np.trapz`, renamed
`np.trapezoid` — the identical trapezoidal rule. The crash is in
a read-only diagnostic of the Step 8 code, not in the evolution,
and not in the T-A.3 prepared diffs. Repair, applied to the
triage COPY only (original `step8_collisions.py` untouched; no
evolution, profile, or criterion line changed): a single
compatibility alias after the imports —
`if not hasattr(np, "trapz"): np.trapz = np.trapezoid`.
The pre-registered T-A.4 validity gate is the check on this
repair: the relaunched run's gate rows must reproduce Step 8's
printed anti values (t=0: E = 688.72, Q_L = +365.04; t=50/75/100
E and Q_L within |ΔE| ≤ 0.1, |ΔQ_L| ≤ 1.0) or the run is INVALID
and no verdict is drawn.

**Second T-A launch crash + recorded repair (Oct 27, 2026):**
the relaunched run passed the t=0 gate exactly (E = 688.72,
Q_L = +365.04, peaks ∓6.9) and printed rows to t=10.1, then
crashed at the first checkpoint save (step 100):
`FileNotFoundError` in `ckpt_save` — `tmp = CKPT + ".tmp"`, and
`np.savez(tmp)` appends `.npz` to any name not ending in `.npz`,
so the file actually written was `...npz.tmp.npz` and
`os.replace(tmp, CKPT)` found nothing. Checkpoint-plumbing bug
in the prepared copy's sanctioned diff (3); no evolution or
diagnostic line involved; rows printed are unaffected (read-only
diagnostics). Repair (copy only): save through a file handle —
`with open(tmp, "wb") as fh: np.savez(fh, ...)` — which does not
append a suffix. Relaunched fresh; the T-A.4 gate remains the
judge (gate rows must still reproduce Step 8 exactly).

### Triage T-A — VERDICT (Oct 27, 2026): MAP PASS-THROUGH CONFIRMED

Judged under the pre-registered §T-A.4 criteria on the third
launch's rows (the first two launches' crashes and their
recorded repairs are above; the driver's own [GATE] rows are
printed at the original Step 8 cadence times).

**Validity gate: PASS — exact.** All four gate rows reproduce
`step8_collisions_output.txt`'s anti values to print precision
(ΔE = 0.000 and ΔQ_L = 0.000 at every gate time, vs tolerances
|ΔE| ≤ 0.1, |ΔQ_L| ≤ 1.0): t=0 E = 688.72, Q_L = +365.04;
t=50 E = 688.55, Q_L = −290.75; t=75 E = 688.42, Q_L = −330.34;
t=100 E = 688.24, Q_L = −329.25. The two environment-compat
repairs (trapz alias; checkpoint save handle) are thereby proven
numerically neutral, and the run IS Step 8's computation sampled
at production-grade cadence (diagnostic rows every 2.52 t).

**Trajectory criteria (§T-A.4): MAP PASS-THROUGH CONFIRMED —
all five conditions hold.** Final-third (15 rows, t = 67.2–100.0)
least-squares slope of sep = **+0.1152** (> +0.05 bar); last-row
sep 13.80 > first final-third sep 10.80; charges side-flipped at
t=100 (Q_L = −329.25 < 0 — in fact flipped by the t=50 gate row
and never returned); no boundary contact (max |peak z| = 9.0 at
any print vs the |z| < 22 requirement, box z ∈ [−24,24]); final
max|phi| = 1.068 ≥ 0.3. BOUND REPRODUCED fails its slope
condition (+0.1152 > +0.05). E drift −0.0697% (Step 8: 0.069%),
reported per §T-A.4, not scored.

What the fine trajectory shows: the map pair approaches (sep
13.80 → gate-row minimum 8.40 at t=50.0), passes through with a
complete charge side-flip, and re-separates monotonically in the
final third (sep 10.8 → 18.0 max at t=90.7 → 13.80 at t=100,
the t=100 value coinciding with Step 8's lone late print).
Step 8's PASS-THROUGH was therefore NOT a sampling artefact of
its five-print cadence.

**Consequence (per §T-A.4's registered text):** the
map-vs-production split lives in scheme / box-boundary / dt /
ID construction. The production run #3's bound oscillation and
the map code's pass-through are each internally consistent;
they are different answers from different numerical setups, and
T-A does not decide between them. Option B (production code
from map-style initial data) is the registered follow-up triage
and is NOT launched by this run. Flip runs #4/#6/#7 remain HELD
(the control question is sharpened, not resolved). Dip runs
#8/#9 proceed per the coordination queue. One recorded contrast
for the Option B design: the map run's reflecting box holds
E to −0.07% over the window while the production run's open
box shed 12.485% — whether that energy retention is what keeps
the map pair unbound is a hypothesis for Option B, not a
conclusion here.

**Queue update (Oct 27, 2026):** Triage T-B (Option B —
production code from Step 8 initial data) is pre-registered in
the design file (§Triage T-B) and queued after dip runs
#8/#9/#10. Flip runs #4/#6/#7 remain HELD until the T-B
verdict. Run #8 (dip d=6) is the active run.

**Queue reorder (Oct 27, 2026, ~6:45 PM CDT; governing file
`~/workspace/research/compute-queue-2026-10-27.md`):** Triage
T-B runs immediately after dip run #9, AHEAD of run #10 (the
"T-B queued after #8/#9/#10" line above is superseded as a
queue statement; the T-B registration itself is unchanged).
Span order: #8 → #9 → T-B → #10. A new queue entry 4 (Tier 2
G=0.005 resolution/dt check, authorized by Skyler Oct 27,
7:03 PM CDT) sits after this span and is not this crew's to
launch. Flip runs #4/#6/#7 remain HELD; if T-B's verdict
releases them under §3.2 they insert immediately after #10.

### Run #8 — DIP EVOLVE d=6 (G=0, dx=0.30, L=15, T=100) — completed (Oct 28, 2026)

Launched Oct 27, 2026, 6:10 PM CDT (pid 20101; driver
`phaseB2nbopt_t3dip_ckpt.py 0 6 0.30 100 2.5 15`, output
`phaseB2nbopt_t3_run8_dipev6_output.txt`). t=0 reproduced the
§4.2 build exactly (E = 678.370; half-space self-check passed).

**Runtime-restart kill + checkpoint recovery (Oct 28, 2026,
~00:34 UTC):** the run was killed by a runtime restart after
its step-450 checkpoint (last pre-kill print t=34.6:
E = 646.940, max|phi| = 1.1648, E_m = 594.921, peaks z = ∓4.20,
sep = 8.40, no NaN, constraints at roundoff). Relaunched
identically (pid 1653): printed "RESUMED from checkpoint step
450 (t=33.75)", and the re-printed t=34.6 row matches the
pre-kill row field-for-field (E, max|phi|, Q_L/Q_R, E_m, peaks,
sep all identical) — deterministic resume, no science lost
(the run #3/#5 pattern). Completion + full prints recorded
when the run lands; dip criterion (c) is judged when run #9
(d=14) is also in.

**Second runtime-restart kill + recovery (Oct 28, 2026,
~02:35 UTC):** killed again after the step-1200 checkpoint
(last pre-kill print t=89.1: E = 621.840, E_m = 570.635,
sep = 7.20, healthy). Relaunched identically (pid 1643):
"RESUMED from checkpoint step 1200 (t=90.00)"; the run then
completed without further incident.

**Run #8 COMPLETE (Oct 28, 2026, ~03:0x UTC).** Validity: no
NaN anywhere in the output; G=0 constraint columns at
roundoff throughout (H_L2 ≈ 2.0e-21 at every print). What the
run printed: the at-rest d=6 pair oscillated in separation for
the full window (tracker sep 0.60–14.40, repeated central
overlaps), with the same strong breathing seen in run #5
(transient low-amplitude wide phases — min printed
max|phi| = 0.3179 — with half-space charge sloshing,
recovering — not dispersal). Final (t=100.0): E = 617.276
(dE = −9.006%), E_m = 571.395 (dE_m = +1.313% vs the t=0
masked value 563.991 printed by the driver), |Q_L| + |Q_R| =
439.84 (t=0 629.36, dQmag = −30.114%), masked |Qm| sum
435.86 (dQmag_m = −19.236%), max|phi| = 1.0466, peaks
z = ∓3.90, sep = 7.80, cen_z = −0.000. End state: a bounded
two-peak structure, neither dispersed nor merged.

**Criterion (c) bookkeeping so far (judged when #9 lands):**
masked threshold (R1 accounting) = 2 × E_m(single-ball ref,
t=0) = 2 × 322.621 = 645.242. E_m(t=100): d=7.5 → 563.943
(masked depth −81.30 vs the ≤ −15 leg ✓); d=6 → 571.395.
Ordering leg 1: E_m(7.5) < E_m(6) ✓ (563.943 < 571.395, by
7.45). Ordering leg 2 (vs d=14) awaits run #9. **[Superseded:
run #9 landed Oct 28, 2026 — criterion (c) judged PASS in the
Run #9 section below.]**

### Run #9 — DIP EVOLVE d=14 (G=0, dx=0.30, L=15, T=100) — completed (Oct 28, 2026)

Launched Oct 28, 2026, ~03:05 UTC (pid 3381; driver
`phaseB2nbopt_t3dip_ckpt.py 0 14 0.30 100 2.5 15`, output
`phaseB2nbopt_t3_run9_dipev14_output.txt`). FRESH START;
t=0 reproduced the §4.2 build exactly (E = 673.004,
half-space self-check passed; E_m = 640.233 — identical to
the masked validation probe's t=0; Q_L/Q_R = ±363.90; peaks
z = ∓6.90, sep = 13.80). On completion, dip criterion (c) is
judged across runs #5/#8/#9 per §4.4 as amended by R1.

**Runtime-restart kill + checkpoint recovery (Oct 28, 2026,
~05:07 UTC):** the run was killed by a runtime restart after
the step-800 checkpoint (last pre-kill print t=59.4:
E=639.222, E_m=576.196, sep=6.00, healthy, no NaN). Relaunched
identically (pid 2856, Oct 28, 2026, 05:41 UTC): printed
"RESUMED from checkpoint step 800 (t=60.00)"; checkpoint state
loaded, resuming at step 800.

**Run #9 COMPLETE (Oct 28, 2026, ~07:0x UTC).** Validity: no
NaN anywhere in the output; G=0 constraint columns at
roundoff throughout (H_L2 ≈ 2.0e-21 at every print). What the
run printed: the at-rest d=14 pair oscillated in separation
for the full window (tracker sep 0.60–14.40, repeated central
overlaps), with the same strong breathing seen in runs #5/#8
(transient low-amplitude wide phases — min printed
max|phi| = 0.2581 at t=84.1, with half-space charge sloshing
through zero and sign-swapping, recovering — not dispersal).
Final (t=100.0): E = 626.177 (dE = −6.958%), E_m = 592.166
(dE_m = −7.508% vs the t=0 masked value 640.233), |Q_L| +
|Q_R| = 538.61 (t=0 727.79, dQmag = −25.994%), masked |Qm|
sum 528.66 (dQmag_m = −24.793%), max|phi| = 1.0252, peaks
z = ∓5.40, sep = 10.80, cen_z = −0.000. End state: a bounded
two-peak structure, neither dispersed nor merged.

**Addendum — endpoint-convergence leftover, Q0 precision
check (Oct 29, 2026; follow-up design
`design-run9-endpoint-convergence-2026-10-29.md` §2).** The
rerun (Kaggle, dense cadence 0.5) ended at FINAL E = 626.177
— the same print as this run's — while its trajectory gate
FAILED (34/42; event verdict VOID, recorded in
`kaggle-launch-queue.md` item 1; the rerun's prints are
`run9-rerun-dense-output-2026-10-28.txt`). Q0 asked whether
the identity is real beyond the printed digits. Findings:
(i) there IS no beyond-print record — the driver prints E
and E_m at %.3f (timed prints and FINAL block), and neither
run's T=100 checkpoint state was retained (this run's
workspace holds only an unrelated T25 checkpoint; the rerun
ran on Kaggle and only its text output was ported). The
full-precision difference is therefore NOT RECOVERABLE from
the record; what the record supports is a bound: both
finals round to 626.177, so |ΔE(t=100)| ≤ 0.001 — at most
2.1×10⁻⁵ of the 46.827 radiated. (ii) The agreement is not
endpoint-only: at the 9 exactly-common print times of the
two records, |ΔE| ≤ 0.048 and 7 of 9 prints are identical
at 0.001. (iii) At t=100 the ENTIRE printed diagnostic
vector agrees (E_m 592.166; Q_L/Q_R ∓269.30; max|phi|
1.0252; peaks ∓5.40; sep 10.80; H_L2 1.996e-21; M_L2
2.215e-18). The divergence that voided the event verdict
lives in the phase/timing coordinates (the rerun's deep
overlaps begin ~t=63; this run's crash print is t=84.1) and
in sep/max|phi| under nearest-time matching across the two
print grids — not in the energy channel at any common
print. The follow-up ensemble (design above, queue P-6)
prints E/E_m at %.6f so this question never has to stop at
a rounding bound again. This addendum changes no verdict:
the dip CONFIRMATION below and the rerun's VOID both stand
exactly as recorded.

### Dip criterion (c) — JUDGED (Oct 28, 2026): PASS

Judged per §4.4(c) as amended by R1 (masked accounting:
E_m at t=100 vs the masked same-protocol threshold
2 × E_m(single-ball ref, t=0) = 2 × 322.621 = 645.242):

- E_m(t=100): d=7.5 → 563.943; d=6 → 571.395; d=14 → 592.166.
- Ordering leg 1: E_m(7.5) < E_m(6) ✓ (563.943 < 571.395,
  by 7.45).
- Ordering leg 2: E_m(7.5) < E_m(14) ✓ (563.943 < 592.166,
  by 28.22).
- Depth leg: E_m(7.5) depth = 563.943 − 645.242 = −81.30
  ≤ −15 ✓.

**Criterion (c) PASS.** With the E0 criteria (a), (b), (d)
already PASS (recorded above), **the flat-space binding dip
is CONFIRMED under §4.4 in full** — all four pre-registered
criteria met in the independent production code. The GR
shape check (§4.3) remains separately NOT CONFIRMED at build
level (+0.24 vs the ≤ −3 bar); run #10 is its evolution
record, and the settled-vs-settled test is the queued
follow-up. Next in span: Triage T-B, then run #10.

### Triage T-B — production code from map-style ID (anti, G=0, v=0.2) — driver built + t=0 smoke PASSED (Oct 28, 2026)

Driver built per design §Triage T-B when its queue slot
arrived (after runs #8/#9; T-B sits ahead of run #10 per the
Oct 27 queue reorder): `phaseB2nbopt_tB_ckpt.py` — a copy of
`phaseB2nbopt_t3flip_ckpt.py` whose ONLY physics change is
the registered T-B.1 swap: the matter build is a verbatim
transplant of Step 8's profile build + `boosted()` (from
`step8_collisions.py`, original unmodified), bound to the
production grid arrays, per-ball tuples of Step 8's anti
call unchanged — A: (0.0, −7.0, +0.2, 0.85, 0.0, False);
B: (0.0, +7.0, −0.2, 0.85, 0.0, True). Pi formed by the
production line (inert at G=0). Checkpoint prefix tB
(cell-keyed incl. T). Byte-diff vs the t3flip driver =
docstring + checkpoint prefix + transplant + print prefixes,
nothing else; `get_profile` and `boosted` AST-verified
IDENTICAL to Step 8's.

**Build-only t=0 smoke (T=3) — T-B.2 gate PASSED.** Smoke
t=0 row under production diagnostics: E = 689.306,
Q_L = +365.02, Q_R = −365.02, peaks z = ∓6.90, amps 1.0626,
max|phi| = 1.0626, half-space self-check exact, no NaN.
Against the registered brackets: E ∈ [681.2, 695.6] ✓;
Q_L ∈ [360.4, 368.7] ✓; peaks ∓6.9 ± 0.3 ✓; amps
1.063 ± 0.01 ✓. Tabulated vs both parents: map parent
(Step 8 diagnostics) E = 688.72, Q_L = +365.04 — the
transplant's Q_L matches the map parent to 0.02 and its E
sits +0.09% above it (production diagnostic integrators);
production parent (run #3) E = 688.108, Q_L = +364.02.
Profile print: w=0.85 f(0) = 1.0633. Smoke output:
`phaseB2nbopt_tB_smoke_output.txt`. The smoke (40 steps <
the 50-step checkpoint interval) wrote no checkpoint; no
tB checkpoint existed at full launch, so the full run
starts FRESH. Full T=100 run launched next, detached.

**T-B full run LAUNCHED (Oct 28, 2026, ~07:16 UTC, pid
6756; detached setsid/nohup; output
`phaseB2nbopt_tB_output.txt`).** FRESH START; t=0 row
reproduces the smoke exactly (E = 689.306, Q_L = +365.02,
peaks ∓6.90, amps 1.0626). Classification per §3.1 verbatim
(T-B.3) when it lands (~3.7 h at the production rate).

**Runtime-restart kill + checkpoint recovery (Oct 28, 2026,
~07:44 UTC):** the T-B run was killed by a runtime restart
after its step-200 checkpoint (last pre-kill print t=17.3:
E = 684.799, E_m = 654.034, sep = 9.00, healthy, no NaN).
Relaunched identically (pid 1640, Oct 28, 2026, 07:51 UTC):
printed "RESUMED from checkpoint step 200 (t=15.00)".

**Second runtime-restart kill + recovery (Oct 28, 2026,
~09:21 UTC):** killed again after the step-750 checkpoint
(last pre-kill print t=56.9: E = 653.477, E_m = 552.464,
sep = 7.80, healthy, no NaN). Relaunched identically (pid
1640 in the restarted pid namespace, Oct 28, 2026, 09:22
UTC): printed "RESUMED from checkpoint step 750
(t=56.25)".

**T-B full run COMPLETE (Oct 28, 2026, ~10:4x UTC).**

**CLASSIFICATION: UNCLEAR (§3 table) — of the bound-UNCLEAR
subtype pre-registered in T-B.3 (no cutoff, final-third slope
≤ +0.05, pair still in-box at t=100). REGISTERED IMPLICATION
(T-B.3): the initial-data construction is EXONERATED — with
Step 8's own initial field, the production machinery still
binds the pair, so the map-vs-production split lives in
scheme / box / boundary / dt. Prime suspect for the follow-up
triage (T-C, NOT launched by T-B; parent's decision): the
boundary — T-B's open box shed 12.467% of whole-box E over
the window, essentially run #3's 12.485%, vs the map
reflecting box's 0.069%.**

Run integrity: two runtime-restart kills, both recovered
identically from cell-keyed checkpoints (step 200, RESUMED
t=15.00; step 750, RESUMED t=56.25 — logged above). No
science lost.

Validity (T-B.2 / R2 gates): no NaN anywhere in the output;
G=0 constraint columns at roundoff throughout (H_L2 ≈
2.0e-21 at every print; the V6 ratio criteria are
satisfied-trivially for the flat cell, as registered). The
t=0 ID comparison against both parents is tabulated in the
smoke entry above (all brackets passed). VALID run.

What the run printed (output
`phaseB2nbopt_tB_output.txt`): the pair approached (sep
13.80 → 6.00 by t=12.4), overlapped repeatedly (minimum
printed sep 0.60 at t=29.7), and never separated: a
sustained bound oscillation for the full window, tracking
run #3's trajectory closely despite the different ID. No
CUTOFF line; no peak ever past |z| = 7.80; maximum sep
15.60 (t=94.0). Final print (t=100.0): Q = 0.00, E = 603.367
(dE = −12.467% vs t=0 689.306), E_m = 558.492 (dE_m =
−15.056%), |Q_L| + |Q_R| = 601.25 (t=0 730.03, dQmag =
−17.640%), masked |Qm_L| + |Qm_R| = 584.65 (dQmag_m =
−17.184%), max|phi| = 1.0489, peaks z = ∓6.30, sep = 12.60,
cen_z = −0.000. (Run #3's finals, for contrast: E −12.485%,
E_m −15.105%, sep 12.60 — the production outcome is
essentially unchanged by the ID swap.)

Category tests (§3 table, final third = the 15 prints
t = 66.8…100.0, as judged for run #3):
- MERGE: no — two distinct peaks at every print.
- CAPTURE: FAILS — per-peak amps ≥ 0.638 at every
  final-third print (min 1.0204) and slope ≤ +0.05 both
  hold, but sep < 10 at every final-third print FAILS
  (14 of 15 prints have sep ≥ 12.00; range 9.60–15.60);
  and both R2 drift tests FAIL at the 5% value on the
  masked quantities (dE_m = −15.056%, dQmag_m = −17.184%).
- PASS-THROUGH: FAILS — sep > 20 before cutoff never
  occurs (max 15.60, no cutoff), and the final-third
  least-squares slope of sep is +0.0100 per unit time vs
  the required > +0.05. (Both peak amps ≥ 0.638 hold.)
- BOUNCE: FAILS — min sep 0.60 ≤ 2 (full overlaps).
- DISPERSED: no (final max|phi| = 1.0489 ≥ 0.3 × 1.0633).
- ⇒ UNCLEAR by the table's remainder rule; bound-UNCLEAR
  subtype per T-B.3 (no cutoff; slope +0.0100 ≤ +0.05;
  pair in-box at t=100, peaks ∓6.30).

Reporting flag (T-B.2 item 3 / R2): **bulk-compromised** —
the masked |Q| sum's loss passed 25% during the run
(deepest printed −88.66% in the t=29.7 overlap phase),
recovering to −17.184% at t=100. Same mechanism as run #3:
the conjugate pair's radius-6 peak masks overlap during
encounters and the opposite charges cancel inside the
shared volume; attached as a flag, never a reclassification.

**Flip runs #4/#6/#7: §3.2 release condition NOT met.**
T-B did not re-establish a PASS-THROUGH control in the
production code (its verdict is bound-UNCLEAR), so the
§3.2 gate stands: GR flip verdicts remain suspect and the
flip runs remain HELD. They are NOT launched. The T-C
follow-up (boundary triage) is the parent's decision.
Next in span: run #10 (GR dip d=7.5).

### Run #10 — GR DIP SPOT CHECK d=7.5 (G=0.001, dx=0.30, L=15, T=100) — completed (Oct 28, 2026)

Launched Oct 28, 2026, ~10:5x UTC (pid 5483, detached;
driver `phaseB2nbopt_t3dip_ckpt.py 0.001 7.5 0.30 100 2.5
15`, output `phaseB2nbopt_t3_run10_dipgr75_output.txt`).
FRESH START; t=0 reproduces the GR E0 build exactly
(E = 400.516, E halves sum 400.5161, H/maxrho = 2.058e-04,
identical to the d=7.5 GR reference; Q_L/Q_R = ±205.27,
peaks z = ∓3.60, sep = 7.20, alpha_min = 0.8857). Its §4.3
shape verdict is already sealed at build level (NOT
CONFIRMED, +0.24 vs the ≤ −3 bar); this run is the GR
evolution record (bounded-structure behaviour in full GR),
and its prints may satisfy the settled design's reuse
clause for the d=7.5 settled point. ~3.7 h at the L=15
rate.

**Runtime-restart kill + checkpoint recovery (Oct 28, 2026,
~11:2x UTC):** run #10 was killed by a runtime restart after
its step-150 checkpoint (last pre-kill print t=12.4:
E = 400.433, E_m = 388.527, sep = 4.80, H/maxrho = 6.062e-04,
healthy, no NaN). Relaunched identically (pid 1642, Oct 28,
2026, ~11:23 UTC): printed "RESUMED from checkpoint step
150 (t=11.25)".

**Second runtime-restart kill + recovery (Oct 28, 2026,
~13:2x UTC):** run #10 killed again after its step-950
checkpoint (last pre-kill print t=69.3: E = 393.987,
E_m = 376.629, sep = 7.20, healthy, no NaN). Relaunched
identically (pid 1646, Oct 28, 2026, ~13:31 UTC): printed
"RESUMED from checkpoint step 950 (t=71.25)".

**Third runtime-restart kill + recoveries (Oct 28, 2026):**
pid 1646 was killed after its step-1250 checkpoint (last
pre-kill prints to t=91.6, E = 389.969, healthy). An
unattributed relaunch (not by this shepherd — apparently
another executor during a restart gap) resumed step 1250
at ~14:34 UTC and printed t=94.0 (E = 389.455, continuous
with the trajectory), then died at ~14:35 UTC without
writing a further checkpoint. After a watch window showed
no active executor, this shepherd relaunched identically
(pid 8882, Oct 28, 2026, ~14:58 UTC): "RESUMED from
checkpoint step 1250 (t=93.75)" — the deterministic resume
reproduces the unattributed attempt's few steps exactly;
no science lost.

**Run #10 COMPLETE (Oct 28, 2026, ~17:2x UTC).** Validity:
no NaN anywhere in the output (grep count 0); constraint
ratios inside the §2.2/V6 ceilings at every print (max
H/maxrho = 2.372e-03, max M/maxrho = 8.970e-04, both
< 1e-2). Kill/relaunch history (all logged above as they
happened): restart kills after the step-150, step-950 and
step-1250 checkpoints; the step-1250 checkpoint was resumed
four times in total across two racing shepherds (an
unattributed relaunch ~14:34 UTC, this shepherd's pid 8882
segment — printed t=94.0 then died — main chat's pid 1808,
and a further pair of near-simultaneous resumes at
~16:42 UTC of which pid 1808 survived to print t=99.0
before dying ~step 1320; the final segment, pid 4792,
resumed step 1300 and completed). All resumes were of the
same deterministic checkpoint lineage; duplicate t=0
segments in the output file are bookkeeping noise from
the races, and the trajectory rows are single-valued at
every t (42 unique prints, t=0…100). No science lost.

What the run printed: the at-rest GR d=7.5 pair oscillated
in separation for the full window (sep 0.60–9.60, repeated
full overlaps) with the same strong breathing as the flat
dip evolutions (transient low-amplitude wide phases — min
printed max|phi| = 0.2921 — recovering; max printed
max|phi| = 1.2369). Final (t=100.0): E = 387.411
(dE = −3.272% vs the t=0 build 400.516), E_m = 376.275
(dE_m = −4.036%), |Q_L| + |Q_R| = 295.20 (t=0 410.53,
dQmag = −28.094%), masked |Qm| sum 293.20 (dQmag_m =
−27.599%), max|phi| = 1.1040, peaks z = ∓4.80, sep = 9.60,
cen_z = −0.000. End state: a bounded two-peak structure in
full GR, neither dispersed nor merged — the §4.3
bounded-structure condition at t=100 is met on its own
terms (both peak amps 1.1040 ≥ 0.638; centroid |z| < 0.5),
while the §4.3 SHAPE verdict remains NOT CONFIRMED as
sealed by the t=0 build leg (E(7.5) − E(14) = +0.24 vs
the ≤ −3 bar; no d=14 GR evolution exists to form the
t=100 difference, and none is implied). The prints are
the record the settled-vs-settled design's reuse clause
may draw on for the d=7.5 point.

**Tier 3 span (queue entries 1–3) COMPLETE:** dip
criterion (c) PASS / flat dip CONFIRMED in full (§4.4);
Triage T-B bound-UNCLEAR, ID exonerated; run #10 GR
evolution record landed, §4.3 shape NOT CONFIRMED stands.
Flips #4/#6/#7 remain HELD. Next per the queue extension
(Skyler's tap, Oct 28, 2026): Triage T-C Arm 2.

### Triage T-C Arm 2 — STAGED, resource gate BLOCKED on VM memory (Oct 28, 2026)

Arm 2 authorized (Skyler's tap, Oct 28, 2026, ~7:03 AM CDT:
"Queue Arm 2 right after Run #10") and staged per design
§Triage T-C: T-B driver unmodified at L=18, output
`phaseB2nbopt_tC_arm2_output.txt`. One handling note,
recorded openly: T-C.3 lists checkpointing every 200
steps, but T-C.2 fixes the driver as UNMODIFIED — its
hard-coded cadence is every 50 steps. The unmodified
driver governs (cadence is bookkeeping, not a
classification input; more frequent checkpoints are
strictly safer under this VM's restart pattern).

**Blocker (verbatim state):** the T-C.2/T-C.4 resource
gate requires a measured t=0 smoke RSS; the smoke cannot
be honestly run in the current memory environment.
MemAvailable timeline (host MemTotal 8.1 GB, no swap):
~4.5 GB free when run #10's final segment ran (17:10
UTC); 3.2 GB at 17:20; 1.4 GB at 17:35 and still 1.4 GB
at 17:51; 0.41 GB at ~18:20; VM reboot ~18:35 UTC cleared
the tenant (4.34 GB), then other cells re-inflated —
2.6 GB by 18:40 UTC and falling. No local process holds
the memory (largest local RSS = the hatch daemon,
~0.4 GB); the consumption sits outside this cell's
process view. Even the L=16.5 fallback projection
(~5.9 GB) exceeds what is currently available, and an
OOM-killed smoke yields no valid gate measurement.
PARKED pending MemAvailable recovering to a level where
the smoke can measure (checked on a watch cycle); the
gate, brackets, fallback rule, and launch proceed
exactly as registered once it does. Flips #4/#6/#7
remain HELD; Arm 3 not authorized.

**T-C Arm 2 resource gate — ATTEMPTED at L=18 (Oct 28,
2026, ~19:2x UTC; on Skyler's direct instruction to try
the memory and see): GATE FAILS at L=18; registered
fallback invoked.** MemAvailable at attempt: 6.31 GB
(the outside-cell tenant had released its hold). Smoke
(`phaseB2nbopt_tB_ckpt.py anti 0 0.2 0.30 3 2.5 18`,
output `phaseB2nbopt_tC_arm2_smoke_output.txt`, RSS via
a resource-usage harness — /usr/bin/time does not exist
on this VM): the build completed and the t=0 row PASSED
all T-C.4 brackets (E = 689.437 in [681.2, 695.6];
Q_L = +365.07 in [360.4, 368.7]; peaks z = -/+6.90;
amps 1.0626 in 1.063 +/- 0.01; half-space self-check
exact; E within 0.13 of T-B's L=15 smoke value, as the
registration expected). The process was then OOM-KILLED
(SIGKILL, child exit -9) during the first evolution
steps at a measured peak RSS of 6.058 GB and still
climbing (n-cubed projection for the full run: ~7.6 GB).
Even the incomplete measured peak x 1.15 = 6.97 GB
exceeds the registered 6.5 GB gate. **Arm 2 does NOT
launch at L=18. Per T-C.2, the pre-named fallback
L=16.5 (n=111, sponge onset r=13.5) is invoked by this
open note, recorded BEFORE the fallback launch.** The
fallback gets its own smoke (brackets + the same
RSS x 1.15 <= 6.5 GB gate) before any full launch.

**T-C Arm 2 fallback smoke at L=16.5 — GATE FAILS in
the current memory environment (Oct 28, 2026, ~19:3x
UTC).** Smoke (`phaseB2nbopt_tB_ckpt.py anti 0 0.2 0.30
3 2.5 16.5`, output
`phaseB2nbopt_tC_arm2_smoke165_output.txt`): build
completed; t=0 row PASSED all T-C.4 brackets
(E = 689.418; Q_L = +365.06; peaks -/+6.90; amps
1.0626; self-check exact). The process was then
OOM-KILLED (SIGKILL, child exit -9) during the first
evolution steps at a measured peak RSS of 6.056 GB —
the first-step temporary spike exhausts the ~6.3 GB
available before the run can settle to its projected
~5.9 GB working set. The incomplete measured peak
x 1.15 = 6.96 GB > the 6.5 GB gate. **No Arm 2 launch
at either registered size in this memory environment.**
The registration names no second fallback; any other
L requires an open revision (Skyler's/parent's
decision). The gate stays ARMED: if MemAvailable
recovers materially (the L=16.5 smoke needs ~7 GB
headroom to complete and measure), the fallback smoke
re-runs and the launch proceeds exactly as registered.
Both smokes' t=0 brackets passed at both sizes — the
builds are valid; only the resource gate blocks.
Recorded verbatim per the try-it directive.

### OPEN REVISION — multi-gauge launch protocol for T-C Arm 2 (recorded Oct 28, 2026, BEFORE acting on it)

Skyler's directive, Oct 28, 2026, ~2:29 PM CDT, verbatim:
"What we do in the real world is have multiple gauges and
multiple read points to eliminate 1 faulty gauge."

The single-gauge MemAvailable gate (smoke RSS x 1.15
<= 6.5 GB — which FAILED at both L=18 and the L=16.5
fallback in the entries above, both smokes OOM-killed
at ~6.06 GB during the first-step spike) is REPLACED,
for the already-invoked L=16.5 fallback launch, by a
multi-gauge protocol:

- GAUGE A (sanity floor): MemAvailable >= 5.0 GB on 3
  consecutive checks, ~5 min apart.
- GAUGE B (empirical demand test): a probe process
  allocates and HOLDS 6.2 GB (above the measured
  6.056-6.058 GB smoke spike) for 60 seconds without
  being OOM-killed, then releases cleanly. A killed
  probe is a truthful NO — stop, record, watch stays
  armed.
- LAUNCH RULE: A AND B both pass -> launch Arm 2 at
  L=16.5 exactly as registered (fallback already
  invoked by the open note above; t=0 brackets already
  PASSED at this size, E = 689.418).
- GAUGE C (in-flight): the run's RSS is sampled
  periodically; the driver's 50-step checkpoints bound
  any loss. If the run is OOM-killed at the early
  spike despite the gauges, record verbatim and do NOT
  relaunch more than once without reporting to the
  main chat first (one automatic relaunch from
  checkpoint permitted if MemAvailable has materially
  risen since).

UNCHANGED by this revision: the section 3
classification bars, kill criteria K1/K2, the T-C.4
t=0 brackets, flips #4/#6/#7 HELD, Arm 3 unauthorized.
The x1.15 figure stays in the record above as the
superseded single-gauge rule (superseded, not erased).

**Multi-gauge protocol — first attempt (Oct 28, 2026):
GAUGE A FAILS.** Three consecutive checks ~5 min apart:
check 1, 19:30:01 UTC: MemAvailable 4.736 GB; check 2,
19:35:01 UTC: 3.008 GB; check 3, 19:40:01 UTC:
2.393 GB — all below the 5.0 GB sanity floor, and
falling through the series (the outside-cell tenant
load is rising again). Gauge B was NOT attempted (the
launch rule requires A first; a 6.2 GB probe into
2.4 GB available would be a foregone kill, not a
measurement). NO LAUNCH. The gate stays armed on the
tight watch: Gauge A re-runs when MemAvailable shows
a material recovery.

**T-C Arm 2 — SKYLER-DIRECTED LAUNCH ATTEMPTS AT L=16.5 (Oct 28, 2026, main chat).** Skyler's directive ~14:52 CDT: "Launch the in house just to see if it runs" — a direct override of the multi-gauge launch rule (Gauge A had FAILED at 19:30–19:40 UTC: 4.736 / 3.008 / 2.393 GB). Launched by the main chat from the staged spec (unmodified `phaseB2nbopt_tB_ckpt.py anti 0 0.2 0.30 100 2.5 16.5`, output `phaseB2nbopt_tC_arm2_output.txt`, detached setsid/nohup). ATTEMPT 1 (~14:52 CDT): FRESH START; build 13 s; t=0 print complete (elapsed=37 s) reproducing the fallback smoke EXACTLY (E=689.418, Q_L=+365.06, amps 1.0626, self-check exact); process then died during the first evolution steps, no further prints. ATTEMPT 2 (pid 8687, ~14:54 CDT, MemAvailable 6.58 GB at launch): build 3 s; t=0 print complete (elapsed=8 s), identical values; process gone within 90 s, no further prints. Both deaths sit at the same doorstep as both smokes (measured peak RSS 6.056 / 6.058 GB) despite MemAvailable reading 6.4–6.6 GB. Working conclusion (main chat, Oct 28): an effective per-process ceiling ≈6.1 GB exists on this VM, invisible to the MemAvailable gauge; mechanism not directly readable (dmesg permission-blocked; cgroup memory files not exposed in this cell). Corroboration: a 6.2 GB hold-probe from the main chat lost its exec session mid-run; a 2.1 GB probe completed normally; after the attempts, MemFree read genuinely ~6.0 GB with nothing running. NO further launches at L=16.5 or L=18 under the current record. Next step is Skyler's decision: an open revision to a smaller L (L=16, n=107, projects spike ~5.4 GB / settled ~5.3 GB — under the observed ceiling with margin; sponge onset r=13 vs Arm 1's 12), or outside compute (options sheet in preparation Oct 28). The shepherd agent (917f8162) was found dead ~14:56 CDT (runtime churn); recording duty assumed by the main chat; the 6-hourly queue-check cron remains as backstop watch.

**T-C Arm 2 — VENUE DECISION: KAGGLE (Oct 28, 2026, Skyler's tap ~15:06 CDT).** Skyler reviewed the outside-compute options sheet (`~/workspace/your_files/outside-compute-options-2026-10-28.md`) and directed: price is not a concern, but if the free option is just as good, use it ("if the free just as good? If so go do it"). Venue = Kaggle Notebooks (free, no card): 4 cores / 30 GB RAM, x86 (same architecture as home, so the t=0 exact-reproduction gate applies unchanged), 12 h batch sessions — the registered run (~6.3 h at home speed) fits one session. Size = **L=18, the registered full size** (Kaggle's 30 GB removes the memory constraint that forced the in-house L=16.5 fallback; fallback NOT invoked for this venue). Driver unmodified (`phaseB2nbopt_tB_ckpt.py anti 0 0.2 0.30 100 2.5 18`). The driver reads `phaseB2_matter_reduction.py` from an absolute home path; the Kaggle notebook recreates that path as a symlink to its staging dir — environment staging, not a code change. Package: `~/workspace/research/sttaz-v2/kaggle-tc/tc-arm2-kaggle.ipynb` (self-contained; setup → t=0 smoke + gate against E=689.418 ±0.6 / Q_L=+365.06 ±1.5 → full run only if the gate passes; driver checkpoints every 50 steps, so a re-run resumes). Kaggle "Save & Run All" batch mode (interactive sessions idle out). Verdict bars unchanged (§3 classification, K1/K2); flips #4/#6/#7 remain HELD under every outcome; Arm 3 still not authorized.

**T-C Arm 2 — LAUNCHED ON KAGGLE (Oct 28, 2026, ~15:12 CDT).** Notebook `notebook187d280bcf` under Skyler's Kaggle account (display name corrected to "Skyler Krieger"; username/URL remains skykerkrieger — cosmetic). Import verified: all four cells (intro / setup / smoke+gate / full run). Launched via "Save & Run All (Commit)", Version 1 — batch mode, not an interactive session. Kaggle showed "Running" + "1 Active Event" at launch; no phone verification was demanded. Gate outcome not yet known at launch: the smoke cell runs first inside the batch (targets E=689.418 ±0.6, Q_L=+365.06 ±1.5), and the full T=100 L=18 run executes only if GATE_OK. A watch cron (`kaggle-tc-arm2-watch`, hourly, goal-owned) checks the version status, harvests the outputs on completion, records the classification + K1/K2 here, and fills Paper 5 section 6.4. Estimated wall time 3–6.5 h from launch (estimate; Kaggle 4 cores vs the 2-core home timing the 6.3 h figure came from).

### PRE-REGISTRATION — Tier 2 G=0.005 resolution/dt check (queue entry 4) (recorded Oct 28, 2026, BEFORE launch)

Written by the executing crew under the queue's own instruction
(`~/workspace/research/compute-queue-2026-10-27.md`, entry 4:
"the exact dx/dt and the verdict bars are written into the Tier 2
results record BEFORE launch by the executing crew
(pre-registration, not post-hoc bars)"). This section is that
pre-registration; it is recorded before any finer-resolution run
of the cell exists. Cell authorized by Skyler Oct 27, 2026,
7:03 PM CDT.

- **Cell:** anti-phase, G=0.005, v=0.1 — the Tier 2 map cell with
  the fullest failure record (finite and healthy through
  t=40.08, fully NaN from the t=50.04 diagnostic print,
  reproduced deterministically on two attempts). Driver:
  `map_tier2/map_tier2_sweep.py` (Tier 2 map family, Phase 6
  lineage; grid x,y ±12, z ±24). Tier 2 map standard:
  dx=0.30, dt=0.12 (literals at `run_cell`, lines 328–329; the
  check changes exactly these two literals in a staged copy —
  the original file is never touched).
- **Registered refinement (primary): dx = 0.20, dt = 0.08** —
  one refinement level finer than the Tier 2 map standard,
  preserving the scheme's dt = 0.4·dx practice. Run to T=100.
  Estimated runtime ≈ 1.1 h at the home-VM rate (757.8 s
  standard-resolution baseline × (0.30/0.20)³ × (0.12/0.08)
  ≈ ×5.1); less on Kaggle's 4 cores (estimate, unmeasured).
- **Verdict bars (fixed here, before launch):**
  - **RESOLUTION-EXPLAINED** — the cell stays finite through
    t=100 at dx=0.20/dt=0.08 (no NaN in any diagnostic print).
    Report the final E, Q, and peak separation from the run's
    own prints. Reading: the standard-resolution G=0.005
    non-finiteness was a resolution artifact.
  - **STILL NON-FINITE** — a NaN appears at any point in the
    finer run. Record the time of the first NaN print (and the
    last finite print) verbatim. Reading: the weak-field
    scheme's limit at G=0.005 is confirmed at two resolutions.
  - **ESCALATION CLAUSE (pre-authorized by this same
    registration):** if the primary run is STILL NON-FINITE at
    dx=0.20/dt=0.08, ONE further run at **dx=0.15, dt=0.06**
    (same cell, same driver, same T=100; ≈3.4 h home-rate) is
    authorized without a new registration, judged by these same
    two bars. No third refinement is authorized by this
    registration.
- **Scope (unchanged from queue entry 4):** either outcome is a
  statement about the weak-field SCHEME's trust region only. It
  makes no physics claim about G=0.005 collisions, and it does
  not touch the G=0.001 flip result or any Tier 3 verdict.
- **Launch vehicle:** Kaggle package
  `kaggle-tier2-g005-check/` (staged driver verified
  byte-identical to `map_tier2/map_tier2_sweep.py`, Oct 28,
  2026). The notebook's profile-only smoke gates
  (w_phys = 0.8370 / f(0) = 1.0633 at G=0.001; w_phys = 0.7794 /
  f(0) = 1.0633 at G=0.005) run before the full cell, per the
  package GATE.md.

**T-C Arm 2 — KAGGLE t=0 GATE: PASS (Oct 28, 2026, checked ~15:27 CDT from the live batch log).** Smoke printed t=0 E=689.437 (target 689.418 ± 0.6 — inside the bracket, +0.019; not bit-identical to home, small library-version floating-point difference, exactly what the bracket exists for), Q_L=+365.07 (target 365.06 ± 1.5), max|phi|=1.0626, sep=13.80. "GATE: PASS" printed and the full run (anti 0 0.2 0.30 100 2.5 18) started on its own; at check time the version had been running ~16 min and the full run's own t=0 line was in the log (E=689.437, E_m=657.473). Venue move validated: the production driver reproduces its home starting numbers on Kaggle inside the pre-registered tolerance.

---

### ADDENDUM — supplementary period-aware capture classification, registered prospectively (Oct 28, 2026, ~9:05 PM CDT)

**Registration time:** Oct 28, 2026, ~9:05 PM CDT — registered
BEFORE the Triage T-C Arm 2 harvest (expected tonight, Oct 28,
2026, ~10:15 PM CDT). Motivated by hidden-pattern-hunt
candidate 10 (`~/workspace/your_files/hidden-pattern-hunt-2026-10-28.md`),
which flagged the classification remainder trap below and
recommended this registration be made before the T-C harvest
lands. This addendum ADDS a supplementary reporting
classification only. It alters no existing text, verdict, or
bar in this file.

**Verdict of record unchanged.** The original pre-registered
bars (§3.1 / §3 table and the T-B.3 subtype registration)
remain the verdict of record for T-C and for all prior runs.
Nothing already judged is re-judged under this addendum: Run
#3's UNCLEAR verdict and Triage T-B's bound-UNCLEAR verdict
stand exactly as recorded above.

**Supplementary criterion (registered verbatim).** A run
that fails CAPTURE only on the final-third separation clause
will additionally be reported with a period-aware
classification — CAPTURE-PERIODIC if the separation returns
below 10 after its final-third maximum, or if the separation
slope computed over an integer number of measured oscillation
periods (period from the run's own maxima spacing) is
≤ +0.05; otherwise ESCAPE-TRENDING. Both classifications
(original and supplementary) are reported side by side
whenever this applies.

**Motivating evidence (numbers as recorded in this file).**
Run #3 (flip control, anti, G=0, v=0.2) failed CAPTURE on
clause (i) alone: the amp and slope conditions held, but
"sep < 10 at every final-third print FAILS (14 of 15 prints
have sep ≥ 12.00; range 9.60–15.60)"; its final-third
least-squares slope of sep was +0.0074 per unit time against
the > +0.05 escape bar, so it fell to UNCLEAR by the table's
remainder rule. Triage T-B then failed through the same
clause the same way with different initial data: "sep < 10
at every final-third print FAILS (14 of 15 prints have sep
≥ 12.00; range 9.60–15.60)", final-third least-squares slope
+0.0100 per unit time, bound-UNCLEAR subtype. Near-miss from
the Tier 1 map (whose slope bar is the same +0.05): anti
v=0.15's final_third_separation_slope_per_t =
0.04819277108433689 (`map_tier1/results/anti_v0.15.md`) — a
~4% near-miss under the escape bar. The pattern: a bound
oscillator whose period (~15–20) and amplitude carry it past
sep 10 during the final third satisfies neither CAPTURE's
sep clause nor the escape slope bar, and lands in the
UNCLEAR remainder — twice, identically, in independent runs.

**Scope limit.** If T-C Arm 2 classifies cleanly under the
original bars, this addendum stays unused and the trap claim
weakens. The supplementary classification is a reporting
companion, never a replacement verdict, and it authorizes
no re-judgement of any completed run.

**T-C Arm 2 — COMPLETE; VERDICT RECORDED (Oct 28, 2026, ~10:27 PM CDT, main chat harvest).** Kaggle notebook187d280bcf: "Successfully ran in 26091.2s", FULL RUN EXIT CODE: 0. GATE: PASS (t=0 measured E=689.437 vs target 689.418 ± 0.6; Q_L=365.07 vs 365.06 ± 1.5). Driver FINAL line verbatim: t=100.0, E=639.638 (dE=-7.223%), E_m=583.539 (dE_m=-11.245%), |Qm_L|+|Qm_R|=609.84 (dQmag_m=-13.615%), |Q_L|+|Q_R|=643.20 (t=0 730.14, dQmag=-11.907%), max|phi|=1.0171, peaks -7.50/+7.50 amp 1.0171, sep=15.00. Shed anchors: t=100 shed 7.223% (Arm 1: 12.467%); t=66.8 E=657.102 -> shed 4.690% (derived from the printed E values; Arm 1: 7.729%). **K1: NOT FIRED** — 7.223% < 10.0%; moving the absorber out cut the shed by 5.24 points, well beyond K1's ~2.5-point line, so the shed is substantially boundary-linked and the drainage hypothesis is NOT killed. **K2: NOT FIRED** — 4.690% vs 7.729% differ by 3.04 points > 2.0; the bigger box materially changed the decision-window energy, so Arm 2 is NOT inconclusive-by-construction. **CLASSIFICATION (§3.1 bars): UNCLEAR, bound subtype on endpoint evidence** — final-third sep 13.80 (t=66.8) -> 15.00 (t=100), endpoint slope +0.036 <= +0.05, pair in-box at t=100, amps above the 0.638 bar, no cutoff, no NaN. OWED: the exact final-third slope fit from the full output file (tc_arm2_L18_output.txt); if the fit exceeds +0.05 the bound subtype falls to plain UNCLEAR and the implication returns to the parent under the design's "anything else" clause. **Supplementary classification (Oct 28 period-aware addendum): ESCAPE-TRENDING** — sep never returns below 10 in the final third and shows no oscillation; slow positive drift only. Original bars remain the verdict of record. **REGISTERED IMPLICATION (b) FIRES:** all run arms bind (Arm 1 bound-UNCLEAR, Arm 2 bound-UNCLEAR) -> the boundary is EXONERATED as the decisive ingredient in the map-vs-production split: delaying absorption did not restore separation. The split narrows to scheme / dt (BSSN vs the map's flat-KG scheme, dt 0.075 vs 0.12, diagnostic integrators). Recorded alongside, without contradiction: the shed itself is strongly boundary-dependent (K1 survived; shed nearly halved, 12.467% -> 7.223%) — the boundary moves the energy bookkeeping, not the pair's fate. The flip's baseline problem DEEPENS: no production PASS-THROUGH control for the GR flip cells exists at this cell. Any reformulation (different control cell, scheme triage T-D) is Skyler's decision. **Flips #4/#6/#7 remain HELD; T-C releases nothing; Arm 3 remains conditional/unauthorized.** Paper 5 §6.4 fill is owed from this record (overnight cron).

**Tier 2 escalation (dx=0.15/dt=0.06) — INTERIM (Oct 28, 2026, ~11:05 PM CDT, overnight cron Kaggle check).** Notebook notebook386ec1955e still RUNNING (not yet complete). GATE: PASS (both profile anchors exact). Finite through t=40.0 (E=133.31, last finite print); FIRST NaN at t=50.0 (E=nan), NaN through t=60.0 at check time, with overflow RuntimeWarnings between t=40 and t=50. Per the pre-registered bars a NaN at any point is STILL NON-FINITE — the run is tracking to that verdict at the third resolution (dx=0.30, 0.20, 0.15); final verdict recorded verbatim on completion. NO third refinement exists; this registration is exhausted either way.

**Paper 5 §6.4 — FILLED (Oct 28, 2026, ~11:05 PM CDT, overnight cron).** The §6.4 placeholder in `~/workspace/goals/road-to-real-physics-sttaz-weekly-project/files/paper5-draft-2026-10-28.md` was replaced with the completed Triage T-C section from the T-C record above (K1/K2 NOT FIRED; UNCLEAR bound subtype on endpoint evidence, exact slope fit still owed; supplementary ESCAPE-TRENDING; implication (b) — boundary exonerated as the decisive ingredient; flips remain HELD). Only the §6.4 placeholder was replaced; the draft's status header, §8 conclusions, and Appendix A still describe §6.4 as in progress — a consistency pass on those is owed and was NOT done under this run's "replace only the §6.4 placeholder" instruction.

### Tier 2 G=0.005 ESCALATION (dx=0.15/dt=0.06) — VERDICT (Oct 29, 2026, harvested ~12:06 AM CDT)

Kaggle notebook386ec1955e, Version 1 of 1, Complete/Successful, runtime 1h 49m 34s (6574.4 s). Judged under the pre-registered escalation bars (same two bars as the primary check; NO third refinement exists — this was the final authorized refinement).

- GATE: PASS (both profile anchors).
- FULL RUN: `map_tier2_sweep.py --case anti --G 0.005 --velocity 0.1 --tfinal 100` at dx=0.15/dt=0.06.
- Last finite print (verbatim): t= 40.0: E=133.31 Q=0.00 QL=50.15 QR=-50.15 Rrms=3.57 maxamp=1.1134 peaks z=-2.9/2.8 Phi_min=-0.2162.
- FIRST NaN print (verbatim): t= 50.0: E=nan Q=nan QL=nan QR=nan Rrms=0.00 maxamp=nan peaks z=-23.9/0.1 Phi_min=nan. NaN at every print thereafter through t=100.
- The sweep's own RESULT line: "RESULT anti_G0.005_v0.1: UNCLEAR" (its internal label, as at the primary resolution).

**Registration verdict: STILL NON-FINITE** — a NaN appears in the escalation run (first at t=50.0, last finite t=40.0). The weak-field scheme's limit at G=0.005 is now confirmed at THREE resolutions (dx=0.30, 0.20, 0.15), at the same t=50 doorstep each time. This registration is CLOSED; no further refinement is authorized. Scope unchanged: a statement about the weak-field SCHEME's trust region only; no physics claim about G=0.005 collisions, and no effect on the G=0.001 flip result or any Tier 3 verdict.

---

### T-C Arm 2 final-third slope fit — RETRIEVAL ATTEMPT, fit still OWED (Oct 29, 2026, Lane 2 item 1)

The exact final-third least-squares slope fit owed since the Oct 28, 2026
verdict record above was attempted on Oct 29, 2026 and could NOT be
computed, because the input file is not obtainable from this machine.
Recorded plainly, per the no-fabrication rule:

- **The input exists in exactly one place:** `tc_arm2_L18_output.txt`
  is an output file of Kaggle notebook187d280bcf (Version 1). The
  Oct 28 harvest read the version's log through the browser and
  recorded the FINAL line and the t=66.8 / t=100 anchors, but never
  downloaded the output file.
- **Not on disk:** a full-workspace filename search (Oct 29, 2026)
  finds no copy of `tc_arm2_L18_output.txt` anywhere under
  `~/workspace`. The local `phaseB2nbopt_tC_arm2_output.txt` is a
  different file — the in-house L=16.5 smoke/harness output (12 lines,
  t=0 prints only) — and cannot substitute.
- **No API route exists on this VM:** no Kaggle API credentials
  (`kaggle.json` absent everywhere under the home directory), no
  `kaggle` CLI installed (checked system pip and the STTAZ venv), and
  no Kaggle connector. The account's working sign-in is the browser
  (Google) route, which is the parent agent's tool, not available to
  the subagent pass that attempted this.
- **The analysis itself is ready:** `~/workspace/goals/road-to-real-physics-sttaz-weekly-project/hidden_files/tc_arm2_analyse.py`
  already implements the required fit (parses the driver's t / E / sep
  prints; least-squares sep slope over the final third, t ≥ 66.7 — the
  registered window is [66.8, 100]; K1/K2 re-checks included). It needs
  only the file.
- **What is needed (one browser step, parent/main chat):** open
  notebook187d280bcf → Version 1 → Output, download
  `tc_arm2_L18_output.txt` into `~/workspace/research/sttaz-v2/`, then
  run the analyse script and append the fitted slope here.

**Status of the verdict in the meantime — UNCHANGED.** Nothing in this
entry re-judges anything: the classification of record remains
**UNCLEAR, bound subtype on endpoint evidence** (endpoint slope +0.036
vs the +0.05 bar), supplementary ESCAPE-TRENDING, K1/K2 NOT FIRED, and
registered implication (b) FIRES — exactly as recorded Oct 28, 2026
above and as filled into Paper 5 §6.4. Paper 5 §6.4 is therefore NOT
corrected by this entry: the correction trigger is the fit itself
exceeding +0.05, and no fit exists yet. If the eventual fit exceeds
+0.05, the bound subtype falls to plain UNCLEAR, the implication
returns to the parent under the design's "anything else" clause, and
§6.4 must be corrected at that time.


**T-C Arm 2 final-third slope fit — COMPLETED (Oct 29, 2026, ~12:00 PM CDT, main chat).** The full output was retrieved from Kaggle notebook187d280bcf (notebook "Download output" archive via the browser route; file extracted and placed at `~/workspace/research/sttaz-v2/tc_arm2_L18_output.txt`, 76 lines; its TB FINAL line matches the Oct 28 harvest verbatim: E=639.638, E_m=583.539, sep=15.00). Fit with `tc_arm2_analyse.py` plus an independent recomputation: the registered final third is the 15 unique diagnostic prints t = 66.8…100.0; least-squares sep slope = **+0.0623 per unit time** (the analyse script's +0.0626 double-counts the t=100 TB FINAL line as a 16th row; the judgement is identical either way). Final-third sep range 10.2–16.2. K1/K2 re-checked from the file: shed at t=100 = 7.223% < 10% → **K1 NOT FIRED** (unchanged); shed at t=66.8 = 4.690% vs Arm 1's 7.729%, diff 3.039 > 2.0 → **K2 NOT FIRED** (unchanged). **CONSEQUENCE, per the registered rule recorded Oct 28: the fit exceeds +0.05, so the bound subtype FALLS — T-C Arm 2's classification is now plain UNCLEAR.** Registered implication (b) does NOT fire on Arm 2; the implication returns to the parent under the design's "anything else" clause (the boundary is no longer exonerated as decisive on this record — the shed remains strongly boundary-linked per K1/K2, and Arm 2's pair drifts outward at +0.0623 with separation never below 10.2 in the final third). The supplementary period-aware label **ESCAPE-TRENDING stands** and is now consistent with the fitted slope. The Oct 28 endpoint-based classification (UNCLEAR, bound subtype, endpoint slope +0.036) remains in the record above, superseded by this fit, not erased. **Flips #4/#6/#7 remain HELD; Arm 3 remains conditional/unauthorized.** Paper 5 §6.4 and every statement depending on it (status header/abstract, §1, §8, Appendix A row) are corrected from this entry.

---

## ADDENDUM (Oct 29, 2026) — Tier 2 G=0.005 pre-NaN profile comparison (Lane 2, item 2)

Appended after the fact; nothing above is altered. The Tier 2 registration
verdict of record — **STILL NON-FINITE at dx=0.30/0.20/0.15, registration
CLOSED** — is unchanged. Full analysis: `tier2-prenan-profile-comparison-2026-10-29.md`
(same directory). This addendum records the comparison and its judgement in
the results record.

**Framing correction (verified on disk):** the Tier 2 map driver
(`map_tier2/map_tier2_sweep.py`, weak-field Poisson scheme, Phase 6 lineage)
prints **no H_L2 / M_L2 constraint residuals at any resolution** (grep count 0
in driver and in the dx=0.30 log) — it has no BSSN constraints to violate.
The comparison therefore uses the growth diagnostics the logs actually carry:
E, Q_L, R_rms, maxamp, peak separation, Phi_min, and the RuntimeWarning stream.

**dx=0.30 pre-NaN profile** (complete series on disk,
`map_tier2/results/anti_G0.005_v0.1_run.log`, re-verified line by line):

| t | E | Q_L | R_rms | maxamp | sep | Phi_min |
|---|---|---|---|---|---|---|
| 0.00 | 147.740 | 66.107 | 7.469 | 1.0622 | 13.80 | −0.1945 |
| 10.08 | 146.858 | 60.346 | 6.856 | 1.1273 | 12.60 | −0.2119 |
| 20.04 | 149.793 | 62.117 | 6.274 | 1.1188 | 12.00 | −0.2095 |
| 30.00 | 144.216 | 58.730 | 5.458 | 1.1262 | 9.60 | −0.2150 |
| 40.08 | 135.835 | 52.681 | 4.449 | 1.1365 | 7.80 | −0.2262 |
| 50.04 | NaN | NaN | 0.00 | NaN | (peak at box edge) | NaN |

Whole-run to the last finite print: E **−8.06%** (falling; largest single move
is the final −8.38 drop), maxamp **+6.99%** total (+0.92% in the last
interval), Q_L **−20.31%**, R_rms 7.469 → 4.449, Phi_min deepening +16.30%,
sep 13.80 → 7.80. **No diagnostic shows a developing runaway at print
cadence** — gentle, monotone approach-and-overlap. The catastrophe is
confined to the single unobserved interval (40.08, 50.04]: first
RuntimeWarnings after the t=40.1 print are overflows in the sextic
combination s = p1² + p2² and Vp = 1 − 2s + 1.5s² (sweep lines 394–399,
428–429), then the evolution multiply (lines 430–431), then the Laplacian
(lines 385–389) once the field is already non-finite.

**Cross-resolution doorstep (last finite print, t ≈ 40):**

| dx / dt | E | Q_L | R_rms | maxamp | sep | Phi_min |
|---|---|---|---|---|---|---|
| 0.30 / 0.12 | 135.83 | 52.68 | 4.45 | 1.1365 | 7.80 | −0.2262 |
| 0.20 / 0.08 | 139.70 | — | — | — | — | — |
| 0.15 / 0.06 | 133.31 | 50.15 | 3.57 | 1.1134 | 5.7 | −0.2162 |

(dx=0.20 rests on harvest spot-reads — only E was recorded; dx=0.15 on the
verbatim prints in the escalation verdict section above.) Doorstep energies
span 133.31–139.70 (mean 136.28, ±2.3%) — the same solution in the same state
at the same time. The finer run is slightly further along the same approach
(sep 5.7 vs 7.80; Q_L shed −24.1% vs −20.3% from the common t=0 value
66.11). Failure signature identical at all three: overflow warnings in the
same terms between the t=40 and t=50 prints, first NaN at the t=50 print,
NaN thereafter. The failing interval (40, 50] holds ≈83 steps at dt=0.12,
≈125 at dt=0.08, ≈167 at dt=0.06 — the blow-up sits at the same **time**,
not the same step count.

**Judgement: the profiles point at the solution/driver, not the mesh.**
(1) A mesh instability's onset is set by the grid; refining dx and dt by
×1.5 then ×2 does not move it at all here. (2) There is no pre-NaN growth
curve for the mesh to own — every complete-record diagnostic is gentle and
monotone through the last finite print; the explosion happens inside one
diagnostic interval, in the same interval, at every resolution. (3) The
three resolutions agree on the physical doorstep state and overflow in the
same terms. This confirms the Oct 28 pattern flag's working interpretation:
the weak-field Phi-every-step scheme reaches a state — the G=0.005 merger
overlap — whose amplitudes overflow its own potential terms when the
solution arrives there, regardless of resolution. Limits, recorded plainly:
the intra-interval growth shape is unobserved everywhere (print cadence
≈10 t at all resolutions), and this comparison cannot separate "the scheme
cannot represent this merger" from "the weak-field equations blow up at
this merger" — that separation would need a different scheme or a full-GR
run of the cell, both outside the closed registration.
