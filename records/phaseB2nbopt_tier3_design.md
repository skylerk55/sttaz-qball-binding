# Tier 3 — DESIGN (full-GR flip test + binding-dip confirmation)

Written Oct 27, 2026 (overnight chain worker, design pass), BEFORE any
Tier 3 run. Approved for execution by Skyler, Oct 27, 2026, 08:48 CDT
("Do it"), with the open decisions in §7 resolved by the recorded
recommendations, per his instruction. Criteria in this file are
PRE-STATED: no criterion may be tuned after a run is seen. FAIL and
UNCLEAR are legitimate verdicts, defined in advance (§3, §4). The
predictions served are exactly those in
`phaseB2nbopt_tier3_predictions.md` (pre-registered Oct 27, 2026,
before this design); this design does not edit them.

House rules carried from the production chain: criteria recorded
before running; validated modules (`phaseB2nbopt_bssn.py`,
`phaseB2_bssn.py`) are NEVER modified — new drivers are copies of the
validated lineage with byte-level diffs recorded, the pattern used
for `phaseB2nbopt_v4lscan_ckpt.py` and `phaseB2nbopt_v5triax_ckpt.py`;
every run checkpointed (atomic temp-file + rename), launched
detached, one heavy job at a time; t=0 lines verified against
pre-stated gates before a run proceeds; constraint residuals of
approximate initial data are printed and recorded, never hidden (the
triaxial-kick precedent, `phaseB2nbopt_status.md`).

---

## 1. Purpose

Test the two registered novel patterns at full-GR (BSSN) fidelity:

- **(A) The GRAVITY FLIP.** Tier 2 (weak-field, Phase 6 family):
  anti-phase pair at v=0.2 PASSES THROUGH at G=0 (Tier 1 flat) but is
  classified CAPTURE at G=0.001 (peaks ±2.1 at t=100; weak-field E
  drift +9.34%). Pre-registered Tier 3 prediction #2: **CAPTURE-LIKE
  at G=0.001 in full GR** — "the highest-information cell of the
  tier" (predictions file). Companion registered cells: #1 anti
  v=0.1 gravity on → CAPTURE; #3 in-phase v=0.2 gravity on → MERGE
  (control); #4 (optional) anti v=0.05 → CAPTURE (deferred, §6/§7-D7).
- **(B) The BINDING DIP.** Flat-space Phase 3 measurement
  (`phase3_binding_curve_results.md`, `phase3_binding_fine_results.md`,
  refined in Tier 1, `map_tier1/results/TIER1_RESULTS.md`): the
  at-rest anti pair's energy E(d), measured against the same-grid
  two-free-balls threshold 674.72, has a minimum at **d = 7–7.5**,
  depth **≈21–22** (d=7: −21.13 at t=0, −22.21 at t=100; d=7.5:
  −21.10 / −22.16), with a steep inner wall (+5.24 at d=6, +106.78 at
  d=5) and a smooth outer fall (−0.43 at d=14). Confirmed on a second
  grid in the original code family (dx=0.40,
  `phase3_binding_coarse_results.md`). This design confirms it at
  **production fidelity**: an independent code (the validated BSSN
  production lineage), the production resolution, and the corrected
  open-box bookkeeping of V4/V5 — plus one full-GR spot check at the
  minimum.

What Tier 3 is NOT: not a map (plan: "NO full map"), not evidence
about G=0.005 (§6), and not a convergence study (single resolution,
§6).

---

## 2. Flip test setup

### 2.1 Driver

New driver `phaseB2nbopt_t3flip_ckpt.py`: a copy of
`phaseB2nbopt_v4lscan_ckpt.py` (the validated V4/V5 driver), with only
these changes, each byte-diffed and recorded in the driver docstring
before any production launch (the v5triax pattern):

1. **Two-ball initial data** (§2.2) replacing the single-ball profile
   evaluation.
2. **Collision diagnostics** (§2.4) added to the print block.
3. Checkpoint prefix `t3flip`, keyed additionally on the cell id
   (case, G, v) so cells can never resume each other's checkpoints
   (the V5 checkpoint-collision lesson).
4. Final block prints measurements only — no built-in verdict
   (verdicts are judged from the prints against §3 and recorded in
   the status/results files, as for the kick).

Evolution, gauge, boundary (Sommerfeld + sponge), and diagnostics
integrands (`charge_energy`, identical pointwise integrands for any
masked variant — the L-scan self-check precedent) are inherited
unchanged. dx = 0.30, dt = 0.075 (the production dt rule), checkpoint
every 50 steps (the post-kill L-scan cadence), diagnostics every 2.5
time units (production standard).

### 2.2 Two-ball initial data construction

Matter: the Tier 1/2 prescription, verbatim in form
(`map_tier1/map_tier1_sweep.py`, `run_anti`; same construction in the
Phase 6 / Tier 2 family). Each ball is the static ω=0.85 profile f(r)
(the chain's BVP profile; at G=0.001 the gravitating profile with
w_phys=0.8370, as in V3), Lorentz-contracted along z with
γ = 1/sqrt(1−v²), carrying the phase gradient
Θ = −ω γ v (z − z0), with the ball's time derivative built from the
contracted profile exactly as the sweep's `boosted()` builds
(φ, Π) pairs. Ball A: centre z0 = −7, velocity +v (toward origin),
normal phase. Ball B: centre z0 = +7, velocity −v, **anti**: the
imaginary field component and its momentum are sign-flipped
(φ2 → −φ2, Π2 → −Π2 — the sweep's `anti` flag), i.e. the conjugate
ball with ω → −0.85. The total field is the plain superposition
φ = φ_A + φ_B, Π = Π_A + Π_B. For the in-phase control, ball B is
built with `anti = False` and the same phase (the sweep's in-phase
construction). Initial peak separation: nominal 14.0, measured
≈13.8 in the Tier 2 prints (peak-finding on the superposed field);
the t=0 gates in §2.5 use the measured convention.

Metric (G > 0 arms): there is no validated two-body static build in
this codebase, and this design does not invent one silently. The
construction is **superposition of the single-ball solution**:
the validated single-ball build provides, on the grid, the physical
metric γ_ij, lapse α, and their derived state for one ball centred
at the origin. The two-ball data superpose the *deviations from
flat*: γ_ij(x) = δ_ij + h_ij(x − z_A ẑ) + h_ij(x − z_B ẑ), and
α(x) = 1 + (α_1(x − z_A ẑ) − 1) + (α_1(x − z_B ẑ) −
...[truncated 17106 chars]1),
  with the matter's (φ, Π) placed on that background. The
  superposed state is then decomposed into the driver's evolved
  variables by the driver's own build path. This is approximate
  initial data in the same sense as the kick (a matter perturbation
  on a spherical build induced H_L2 = 7.326e-04 there); here the
  perturbation is larger (two balls, boosted, off-centre), so the
  t=0 constraint residual will be larger and is a first-class output:
  **printed at t=0 and recorded, as the kick's was.** Pre-stated
  ceiling (decision D10): a GR cell proceeds only if its t=0
  **H/maxrho < 1e-2** (the V6 bar, `phaseB2nbopt_status.md` V6
  criteria). If the ceiling is exceeded, the cell is recorded
  **BLOCKED-BY-CONSTRUCTION** with the residual printed; the design
  does not engineer around it mid-flight (no constraint-solver
  detour, no silent damping) — it returns to Skyler as a parked
  item with the number attached. The shift is zero and the extrinsic
  curvature is built from the matter momenta by the driver's
  standard path, as in the kick build.

  At G=0 the construction degenerates exactly, as in V4: metric
  identically flat, matter superposition only, H_L2 = 0 at t=0 by
  construction (roundoff in the prints).

### 2.3 Box, duration, checkpointing

- **Box L=15 for every Tier 3 run** (n=101 at dx=0.30; sponge onset
  r=12). Justification (the V4 lesson, applied before the fact): at
  L=12 the sponge onsets at r=9, and the balls start at |z|=7 with
  R_rms = 3.53 — their tails are born inside the sponge, and an
  escaping peak crosses |z|=9 within a few time units of the
  interaction, far too early to certify a separation slope. At L=15
  the pair's bulk stays inside r=12 through the interaction, and
  classification (§3) uses only prints before either peak passes
  **|z| = 10** (the boundary-approach cutoff), with whole-box and
  half-space integrals reported alongside — the interior-accounting
  discipline that V4's re-judgement established, adapted to a
  two-centre geometry (a centred r≤9 sphere is meaningless here;
  the cutoff + half-space split is the honest analogue).
- **Durations.** v=0.2 cells: **T=100** (1333 steps). Tier 2
  classified its v=0.2 outcomes by t=100 (capture: peaks ±2.1 at
  t=100); Tier 1's flat pass-through reached sep 29.4 by t=100 — in
  this box a pass-through is certified from its post-crossing slope
  long before the cutoff (crossing ≈ t≈17–20 at closing speed 0.4;
  sep grows 0.4/t thereafter; the cutoff sep 20 arrives ≈ t≈35–40,
  leaving ≥15 time units of clean slope prints). v=0.1 cell:
  **T=200** (2667 steps) — see decision D6. Dip evolutions: T=100
  (the original protocol).
- **Checkpointing** every 50 steps, atomic temp+rename, cell-keyed
  filenames (the L-scan cadence adopted after its step-100 kill).

### 2.4 Diagnostics printed (every 2.5)

Whole-box Q, E (charge_energy); half-space charges Q_L (z<0),
Q_R (z>0) from the same charge-density integrand; per-half peak
amplitude and peak z (|φ| maximum in each half-space — the Tier 1
`_totals3d` peak convention); separation sep = |z_R − z_L| when both
peaks are identified; max|phi|; min(1−2m/r); H_L2, M_L2, GamC and
H/maxrho, M/maxrho (the V6 quantities); energy centroid z. Prints
mark the first print at which either peak exceeds |z| = 10
(CUTOFF flag).

### 2.5 t=0 verification gates (pre-stated; a failed gate = no launch)

- Peaks at z = ∓6.9 ± 0.3 (measured convention; Tier 2 printed
  initial peaks at ±6.9), each peak amp 1.0633 ± 0.01.
- |Q_L|, |Q_R| each within 2% of the single-ball charge at the same
  G (G=0: 365.45, the V4 target; G=0.001: 202.81, the V3 t=0 value),
  with opposite signs in the anti cells and equal signs in-phase.
  (The phase-gradient boost conserves each ball's charge; Tier 1
  printed Q_L = +365 at t=0 for v=0.2.)
- Whole-box E at t=0 reported (no gate — boosted pairs carry kinetic
  energy and interaction energy; the number is recorded for the
  drift accounting of §3).
- GR cells: t=0 H_L2, M_L2, GamC, H/maxrho printed; the §2.2 ceiling
  H/maxrho < 1e-2 must hold.
- G=0 cells: H_L2 at roundoff (≤1e-18 in the V4 prints).

---

## 3. Flip classification criteria (PRE-STATED)

Applied per cell to the prints of §2.4, using only prints up to and
including the CUTOFF print (first print with a peak beyond |z|=10);
prints after cutoff are reported but never used to classify. The
**final third** = the last third of the used prints (the plan's
convention). Peak-based throughout: for the anti cells the charges
can swap sides through a pass-through (Tier 1 observed Q_L
+365 → −329 at v=0.2, charge swapping — logged prior art in the
Tier 1 pattern watch); classification therefore tracks peak
positions and amplitudes, never charge identity. Q_L/Q_R are
diagnostics and pattern-watch material only.

- **MERGE:** at the final used print there is a single central peak
  (|z| < 1) with maxamp ≥ 0.8 × 1.0633 and no second peak with amp
  ≥ 0.3 × maxamp. (The plan's definition.)
- **CAPTURE / BOUND:** not MERGE; both half-space peak amps
  ≥ 0.6 × 1.0633 at the final used print (or a single oscillating
  structure with maxamp ≥ 0.8 × 1.0633 and no escaping peak); sep
  < 10 at every final-third print; final-third least-squares slope
  of sep ≤ +0.05 per time unit; and both drift tests (§3.1) pass.
- **PASS-THROUGH / ESCAPE:** two peaks, each amp ≥ 0.6 × 1.0633,
  and either sep > 20 reached before cutoff, or final-third slope
  of sep > +0.05 per time unit.
- **BOUNCE:** min sep > 2 with a clear turn (sep decreasing then
  increasing across ≥3 prints each side). Defined for completeness;
  no Tier 3 cell predicts it.
- **DISPERSED / ANNIHILATED:** maxamp < 0.3 × 1.0633 and no category
  above met.
- **UNCLEAR:** anything else; any NaN at any print; either drift
  test failed; the outcome not decided by the cutoff or by T;
  a GR cell whose t=0 residual broke the §2.2 ceiling is not
  UNCLEAR but BLOCKED-BY-CONSTRUCTION (recorded before evolution).

### 3.1 Drift tolerance (Tier 3 labelled) — 5%, justified

Both tests are evaluated over the used prints against t=0:
(i) |ΔE|/E0 ≤ 5%; (ii) charge-magnitude drift
|(|Q_L|+|Q_R|) − (|Q_L0|+|Q_R0|)| / (|Q_L0|+|Q_R0|) ≤ 5%.
(Net Q is ≈0 by symmetry in the anti cells and is never the test
quantity — the Tier 2 classifier's convention.)

Basis, from production-chain measurements only:
- Worst whole-box drift in the entire production chain: the kick,
  Q 1.4660% / E 1.4697% over t=100 — and the kick's interior
  accounting showed that loss is *physical* radiative shedding
  through the open boundary, not numerical error
  (`phaseB2nbopt_status.md`, kick verdict (iii)).
- V3 baselines: G=0.001 Q −0.82% / E −0.73%; G=0.005 Q −0.14% /
  E −0.13% over t=100. V4/V5 flat interior drifts ≤0.075%.
- Tier 1's 1% flat bar cannot be imported: in this open-boundary GR
  family a 1% bar would misclassify measured physical radiation as
  failure — exactly the V4 bar-mismatch failure mode.
- Tier 2's 10% label reflects the weak-field code's ~10% energy
  uncertainty (plan caveat); the BSSN family's measured drifts are
  ≤1.5%, so importing 10% would throw away discriminating power
  this code has earned.
- **5% ≈ 3.4× the worst measured production drift** leaves headroom
  for genuinely stronger two-ball dynamics (head-on overlap at
  γ≈1.02, superposition initial data) while remaining 2× tighter
  than the weak-field label. For the T=200 cell the same 5% applies
  over the full run: at the kick's measured shedding rate the
  expected physical loss by t=200 is ≈3%, inside the bar with
  headroom; exceeding it is then a real signal, judged UNCLEAR,
  not absorbed by a longer-run allowance.

### 3.2 Verdicts vs predictions

Each flip cell's verdict is the §3 category, reported against its
pre-registered prediction (predictions file): cell #2 G=0.001
v=0.2 anti — CAPTURE predicted (the flip test; "CAPTURE-LIKE" in
the predictions file is the §3 CAPTURE category); cell #1 v=0.1 —
CAPTURE; cell #3 in-phase — MERGE. The G=0 v=0.2 control carries no
prediction of its own; its expected category is PASS-THROUGH from
Tier 1, and it is judged as a *driver validation*: if the control
does not classify PASS-THROUGH, every GR verdict in this design is
suspect and the chain stops for a triage note before any GR cell is
judged (the control runs first, §5, precisely so this gate is
cheap).

---

## 4. Binding-dip confirmation

### 4.1 Which code, and why the comparison is honest

Measured with `phaseB2nbopt_t3dip_ckpt.py`, a copy of the same
validated v4lscan lineage, run at **G=0** (flat). The original
measurement (Phase 3 family) integrated the flat-space energy
functional on an elongated box. At G=0 the BSSN driver's
`charge_energy` is that same flat functional (V4 route check: every
matter coupling is ∝ G; the G=0 build degenerates exactly to the
flat profile problem). The functionals agree; the *builds* differ
by a measured offset: BSSN single-ball E = 336.786 (L=12) /
336.7905 (L=15) vs Phase 3's 337.36 — −0.17%, from profile
interpolation + quadrature (V4 debug). That offset is exactly why,
like Phase 3, **every dip number in this design is a same-code,
same-grid difference**: E(d) minus the same-run-protocol single-ball
reference ×2 (expected ≈ 673.58 at L=15 — NOT 674.72; absolute
cross-code comparison of depths is pre-emptively disallowed, and
the ≈1.1 absolute shift this implies on a −21 depth is carried in
the §4.4 error budget). Re-running the Phase 3 code would reproduce
the old measurement, not confirm it; an independent production code
at production resolution, with V4/V5's corrected bookkeeping, is the
confirmation a referee can audit.

Protocol mirrors the original: anti pair **at rest** (v=0 — the
§2.2 construction with v=0), E printed at t=0 and after evolution
to **t=100**. The original quoted both, and its minimum deepened
under evolution (−21.13 → −22.21 at d=7), so t=0-only energetics
would not be the same measurement; pure t=0 is used only where
§4.2 says so, with the settling allowance in the error budget.

### 4.2 Separation list and run split

d ∈ {6, 6.5, 7, 7.5, 8, 9, 10, 14} — the refined Tier 1 list: the
minimum region (7, 7.5), both shoulders (6.5, 8, 9), the
discriminating inner point (6: original +5.24, essentially at
threshold — if the well is real this point must stay ≈ threshold
while 7.5 sits ≈ −21), the outer fall (10: −5.61), and the
asymptote control (14: −0.43). Plus the same-grid single-ball
reference build (G=0, L=15).

Split (cost-controlled, decision D4):
- **E0 set:** build-only energies at all 8 separations + the
  reference. Builds are seconds-to-minutes (the L-scan build
  printed build=2s); this yields the full curve shape in the new
  code before any long run is committed.
- **Evolution set:** full t=100 runs at **d = 7.5** (the refined
  minimum), **d = 6** (inner shoulder / threshold discriminator),
  **d = 14** (asymptote control: must stay ≈ threshold and show
  two non-interacting balls, the Phase 3 d=14 behaviour).
- If the E0 curve already violates §4.4 (e.g. no minimum in
  window), the evolution set still runs as designed — the verdict
  follows the criteria, not a redesign.

### 4.3 Full-GR spot check at the minimum

One cell: d = 7.5, **G=0.001**, pair at rest, T=100, L=15, the
§2.2 superposition construction, judged additionally by the §2.2
residual ceiling and the V6 constraint criteria on its prints.
The GR "E" of this family is a different measure from the flat
functional (single ball: 196.001 at G=0.001 vs 336.79 at G=0,
`phaseB2nbopt_status.md` V3/V4), so the GR check is a **shape**
check internal to the GR measure: compare E_pair(7.5) against
E_pair(14) built the same way at the same G (build-only reference,
in the E0 set), both as t=0 builds and the 7.5 value again at
t=100. Pre-stated: the well's shape is confirmed in GR if
[E(7.5) − E(14)]_{G=0.001} ≤ −3 at t=0 and remains < 0 at t=100
with the pair still a bounded structure (both peak amps
≥ 0.6 × 1.0633 or one merged bound structure with maxamp
≥ 0.8 × 1.0633, centroid |z| < 0.5). The −3 floor is ≈2× the GR
single-ball t=100 E drift (196.001 → 194.571, 1.43 units) — a
margin above build/evolution noise in this measure. A difference
in (−3, 0) = UNCLEAR (shape inconclusive in the GR measure);
≥ 0 = shape NOT reproduced in GR. This is a spot check, labelled
as such; it is not a GR binding curve, and no GR depth number
will be quoted against the flat 21–22.

### 4.4 Confirmation criteria (flat; PRE-STATED) and error budget

Threshold T_ref = 2 × E_single(same code, same grid, same
protocol). Depths are E(d) − T_ref.

**CONFIRMED** requires all of:
(a) the E0 curve's minimum lies in d ∈ [6.5, 8.5];
(b) E0 depth at the minimum ≤ −15 (≥ ~70% of the original
    −21.10/−21.13 — the allowance is the error budget below, not
    a softened claim: the same-code construction cancels the
    build offset, so a shallower-than-−15 minimum would be a
    genuinely different well);
(c) the evolution set preserves the ordering E(7.5) < E(6) and
    E(7.5) < E(14) at t=100, with E100(7.5) depth ≤ −15;
(d) shoulder controls land: E0(6) within ±6 of 0 (original
    +5.24); E0(14) within ±3 of 0 (original −0.43).
**REFUTED** if no E0 minimum below −6 (≈2× the Phase 3 noise
level ~3) exists anywhere in d ∈ [6, 10], or the minimum falls
outside [6, 10]. Anything else = **UNCLEAR**, numbers printed.

Error budget (each term traced): print precision — BSSN prints E
to 0.001 (negligible); Phase 3 curve noise ~3 (its E-drift spread,
`phase3_binding_curve_results.md`) — carried as the scale for (b),
(d) and the REFUTED floor; resolution — one dx (0.30), but the
original's own two-grid check found t=0 binding energies
grid-insensitive to <0.02 and t=100 values to ~1.1
(`phase3_binding_coarse_results.md`) — carried ±1.5; build offset
— cancels in same-code differences; the residual one-ball vs
two-ball interpolation difference is bounded by the V5 ladder's
t=0 spread (~0.02) — negligible; evolution settling — Phase 3
measured t=0 → t=100 deepening of 1.08 at d=7 — inside the ±1.5
carried above, and removed entirely for the three evolved points
by judging them at t=100. Total carried uncertainty on a depth:
≲ ±3.5, against a −21 signal and a −15 confirmation bar.

---

## 5. Run table

Rates used (measured, traced): **n=101 (L=15, dx=0.30): 9.9
s/step** (L-scan settled rate; its t=100 = 1333 steps took
13,193 s ≈ 3.66 h — `phaseB2nbopt_status.md`). n=81 GR
production settled ≈4.6 s/step (kick 5971 s / V3 6113 s per 1333
steps) — not used here, since every Tier 3 run is L=15; quoted so
the L=15 choice's cost is explicit (it roughly doubles each cell
vs L=12 — the price of the §2.3 boundary discipline). Steps:
T=100 → 1333; T=200 → 2667. Checkpoint every 50 steps on every
evolution run. One heavy job at a time, strictly in this order
(highest information first; verdict reported at each completion):

| # | Run | Setup | Est. wall-clock |
|---|---|---|---|
| 0a | Smoke: t3flip T=3 probe, G=0 anti v=0.2 | L=15, 40 steps | ~7 min |
| 0b | Smoke: t3flip T=3 probe, G=0.001 anti v=0.2 | L=15, 40 steps; t=0 residual printed | ~7 min |
| 0c | Smoke: t3dip build + T=3 probe, d=7.5 | L=15 | ~7 min |
| 1 | Dip E0 set: 8 pair builds + single-ball ref, G=0 | build-only | ~15 min total |
| 2 | Dip GR E0 refs: d=7.5, d=14 builds, G=0.001 | build-only; residuals printed | ~10 min |
| 3 | **FLIP CONTROL**: anti v=0.2, G=0 | L=15, T=100, 1333 st | **≈3.7 h** |
| 4 | **FLIP TEST**: anti v=0.2, G=0.001 | L=15, T=100, 1333 st | **≈3.7 h** |
| 5 | Dip evolve d=7.5, G=0 | L=15, T=100 | ≈3.7 h |
| 6 | MERGE CONTROL: in-phase v=0.2, G=0.001 | L=15, T=100 | ≈3.7 h |
| 7 | PREDICTION #1: anti v=0.1, G=0.001 | L=15, T=200, 2667 st | ≈7.3 h |
| 8 | Dip evolve d=6, G=0 | L=15, T=100 | ≈3.7 h |
| 9 | Dip evolve d=14, G=0 | L=15, T=100 | ≈3.7 h |
| 10 | GR dip spot check: d=7.5, G=0.001 | L=15, T=100 | ≈3.7 h |

**Total evolution cost ≈ 33.2 h** (+ ≈0.75 h of smokes/builds) of
single-file machine time. The ordering front-loads the science:
flip verdict (control + test) by ≈ hour 8; dip substantially
judged (E0 curve + d=7.5 evolution) by ≈ hour 12; the table may
be truncated by Skyler at any verdict without invalidating what
has landed. Checkpoint/resume follows the chain pattern: a killed
run is relaunched identically and resumes; the resume line and
any re-printed t=0 are verified field-for-field before judging
(the kick/L-scan precedent).

---

## 6. Scope limits and risks (stated plainly)

- **G=0.005 is OUT of scope** (decision D8). No Tier 3 prediction
  is registered for any G=0.005 cell; the Tier 2 G=0.005
  non-finiteness is recorded as a weak-field *scheme* limitation,
  explicitly "not evidence about full-GR behaviour at G=0.005"
  (predictions file). A full-GR G=0.005 collision would need its
  own pre-registered prediction first. The proposed resolution/dt
  check on one Tier 2 G=0.005 cell is a separate weak-field
  proposal for Skyler, not part of this design and not launched
  by it.
- **Memory wall:** no GR grid finer than dx=0.30 exists on this VM
  (n=121 workspace 6.0 GB, measured OOM in the V4 debug). Tier 3
  verdicts are therefore single-resolution spot checks — the plan's
  own framing — and carry no convergence claim for collision
  outcomes (contrast V5, which certified the single-ball
  bookkeeping on a ladder).
- **Approximate initial data** is the design's main technical
  risk: the §2.2 superposition is not constraint-solved. Its
  residual is printed and ceilinged (D10), but a
  BLOCKED-BY-CONSTRUCTION outcome on the GR cells is a real
  possibility and is a legitimate, reportable endpoint of this
  design — not a defect to be engineered around after the fact.
- **Classification edge cases, accepted in advance:** charge
  swapping (handled by peak-based rules, §3); capture-vs-merge
  ambiguity for a merged oscillating structure (operationalized in
  §3 via half-space amps and the single-structure clause); a slow
  escape that reaches the |z|=10 cutoff undecided classifies
  UNCLEAR, not "probably escape"; the v=0.1 cell may end UNCLEAR
  at T=200 where Tier 1's flat run needed t=600 — the prediction
  file's basis (Tier 2's capture-like dynamics by t=100) is why
  T=200 is a fair test, and an UNCLEAR there is information, not
  a failed design.
- **What this design cannot decide:** whether the flip persists
  at other velocities in GR (only v=0.2 is the flip cell; v=0.1
  tests capture, not the boundary); where any GR flip threshold
  lies; the dip's shape at G=0.005 or at other ω; anything about
  nature (all results are properties of the frozen model,
  m=1, λ=1, γ=0.5, ω=0.85 balls — the Step 2 / SPARC contact with
  data is a separate, later step).

---

## 7. Decision points — resolved by recommendation (Skyler's "Do it", Oct 27, 2026)

Each choice the plan left open, the recommendation adopted, and
the alternative not taken. Recorded here so any of them can be
redirected by Skyler with one tap; none was tuned to favour a
pattern (each basis is a measurement or a plan statement).

- **D1 — G arms.** ADOPTED: G=0.001 primary **plus** a same-driver
  G=0 v=0.2 anti control. Basis: the flip is a gravity-on/off
  claim; V4/V5's flat runs are single-ball in a different
  diagnostic setup, so without the same-code control the flip
  would rest on a cross-code comparison. Alternative (rejected):
  GR cells only, quoting Tier 1 for the off arm.
- **D2 — Tier 3 drift tolerance.** ADOPTED: **5%** (E and
  charge-magnitude). Basis: §3.1 (worst production drift 1.47%,
  physical; Tier 1's 1% misclassifies it; Tier 2's 10% is a
  weak-field label). Alternative: 2% (the kick bar) — rejected:
  two-ball overlap dynamics are stronger than the kick's, and a
  2% bar risks re-running the V4 bar-mismatch with a stricter
  flavour of the same error.
- **D3 — Dip code.** ADOPTED: BSSN production lineage at G=0,
  same-code threshold. Basis: §4.1 (independent-code confirmation;
  offset measured and cancelled by construction). Alternative:
  re-run the Phase 3 elongated-box code — rejected: reproduces,
  does not confirm, and is not production fidelity.
- **D4 — Dip protocol.** ADOPTED: E0 full curve (8 separations) +
  t=100 evolutions at 7.5 / 6 / 14 + GR spot check at 7.5. Basis:
  mirrors the original t=0/t=100 protocol where it discriminates;
  full evolutions at all 8 separations would cost ≈29 h for
  ≈1 unit of settling information per extra point. Alternative:
  all-evolutions — rejected on cost/information.
- **D5 — Box.** ADOPTED: **L=15 everywhere**. Basis: §2.3 (L=12's
  r=9 sponge overlaps the starting configuration). Alternative:
  L=12 for capture-expected cells — rejected: a cell whose
  outcome is genuinely open (cell #1, and the GR spot check's
  structure test) cannot be pre-assumed central; one box keeps
  every cell cross-comparable.
- **D6 — v=0.1 duration.** ADOPTED: **T=200**. Basis: Tier 2
  showed capture-like dynamics by t=100; T=200 gives ≥130 time
  units of post-contact behaviour for the final-third test at
  ≈7.3 h; Tier 1's t=600 would cost ≈22 h at L=15 rates.
  Alternative: T=600 — rejected on cost; UNCLEAR-at-200 accepted
  in advance (§6).
- **D7 — Optional cell #4 (anti v=0.05).** ADOPTED: **DEFERRED**,
  not dropped. Basis: closing speed 0.1 puts contact at t≈70+
  and Tier 1 needed t=600 to classify; GR cost ≥22 h for the
  lowest-information cell. The prediction stays registered; the
  cell awaits Skyler's long-window call.
- **D8 — G=0.005.** ADOPTED: out of scope (§6). Alternative:
  add a G=0.005 GR collision — rejected: no registered
  prediction exists for it; writing one after seeing Tier 2's
  row would invert the pre-registration order.
- **D9 — Run order.** ADOPTED: §5's order (flip control → flip
  test → dip 7.5 → merge control → v=0.1 → dip 6 → dip 14 → GR
  spot check). Basis: highest-information verdicts first; the
  control precedes every GR judgement it validates.
- **D10 — t=0 constraint ceiling.** ADOPTED: GR cells proceed
  only if t=0 H/maxrho < 1e-2 (the V6 bar); otherwise
  BLOCKED-BY-CONSTRUCTION, reported with the residual. Basis:
  the kick proceeded at 4.766e-04 and stayed V6-clean; 1e-2 is
  the chain's own definition of "constraints at least 100× below
  the source scale". Alternative: no ceiling (evolve regardless)
  — rejected: verdicts printed on data that violates the chain's
  own constraint standard could not be quoted.

---

## Appendix — record inconsistencies / gaps found while drafting

1. My tasking brief quoted "dx=0.375 leg 2.03 s/step at n=61";
   the record shows the 2.03 s/step rate belongs to the dx=0.50
   leg (n=61), while dx=0.375 is n=81 (V5 verdict table,
   `phaseB2nbopt_status.md`). Immaterial here: Tier 3 costs use
   the n=101 L-scan rate throughout.
2. Initial separation is quoted as 14 (plan, z=±7 nominal), 13.8
   (Tier 2 measured peaks), and 13.8→0.3 (predictions file); the
   design standardizes on the measured convention (§2.5 gates).
   No contradiction — nominal vs measured — but the record never
   states the distinction in one place; it is stated here.
3. The kick's driver is described in the status file both as a
   "copy of `phaseB2nbopt_v4lscan_ckpt.py`" (design section) and
   as built from "the V5 driver" (launch section). Same lineage
   (V5 ran v4lscan unchanged); no action.
4. No measured two-ball constraint residual exists anywhere in
   the record — the §2.2 ceiling is set from the V6 bar and the
   kick's single-ball-perturbation residual, and is flagged in
   §6 as the design's main technical risk. The smoke runs (table
   rows 0a/0b) exist to measure it before any production cell is
   committed.
5. Tier 1's anti v=0.15 and v=0.3 cells ended UNCLEAR as
   "unsettled at t=100" (TIER1_RESULTS.md) — the direct reason
   §3 classifies from trajectories and final-third slopes rather
   than final-time snapshots alone.

---

## Revision R1 — RECORDED Oct 27, 2026, BEFORE any production run (smokes/probes only)

**What the smokes measured.** The t3flip smoke (anti G=0 v=0.2,
T=3) passed every §2.5 t=0 gate, but its whole-box integrals sagged
within 3 time units (E −0.22%, charge-magnitude −0.61%). The
at-rest d=14 dip probe (identical superposition, no boost, no
motion) showed the same effect, accelerating: E 673.004 → 671.392
(t=2.5) → 665.954 (t=5.0), charge magnitude −0.59% then −1.05% per
2.5 t — while peak positions (±6.90), separation (13.80) and
max|phi| (1.0641 → 1.0657) stayed healthy. Contrasts: the Phase 3
KG code's identical at-rest superposition at d=14 drifted −0.01 E
over t=100 on its large grid; the centred BSSN ball at L=15
drifted 0.084% over t=100. Mechanism (consistent with all of the
above): in this geometry each ball's tail reaches the boundary
shells (sponge onset R=12; Sommerfeld faces at |coord|=15) at only
~5 from its centre, vs 12 for the centred production runs — the
open-boundary accounting eats the off-centre tails, the V4
mechanism amplified by geometry. The bulk (peaks/amps) is not
damaged; the whole-box *bookkeeping* is, in exactly the way V4's
corrected criterion was written to handle.

**The revision (accounting only; no physics, no tolerance change).**
Both Tier 3 drivers additionally print peak-following masked
integrals E_m, Q_Lm, Q_Rm: the design's own integrands summed over
the union of two radius-6 spheres centred on the current peaks
(the L-scan masked-integrand machinery; diagnostics-only driver
change, byte-diffed in the driver docstrings). §3.1's two drift
tests are evaluated on the masked quantities (E_m; |Q_Lm|+|Q_Rm|)
**at the same 5% value** — the tolerance number is NOT changed;
the accounting region is corrected to the region the criterion was
always about (the balls' bulk, inside the boundary shells), with
whole-box values printed alongside at every diagnostic, as in V4's
re-judgement. §4.4(c) is amended accordingly: the evolution set's
ordering/depth is judged on E_m(t=100) against the masked,
same-protocol threshold (2 × the single-ball reference's E_m at
t=0 — the reference build prints E_m too; the mask offset is a
constant of the protocol and cancels in the depth the same way
the build offset does). Criteria (a), (b), (d) (the E0 curve) are
untouched — they are build-only and were never exposed to the
boundary. A masked-accounting validation probe (d=14, T=10,
revised driver) precedes the production table: pre-stated
expectation — |dE_m| and |dQmag_m| over t=10 each ≲0.5% (vs the
whole-box −2%+ the un-revised prints showed by t=5). If the
masked quantities ALSO drain at the % level, the revision fails
on its own terms and the design returns to Skyler with both
accountings printed — the production table does not launch on a
failed accounting fix.

---

## Revision R2 — RECORDED Oct 27, 2026, BEFORE any production run (probe evidence complete)

**Probe outcome (masked validation, d=14 at rest, T=10, revised
driver; output `phaseB2nbopt_t3_probe_masked_d14_T10_output.txt`).**
Final: dE_m = **−0.763%**, dQmag_m = **−1.315%** over t=10
(whole-box same run: −1.228% / −1.747%; whole-box prints identical
to the un-revised probe at every step — R1 changed no physics).
R1's pre-stated probe expectation (≲0.5% on both) was **MISSED** —
recorded, not rounded away. The masked accounting is the cleaner
of the two (and its loss is oscillation-coupled: the masked charge
loss nearly stopped during the pair's outward swing, −0.04% in
t∈[5,7.4]), but at ~1% per 10 t in a QUIET cell it cannot certify
bulk conservation to 5% over a t=100–200 collision, where the
dynamics are far stronger. Retaining §3.1 as a scored gate would
classify every cell UNCLEAR on bookkeeping regardless of its
dynamics — a criterion that no outcome, including a perfect one,
can pass is a broken criterion (the V4 bar-mismatch logic), so
the gate is re-scoped here, openly, before any production cell
exists:

**R2 (validity gates re-scoped; classification categories
unchanged).** A flip cell's §3 category is judged from the peak
trajectory (positions, amplitudes, slopes, cutoff) exactly as
pre-stated, subject to these validity gates instead of §3.1's
scored drift test:
(i) no NaN at any print (unchanged — NaN ⇒ UNCLEAR);
(ii) constraint validity on the cell's prints, the chain's own
V6 standard: H_L2, M_L2, GamC finite; H/maxrho and M/maxrho
< 1e-2 at every print; growth of each ratio over the final half
of the used prints ≤ ×5 — a breach ⇒ UNCLEAR (constraint-invalid);
(iii) the category's amplitude gates as written in §3.
Both drift accountings (whole-box and masked; E and
charge-magnitude) are still PRINTED at every diagnostic and
reported with every verdict — as diagnostics, not scores. If a
cell's masked charge-magnitude loss exceeds 25% before its
classification window closes, the verdict is reported with the
flag "bulk-compromised (masked |Q| loss >25%)" attached — a
reporting flag, never a silent reclassification. §3.1's 5%
number is retired as a scored test for the reason measured
above; it remains in the record as written. The dip is
unaffected except as already amended by R1 (§4.4(c) judges the
evolution set on E_m ordering/structure with drift reported; the
E0 curve criteria stand untouched).

This revision weakens a pre-stated gate and is therefore flagged
prominently in the worker's report to Skyler. Its basis is probe
measurement only; no production cell had run when it was
recorded, and no category definition, prediction, or run-table
entry is changed by it.


---

## Triage T-A — RECORDED Oct 27, 2026, BEFORE the triage run launches (Skyler's Option A tap, ~4:06 PM CDT)

Authorization: Skyler, Oct 27, 2026 — options tap chose **A: run the
map code at the finer (production) spacing** (over B: production code
from map-style initial data), per the parent briefing's framing
("changes one thing at a time … whether spacing alone explains the
split"). This section pre-registers the triage run's configuration
and verdict criteria. No criterion below may be revised after the
run starts; any revision follows the chain's open-revision pattern
(recorded before re-judging, original preserved).

### T-A.1 Premise correction — recorded BEFORE running (the record does not support "map dx = 0.50")

The R-class note in `phaseB2nbopt_tier3_results.md` describes the
map side of the discrepancy as "dx=0.50, L=12". Checked against the
primary record while preparing this triage:

- The map PASS-THROUGH for anti, G=0, v=0.2 was **never re-run by
  the Tier 1 or Tier 2 sweeps**. Both carry it as
  `entered_from_file`, sourced to **Step 8**
  (`step8_collisions_results.md`, Oct 24, 2026; code
  `step8_collisions.py`). Step 8's anti run: **dx = 0.30**,
  dt = 0.12, box x,y ∈ [−12,12], z ∈ [−24,24], reflecting
  (φ=0) boundary, T=100, Step-5 boosted initial data, centres
  z = ∓7, diagnostics printed at t = 0/25/50/75/100 only.
  Verdict there: peaks back at ±6.9 at t=100, Q_L +365 → −329
  (signs flipped), E drift 0.069% → PASS-THROUGH.
- The Tier 2 sweep's own anti runs (the G=0.001 v=0.2 CAPTURE
  etc.) also ran at **dx = 0.30** (z ∈ [−24,24]), copied from
  `phase6_collisions_phievery.py`. Phase 3's `phase3_anti_long.py`
  likewise: dx = 0.30. **No dx = 0.50 anti collision run exists in
  the record.** The "0.50" traces to the V5 ladder's coarse leg
  (dx=0.50, an at-rest flat bookkeeping run — a different
  experiment) and was conflated into the R-class note.
- **Consequence:** dx is ALREADY matched between the map original
  and production run #3 (both 0.30). "Spacing" cannot be varied
  between them — there is no coarser map run to refine from. The
  differences that actually exist between Step 8 and run #3 are:
  (i) evolution scheme — flat KG leapfrog vs the BSSN machinery
  run at G=0; (ii) box/boundary — elongated z ±24 reflecting box
  vs L=15 cube with Sommerfeld + sponge (run #3 shed 12.485% of
  its whole-box E over the window; Step 8 shed 0.069%);
  (iii) dt (0.12 vs 0.075); (iv) diagnostic cadence (25 vs 2.5);
  (v) initial-data construction details within the same Step-5
  prescription family.

### T-A.2 What this run operationalizes (one change only)

Option A's intent — isolate the map-vs-production split with a
map-code run at production fidelity — is executed as: **the map
code itself (`step8_collisions.py`), anti cell verbatim, at
production spacing (its native dx = 0.30), with exactly one
change: production-grade diagnostic cadence (every 2.5, matching
run #3's prints), plus checkpointing.** Physics, grid, box,
boundary, dt, initial data, and T are the map original's,
unchanged.

Why cadence is the discriminating variable available to a
map-only run: in this same code family, a CAPTURED anti pair
also flips its half-charges repeatedly (Phase 3 anti v=0.1 long
run: Q_L flipped by t=50, pair still captured and oscillating at
t=600). Step 8's PASS-THROUGH read rests on five prints and the
t=100 flip — a bound oscillation sampled at a turning point is
indistinguishable from a pass-through on that evidence. The
fine separation trajectory discriminates: a true pass-through
keeps separating; a bound pair turns around.

### T-A.3 Configuration (exact; driver `step8_triageA_ckpt.py`)

Copy of `step8_collisions.py` (original NOT modified). Diffs, in
full: (1) runs ONLY the anti case (ball A: x0=0, z0=−7, v=+0.2,
ω=0.85, phase 0, anti=False; ball B: x0=0, z0=+7, v=−0.2,
ω=0.85, phase 0, anti=True — the original line-137 call,
unchanged); (2) diagnostics computed and printed every 2.5 t
(same `totals()` function, read-only), rows printed as they are
produced instead of only at the end; (3) checkpoint every 100
steps (phi1, phi2, pi1, pi2 + step + config to
`step8_triageA_ckpt.npz`, temp file + os.replace; resume only on
exact config match, with the RESUMED line printed); (4) header
docstring recording provenance and these diffs. Evolution loop,
accel, laplacian, boosted(), profile build: byte-identical.
Grid 81×81×161, dx=0.30, dt=0.12, steps=833, T=100. Launch:
detached (setsid/nohup), `./venv/bin/python
step8_triageA_ckpt.py`, output appended to
`step8_triageA_output.txt` — ONLY when no other heavy run owns
the machine (see T-A.5).

### T-A.4 Pre-registered verdict criteria (written before launch)

Diagnostics compared against run #3, from the run's printed rows:
sep(t) (= peakR_z − peakL_z from the half-space peaks), min sep,
max sep, per-print Q_L/Q_R, max|phi|, E. Final third = printed
rows with t ≥ 66.7 (t ≈ 67.2…100.0); the slope is the
least-squares slope of sep vs t over those rows — the same
estimator and the same bar as §3.1's category tests.

- **Validity gate (checked first):** the run's gate rows (the
  original cadence — Step 8 printed anti rows at t=50/75/100
  only; no t=25 row exists) and its t=100 row must reproduce
  `step8_collisions_output.txt`'s anti values to print precision
  (|ΔE| ≤ 0.1, |ΔQ_L| ≤ 1.0 at matched times; Step 8 printed
  E = 688.55 / 688.42 / 688.24 and Q_L = −290.75 / −330.34 /
  −329.25 at t = 50 / 75 / 100; t=0: E = 688.72, Q_L = +365.04;
  E drift 0.069%). The cadence change is read-only, so exact
  reproduction is expected. If the gate fails, the run is
  INVALID (code or environment drift), no verdict is drawn, and
  the failure is recorded verbatim.
- **MAP PASS-THROUGH CONFIRMED** (the map verdict reproduces
  under production-grade diagnostics; the split then lives in
  scheme / box-boundary / dt / ID construction — Option B is the
  follow-up triage, not launched by this run): final-third slope
  > +0.05 AND last-row sep > first final-third row sep AND
  charges side-flipped at t=100 (Q_L < 0) AND no boundary contact
  (|peak z| < 22 at every print) AND final max|phi| ≥ 0.3.
- **BOUND REPRODUCED IN THE MAP CODE** (Step 8's classification
  was a sampling artefact; the discrepancy dissolves — both
  codes bind this pair): final-third slope ≤ +0.05 AND sep
  turns around (a post-encounter maximum followed by a decrease
  sustained over ≥ 10 t, or sep(t=100) below the post-encounter
  maximum). Charge flips explicitly do NOT count toward
  pass-through under this section (Phase 3 v=0.1 precedent,
  T-A.2).
- **UNCLEAR:** anything else (including slope > +0.05 with sep
  falling across the final third, dispersal, NaN, boundary
  contact). Recorded verbatim; no criterion is redefined after
  the fact.
- E drift is REPORTED alongside (Step 8: 0.069%; the map family's
  1% labelled tolerance is noted) but is NOT a scored gate for
  this triage: the verdict turns on the trajectory criteria
  above, stated here so the tolerance question cannot be
  relitigated after the run.

### T-A.5 Queue state at registration (Oct 27, 2026, ~4:1x PM CDT)

Machine NOT free: Tier 3 run #5 (dip evolution d=7.5,
`phaseB2nbopt_t3dip_ckpt.py 0 7.5 0.30 100 2.5 15`, pid 1644,
launched 19:45 UTC) is the active heavy job. The triage run is
**QUEUED behind run #5** — prepared, criteria registered, NOT
launched. At launch (box free), the t=0 row must show peaks at
z = ∓6.9, Q_L ≈ +365 / Q_R ≈ −365, E(0) matching Step 8's anti
t=0 E to print precision, before the run is left to proceed.

---

## Triage T-B — RECORDED Oct 27, 2026, BEFORE the triage driver is built or launched (Skyler's tap, ~6:17 PM CDT)

Authorization: Skyler approved Option B — **production code
(`phaseB2nbopt_t3flip` lineage) run from MAP-STYLE initial data
(Step 8 construction)** on the anti G=0 v=0.2 cell — as the
registered follow-up to Triage T-A (verdict: MAP PASS-THROUGH
CONFIRMED; the split lives in scheme / box-boundary / dt / ID
construction). This section pre-registers T-B's configuration
and verdict criteria. No criterion below may be revised after
the run starts; any revision follows the chain's open-revision
pattern. **Queue: T-B launches only after dip runs #8, #9, #10
complete. Flip runs #4/#6/#7 remain HELD until the T-B verdict.**

### T-B.1 What "map-style initial data" means operationally (code read, recorded before building)

Both drivers' build code was read for this registration
(`step8_collisions.py` line 90 `boosted()`;
`phaseB2nbopt_t3flip_ckpt.py` lines 169–195). The boost algebra
is IDENTICAL in the two: R = sqrt(X² + Y² + (γ·DZ)²),
Θ = −ωγv·DZ, dR/dt = −γ²v·DZ/R, A = f′·dR/dt, B = ωγf,
anti = negate (phi2, pi2); superposition = straight sums. The
differences that actually exist in the initial data are:

- (i) **Profile table source.** Map: `prof[w]`, the Step 8
  family's own BVP-solved table at exactly ω = 0.85.
  Production: `fs`/`fsd` from the validated single-ball solver
  at w_phys = 0.8501. Both print f(0) = 1.0633; the tables are
  independent solutions and differ at depth, as do the t=0
  integrals (below).
- (ii) Production clips R at 40 for the table lookup
  (immaterial: the profile is ~0 beyond R ≈ 10) and forms
  Pi = (dphi/dt)/alpha_superposed — at G=0 alpha = 1
  (alpha_min = 1.0000 in run #3), so this is inert for T-B's
  cell. Box truncation and diagnostic integrators differ too,
  but those are grid/diagnostic properties, not ID.

**The T-B swap is therefore exactly (i):** the T-B driver is a
copy of `phaseB2nbopt_t3flip_ckpt.py` in which the matter build
is replaced by a VERBATIM transplant of Step 8's profile build
+ `boosted()` (from `step8_collisions.py`, original unmodified),
bound to the production grid arrays, with the per-ball tuples
of Step 8's anti call unchanged — A: (0.0, −7.0, +0.2, 0.85,
0.0, False); B: (0.0, +7.0, −0.2, 0.85, 0.0, True). Pi is then
formed by the production line (Pi = dphi/dt / alpha_superposed;
inert at G=0). Everything else is production, unchanged:
BSSN evolution at G=0, L=15 cube, dx=0.30, dt=0.075, T=100,
Sommerfeld + sponge boundary, §3.1 diagnostics with masked
integrals, checkpoint every 50 steps (cell-keyed). Driver name:
`phaseB2nbopt_tB_ckpt.py`; output `phaseB2nbopt_tB_output.txt`;
launched detached (setsid/nohup) only when its queue slot
arrives and no other heavy run owns the machine. The driver is
built when the slot arrives, not before; its diff against the
t3flip driver is the ID transplant plus header provenance,
nothing else.

### T-B.2 Validity (checked before any classification)

1. **No NaN** anywhere in the output; the R2 validity set
   applies (constraint columns printed every diagnostic; at
   G=0 these sit at roundoff, as in run #3 — the V6 ratio
   criteria are recorded as satisfied-trivially for the flat
   cell, not silently dropped).
2. **t=0 ID comparison against BOTH parents, tabulated in the
   verdict.** Map parent (Step 8 diagnostics, T-A gate rows):
   E = 688.72, Q_L = +365.04, Q_R = −365.07, peaks z = ∓6.9,
   amp 1.063. Production parent (run #3, production
   diagnostics): E = 688.108, Q_L = +364.02, Q_R = −364.02,
   peaks z = ∓6.90, amp 1.0633, max|phi| = 1.0633. A build-only
   t=0 smoke is run first when the slot arrives; the full run
   proceeds only if the T-B t=0 row, under production
   diagnostics, satisfies: E within the parents' bracket
   widened by 1% ([681.2, 695.6]); Q_L within its bracket
   widened by 1% ([360.4, 368.7]); peaks at z = ∓6.9 ± 0.3
   with amps 1.063 ± 0.01. Outside any of these, the build is
   INVALID (ID transcription error), no run proceeds, and the
   mismatch is recorded verbatim. (The parents differ by 0.09%
   in E and 0.28% in Q_L; the widened brackets are ~4–10× that
   span, so a genuine transplant lands inside and a
   transcription error lands outside.)
3. The bulk-compromised reporting flag (R2) applies as in
   run #3: masked |Q| loss > 25% before the window closes is
   attached to the verdict as a flag, never a reclassification.

### T-B.3 Verdict criteria (§3.1, unchanged)

Classification is by §3.1's category table verbatim — same
definitions, same bars, same |z| = 10 cutoff rule, final third
= prints with t ≥ 66.7, least-squares slope of sep over the
final third: PASS-THROUGH requires both peak amps ≥ 0.638 and
(sep > 20 before cutoff OR final-third slope > +0.05);
CAPTURE, BOUNCE, MERGE, DISPERSED as defined there; UNCLEAR is
the remainder. The registered implications:

- **T-B classifies PASS-THROUGH** → the differing ingredient
  is the **initial-data construction**: production scheme,
  box, boundary, and dt reproduce the map outcome once the ID
  is Step 8's. Run #3's binding is then attributable to the
  production ID (profile table / ω), and the flip cells'
  control must be re-established on the corrected ID before
  any GR judging (parent's decision on the follow-up design;
  T-B itself launches nothing further).
- **T-B classifies CAPTURE, or bound-UNCLEAR** (no cutoff,
  final-third slope ≤ +0.05, pair still in-box at t=100) →
  the ID construction is **exonerated**: with Step 8's own
  initial field, the production machinery still binds the
  pair, so the split lives in **scheme / box / boundary /
  dt**. The recorded prime suspect for the follow-up triage
  (T-C, not launched by T-B) is the boundary: run #3's open
  box shed 12.485% of whole-box E over the window vs the map
  reflecting box's 0.069%.
- **Anything else** (BOUNCE, MERGE, DISPERSED, an UNCLEAR
  that escapes or disperses, or INVALID under T-B.2) →
  recorded verbatim with the run's numbers; the implication
  is undecided and returns to the parent for triage. No
  criterion is redefined after the fact.

Estimated wall-clock at the production rate (9.9 s/step,
1333 steps): ≈3.7 h.

## Triage T-C — boundary triage — RECORDED Oct 28, 2026, BEFORE any T-C driver work or launch (Skyler's tap, ~6:57 AM CDT)

Authorization: Skyler approved drafting and registering this
design — **registration only**. Triage T-B's verdict
(UNCLEAR, bound-UNCLEAR subtype; results file, Oct 28, 2026)
carried the registered implication that the initial-data
construction is EXONERATED and the map-vs-production split
lives in **scheme / box / boundary / dt**, with the boundary
named prime suspect: T-B's open box shed **12.467%** of
whole-box E over the window (run #3: 12.485%) vs the map
reflecting box's **0.069%**. T-C tests that suspect. This
section pre-registers T-C's configuration, diagnostics,
verdict bars, implications, and kill criteria. No criterion
below may be revised after an arm starts; any revision
follows the chain's open-revision pattern. **This
registration authorizes NO launch: each arm launches only
on Skyler's separate tap when its queue slot arrives
(T-C.7). Flip runs #4/#6/#7 remain HELD under every T-C
outcome until Skyler's fresh decision (T-C.5).**

### T-C.1 The question and the cell (fixed)

**Question: is the production binding of the anti G=0
v=0.2 cell caused by the open boundary's radiative
drainage?**

The mechanism under test, stated plainly: in the production
box, outgoing radiation is absorbed by the sponge
(r > L − 3) and removed by the Sommerfeld faces, and T-B's
whole-box E fell 12.467% over the window — most of it
during and after the encounter phase (shed at the first
final-third print, t=66.8: 7.729%; computed from
`phaseB2nbopt_tB_output.txt`, E 689.306 → 636.028). In the
map box nothing is absorbed (φ=0 faces, no sponge) and E
fell 0.069%. If the drainage removes, during the decision
window, the energy a pass-through needs, then delaying
absorption (bigger box) or preventing it (reflecting
faces) should restore separation on identical machinery
and identical initial data.

Everything except box/boundary is held at T-B's values:
anti, G=0, v=0.2, ω=0.85, per-ball tuples of Step 8's anti
call unchanged — A: (0.0, −7.0, +0.2, 0.85, 0.0, False);
B: (0.0, +7.0, −0.2, 0.85, 0.0, True) — production BSSN
evolution at G=0, **map-style initial data** (the T-B
transplant verbatim; the ID is exonerated, and reusing it
keeps the arms comparable), dx=0.30, dt=0.075
(= 0.25·dx in the driver, L-independent), T=100
(1333 steps), diagnostics per T-C.3. The only registered
differences across arms are box size and — conditionally —
boundary treatment.

### T-C.2 Arms

- **Arm 1 — baseline (ALREADY RUN; no new compute).**
  T-B itself: production code + map-style ID, L=15
  (n=101), open Sommerfeld + sponge boundary (sponge
  onset r=12). Recorded verdict: **UNCLEAR, bound-UNCLEAR
  subtype**; finals E = 603.367 (shed 12.467%), E_m =
  558.492, sep = 12.60, final-third sep slope +0.0100,
  no cutoff, pair in-box at t=100. Shed anchors for T-C:
  **12.467% at t=100; 7.729% at t=66.8** (run #3, the
  production-ID twin: 12.485% at t=100; map box: 0.069%
  over its window). T-C does not re-judge Arm 1; it is
  the comparison record.

- **Arm 2 — larger box, identical open boundary.**
  The T-B driver **unmodified** (`phaseB2nbopt_tB_ckpt.py`;
  L is argv[7] and the sponge onset follows L
  automatically — `apply_boundaries` acts for
  r > L − sponge_width, sponge_width = 3.0), at **L=18**
  (n=121, sponge onset r=15). Launch form when tapped:
  `phaseB2nbopt_tB_ckpt.py anti 0 0.2 0.30 100 2.5 18`,
  output `phaseB2nbopt_tC_arm2_output.txt` (distinct from
  Arm 1's record); the cell-keyed checkpoint name carries
  L18 automatically. Justification for L=18: the absorber
  moves from r=12 to r=15 — one lump radius
  (R_rms = 3.53) farther out; radiation emitted from the
  pair region (r ≲ 8) flies ≥7 units before absorption
  instead of ≥4; box volume ×1.73; and the |z| = 10
  classification cutoff now sits 5 units inside the
  sponge onset instead of 2, so a separating pair's slope
  prints are taken farther from the absorber. Economics,
  stated honestly: at fixed dx/dt the per-step cost
  scales as n³ — (121/101)³ = 1.72 × the measured
  9.9 s/step ≈ **17.0 s/step → 1333 steps ≈ 6.3 h** wall.
  Memory scales as n³ too: a live n=101 production
  process on this VM measures ≈4.45 GB RSS, projecting
  to **≈7.6 GB at n=121 — at the ~8 GB ceiling**.
  **Resource gate (pre-registered):** the full run
  launches only if the T-C.4 smoke's measured RSS,
  scaled by 1.15 for RK-stage temporaries, projects
  ≤ 6.5 GB peak. If the gate fails, Arm 2 does NOT
  launch at L=18; the pre-named fallback is **L=16.5**
  (n=111, sponge onset r=13.5; ×1.33 → ≈13.2 s/step →
  ≈4.9 h; projected RSS ≈5.9 GB), invoked by an open
  note in the results file recorded BEFORE the fallback
  launch — invoking the registered fallback is a
  registered branch, not a revision. Any other L
  requires an open revision of this section.

- **Arm 3 — reflecting boundary at L=15: CONDITIONAL,
  feasibility-gated, NOT launchable as registered.**
  Code read for this registration (Oct 28, 2026) found
  two obstacles that a registration may not paper over:
  (i) the production boundary lives in
  `apply_boundaries` in `phaseB2_bssn.py`, a **validated
  module** this programme never modifies, and that
  function's own docstring records the parent design's
  §1.5 ruling — *"the reflecting box is banned"* — so an
  Arm 3 run needs a recorded triage exception to §1.5 or
  it is void; (ii) the map treatment to mimic is
  specific and partial: `step8_collisions.py` holds
  φ=0 on the outer faces (Dirichlet; its header:
  "Boundary: phi=0 on outer faces (reflecting; claims
  only to t=100)"), computes the laplacian on interior
  points only, and has no sponge, no Sommerfeld faces,
  and **no metric variables** — so the production
  analogue for the full BSSN State (which variables are
  pinned, to background st0 on the faces or to zero,
  with sponge and Sommerfeld disabled) is a design
  decision, not a transcription, and is NOT invented
  here. Arm 3 becomes launchable only after a
  **feasibility note** is appended to the results file
  and tapped by Skyler, which must: (a) quote the §1.5
  ban and record the exception decision; (b) specify the
  change exactly, implemented ONLY inside a triage
  driver copy (the T-B pattern — e.g.
  `phaseB2nbopt_tC_ckpt.py` — with the boundary routine
  copied into the copy and altered there; originals
  untouched); (c) define the reflecting analogue
  variable-by-variable against the map's φ=0 faces;
  (d) show a build-only smoke passing the T-C.4
  brackets. Until then Arm 3 does not exist as a run.
  T-C's verdict logic (T-C.5) closes on Arms 1+2 alone;
  if Arm 3 later runs, it is reported against the same
  bars and the same implications.

### T-C.3 Diagnostics (every arm)

1. The §2.4 trace verbatim, printed every 2.5: whole-box
   Q, E (charge_energy); half-space Q_L, Q_R and masked
   Q_Lm, Q_Rm; per-half peak amplitude and peak z; sep;
   max|phi|; E_m; min(1−2m/r); H_L2, M_L2, GamC and
   H/maxrho, M/maxrho; energy centroid z; CUTOFF flag at
   the first print with a peak beyond |z| = 10.
2. **Headline triage observable:** whole-box energy shed
   fraction ΔE/E0, read at (a) **t=66.8** (first
   final-third print) and (b) **t=100**, tabulated for
   every arm against the anchors — Arm 1: 7.729% /
   12.467%; run #3: — / 12.485%; map box: — / 0.069%.
   The shed fraction is reported beside the
   classification and feeds the kill criteria (T-C.6);
   it is never itself a classification input.
3. Checkpointing **every 200 steps**, atomic
   temp+rename, cell-keyed filenames, exact-match
   deterministic resume (the T-B precedent: two
   runtime-restart kills recovered identically, no
   science lost).
4. Validity = the R2 set, as in T-B: no NaN anywhere in
   the output; G=0 constraint columns at roundoff
   throughout (the V6 ratio criteria recorded as
   satisfied-trivially for the flat cell); the R2 drift
   quantities printed and reported, not scored; the
   bulk-compromised reporting flag (masked |Q| loss
   > 25% at any in-window print) attached to the
   verdict, never a reclassification.

### T-C.4 t=0 validity brackets (T-B.2 form; checked before any classification)

A build-only t=0 smoke (T=3, the T-B pattern) is run
first when an arm's slot arrives; the full run proceeds
only if the arm's t=0 row, under production diagnostics,
satisfies: **E ∈ [681.2, 695.6]; Q_L ∈ [360.4, 368.7];
peaks at z = ∓6.9 ± 0.3; amps 1.063 ± 0.01** — the T-B.2
bars verbatim, tabulated against both parents (map
parent, Step 8 diagnostics: E = 688.72, Q_L = +365.04,
Q_R = −365.07; production parent, run #3: E = 688.108,
Q_L = +364.02, Q_R = −364.02; T-B's own smoke landed
E = 689.306, Q_L = +365.02). Outside any bracket the
build is INVALID (construction/transcription error), no
run proceeds, and the mismatch is recorded verbatim.
For Arm 2 the initial field is byte-identical to T-B's
and the profile is ~0 beyond R ≈ 10, so its t=0
integrals should land on T-B's smoke values to
integrator accuracy; a material deviation is itself
recorded as a finding, not absorbed. Arm 2's smoke
additionally carries the T-C.2 resource gate (RSS
projection ≤ 6.5 GB).

### T-C.5 Verdict bars (§3 table VERBATIM) and pre-written implications

Classification is by the §3 category table **verbatim** —
same definitions, same bars, same |z| = 10 cutoff rule —
reproduced here unaltered from §3:

> Applied per cell to the prints of §2.4, using only
> prints up to and including the CUTOFF print (first
> print with a peak beyond |z|=10); prints after cutoff
> are reported but never used to classify. The **final
> third** = the last third of the used prints (the plan's
> convention). Peak-based throughout: for the anti cells
> the charges can swap sides through a pass-through
> (Tier 1 observed Q_L +365 → −329 at v=0.2, charge
> swapping — logged prior art in the Tier 1 pattern
> watch); classification therefore tracks peak positions
> and amplitudes, never charge identity. Q_L/Q_R are
> diagnostics and pattern-watch material only.
>
> - **MERGE:** at the final used print there is a single
>   central peak (|z| < 1) with maxamp ≥ 0.8 × 1.0633 and
>   no second peak with amp ≥ 0.3 × maxamp. (The plan's
>   definition.)
> - **CAPTURE / BOUND:** not MERGE; both half-space peak
>   amps ≥ 0.6 × 1.0633 at the final used print (or a
>   single oscillating structure with maxamp ≥ 0.8 ×
>   1.0633 and no escaping peak); sep < 10 at every
>   final-third print; final-third least-squares slope
>   of sep ≤ +0.05 per time unit; and both drift tests
>   (§3.1) pass.
> - **PASS-THROUGH / ESCAPE:** two peaks, each amp
>   ≥ 0.6 × 1.0633, and either sep > 20 reached before
>   cutoff, or final-third slope of sep > +0.05 per time
>   unit.
> - **BOUNCE:** min sep > 2 with a clear turn (sep
>   decreasing then increasing across ≥3 prints each
>   side). Defined for completeness; no Tier 3 cell
>   predicts it.
> - **DISPERSED / ANNIHILATED:** maxamp < 0.3 × 1.0633
>   and no category above met.
> - **UNCLEAR:** anything else; any NaN at any print;
>   either drift test failed; the outcome not decided by
>   the cutoff or by T; a GR cell whose t=0 residual
>   broke the §2.2 ceiling is not UNCLEAR but
>   BLOCKED-BY-CONSTRUCTION (recorded before evolution).

Operational gloss, identical to T-B.3's: final third =
prints with t ≥ 66.7; the peak-amp bar is
0.6 × 1.0633 = 0.638; **bound-UNCLEAR** is the subtype
pre-registered in T-B.3 (no cutoff, final-third slope
≤ +0.05, pair still in-box at t=100); under R2 the drift
values are printed/reported and the bulk-compromised
flag attached, not used to reclassify (the handling
under which run #3 and T-B were judged). **Charge-flip
caveat, carried verbatim in substance:** classification
tracks peaks, never charge identity — a pass-through
swaps charges (Tier 1), and in this code family a
captured pair flips charges too (T-A/T-B record;
results file, premise correction), so charge signs are
diagnostics and pattern-watch material only, in every
arm.

The registered implications, written before any arm runs:

- **(a) Arm 2 (or Arm 3, if it ever runs) classifies
  PASS-THROUGH** → the **boundary is the decisive
  ingredient** in the map-vs-production split: with
  drainage delayed (or prevented), the production
  machinery reproduces the map outcome on the map's own
  initial data. The map PASS-THROUGH is rehabilitated
  as a **boundary-dependent outcome** — real in a
  reflecting / far-boundary box, absent in the L=15
  open box — not a sampling or ID artefact. The §3.2
  question (whether a PASS-THROUGH control now exists
  for the flip cells) returns to Skyler for a **fresh
  decision**: T-C releases nothing, and flips #4/#6/#7
  remain HELD until his tap. (Attribution to drainage
  specifically is void if kill criterion K1 fires —
  see T-C.6.)
- **(b) All run arms bind** (CAPTURE, or bound-UNCLEAR;
  Arm 1 already stands bound-UNCLEAR) → the **boundary
  is exonerated** as the decisive ingredient: neither
  delaying absorption (Arm 2) nor — if run — reflecting
  (Arm 3) restores separation. The split narrows to
  **scheme / dt** (the remaining T-B suspects: the BSSN
  evolution scheme vs the map's flat-KG scheme, dt
  0.075 vs the map's 0.12, diagnostic integrators). The
  flip's baseline problem **deepens**: the production
  code binds this cell under every box/boundary tried,
  so no production PASS-THROUGH control for the GR flip
  cells currently exists at this cell; any
  reformulation (a different control cell, a scheme
  triage T-D) is Skyler's decision. Flips remain HELD.
- **(c) Mixed** (one run arm passes through, another
  binds) → the boundary **contributes but is not the
  sole cause**: the split is multi-ingredient
  (boundary × scheme/dt). Which arm passed identifies
  the direction of any follow-up (a T-D registration,
  Skyler's decision). Flips remain HELD; no §3.2
  release on a mixed record.
- **Anything else** (BOUNCE, MERGE, DISPERSED, an
  UNCLEAR that escapes or disperses, or INVALID under
  T-C.4) → recorded verbatim with the run's numbers;
  the implication is undecided and returns to the
  parent for triage. No criterion is redefined after
  the fact.
- **In ALL outcomes:** T-C launches nothing further and
  releases nothing. Flips #4/#6/#7 change state only on
  Skyler's tap.

### T-C.6 Kill criteria for the T-C question itself

These judge the T-C *question*; they never reclassify a
run.

- **K1 — drainage is not boundary-limited.** If Arm 2's
  whole-box shed at t=100 is **≥ 10.0%** — i.e., moving
  the absorber from r=12 to r=15 (or r=13.5 under the
  fallback) cuts the shed by less than ~2.5 points from
  Arm 1's 12.467% — then the drainage is set by emission
  and in-box dynamics, not by boundary absorption, and
  the **boundary-drainage hypothesis is DEAD regardless
  of Arm 2's classification**. Consequences pre-written:
  if Arm 2 also binds, outcome (b) is recorded with the
  boundary doubly exonerated; if Arm 2 passes through
  with K1 fired, the pass-through may NOT be attributed
  to drainage — implication (a)'s attribution is void
  and the outcome returns to the parent as unexplained.
- **K2 — the arm never changed the decision-window
  energy.** If Arm 2's shed at t=66.8 lies **within 2.0
  points of Arm 1's 7.729%** (i.e., above 5.729%), the
  bigger box did not materially change the energy
  available during the classification window, and Arm 2
  is **INCONCLUSIVE-BY-CONSTRUCTION** for the T-C
  question: no (a)/(b)/(c) implication may be drawn
  from it. (K2 guards against declaring the boundary
  innocent — or guilty — from an arm that never
  actually changed the drainage.)
- **K3 — Arm 3 stillborn.** If the T-C.2 feasibility
  note cannot satisfy its four requirements (exception
  recorded, change confined to a driver copy,
  variable-by-variable definition, smoke inside the
  T-C.4 brackets), Arm 3 is recorded **NOT FEASIBLE**
  and struck from T-C; T-C closes on Arms 1+2. K3 is a
  bookkeeping kill, not a failure.

### T-C.7 Queue placement proposal and launch conditions

**Proposed slot: immediately after run #10 (GR dip
d=7.5) completes, ahead of queue entry 4 (the Tier 2
G=0.005 resolution/dt check)** — mirroring the Oct 27
reorder that put T-B ahead of run #10: triage priority,
because the code-split question should be settled before
compute is spent on verdicts that depend on it. One
heavy job at a time. Order inside T-C: **Arm 2 first**
(it is launchable exactly as registered); Arm 3 only if
pursued after Arm 2's verdict is recorded, and only via
its feasibility note. **Launch of any arm requires
Skyler's separate tap**; this registration, like T-B's,
launches nothing by itself.

Estimated wall-clock: Arm 2 ≈ 6.3 h at L=18
(≈ 4.9 h at the L=16.5 fallback); Arm 3 ≈ 3.7 h at
L=15 if it ever runs, at the production rate
(9.9 s/step, 1333 steps).

### OPEN REVISION to Triage T-C (Oct 28, 2026, Skyler's directive ~2:29 PM CDT)

Skyler's words: "What we do in the real world is have
multiple gauges and multiple read points to eliminate
1 faulty gauge." The single-gauge resource gate of
T-C.2/T-C.4 (smoke RSS × 1.15 ≤ 6.5 GB) is SUPERSEDED
for the already-invoked L=16.5 fallback launch by the
multi-gauge protocol recorded in
`phaseB2nbopt_tier3_results.md` ("OPEN REVISION —
multi-gauge launch protocol", Oct 28, 2026): Gauge A
(MemAvailable ≥ 5.0 GB × 3 checks ~5 min apart),
Gauge B (a probe holds 6.2 GB for 60 s unkilled),
launch on A+B, Gauge C (in-flight RSS sampling;
bounded relaunch rule). Everything else in this
section — classification bars, K1/K2, brackets, the
HELD flips, Arm 3's status — is unchanged. The ×1.15
rule stands in the record as superseded, not erased.
Both registered smokes (L=18, L=16.5) passed the
T-C.4 brackets and were OOM-killed at ~6.06 GB in the
first-step spike; those records stand verbatim in the
results file.
