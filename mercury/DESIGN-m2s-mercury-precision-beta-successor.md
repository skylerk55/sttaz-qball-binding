# DESIGN — M-2S: Mercury-line precision β (successor registration — floor-priced convergence rung)

**Programme:** STTAZ archive line (Paper 8 claim), Mercury line —
successor to M-2 (`DESIGN-m2-mercury-precision-beta.md`).
**Status: DESIGN WRITTEN Nov 1, 2026**, as a design-integrity
successor after M-2's phase-3 run (Codespaces lane, repo
skylerk55/Sttaz commit 7579b43) returned **UNCLEAR (CONVERGENCE
NOT ESTABLISHED)**. **Register only — not launched by this
design, and no part of it has been run.** Venue: Codespaces /
local desk lane (minutes-class, light — no Kaggle slot, no
home-VM heavy slot); Mercury-line position: **LAST** (behind
MERC, M-2, and M-3, all of which have run).

## 1. What happened to M-2, stated exactly

M-2 ran Nov 1, 2026 under its frozen design. Its §4 convergence
rung — Mercury and Mars additionally at dt/4, requiring
|rate(dt/2) − rate(dt/4)| ≤ |rate(dt) − rate(dt/2)| — **failed
on Mars at β = 3**: rate(dt) = 1.350941, rate(dt/2) = 1.350942,
rate(dt/4) = 1.350941 ″/cy. At the run's printed precision both
step differences are 0.000001, but the registered full-precision
inequality evaluates False — the dt/2→dt/4 step slightly exceeds
the dt→dt/2 step. The §5 joint fit therefore never ran, and **no
joint β̂ exists from M-2**. The verdict **UNCLEAR (CONVERGENCE
NOT ESTABLISHED) stands exactly as registered and is never
re-judged** — not by this design, not by any M-2S result.

Everything else in M-2 passed: linearity on all four planets;
the Mercury convergence rung; the window check (σ_win,Mercury =
0.000001 vs σ_lit = 0.10, not window-dominated); the C1 Newton
control; every energy drift ≤ 2.2×10⁻¹³ against the 10⁻⁸
tolerance; the window re-read W0 cross-check 0.000e+00 on all
four planets. The build gate was not reached (the convergence
stop precedes it in §4's order), so no build-gate result is
claimed for M-2. M-2's printed per-planet lit/k ratios —
Mercury 2.99978, Venus 2.99827, Earth 3.00087, Mars 2.99791 —
are descriptive arithmetic on its pricing numbers, **not** the
§5 fit, and this design treats them as such (§7, item 5).

**Diagnosis (descriptive, and the occasion for this successor —
it decides nothing by itself).** Both failing Mars step
differences are < 2×10⁻⁶ ″/cy, against Mars σ_lit = 0.05 — four
orders of magnitude below the smallest uncertainty that enters
the fit. A fixed-step RK4 ladder's step differences shrink like
dt⁴ only while truncation error dominates them. Once truncation
falls below the readout chain's own jitter (perihelion-passage
interpolation, LRL-angle evaluation, double-precision
accumulation over ~10⁶ steps), successive differences stop
shrinking and their ordering becomes chance. M-2's rung demanded
monotone decrease all the way down with no floor term, so at the
floor it fails on a coin flip — it cannot distinguish "not
converged" from "converged to within a noise floor far below
every σ in the fit." M-2's design stated no floor exception, so
its verdict is correct under its own registration. The defect is
in the rung's formulation, and repairing that formulation —
prospectively, in a new registration, with the floor priced
before any judged rate exists — is the whole of M-2S.

## 2. Purpose, and what this study is not

**Sole purpose:** produce the joint four-planet β̂ ± σ_β with
honestly priced uncertainty that M-2 was built to produce — the
orbital-sector number, of record alongside M-3's split.

**M-2S is not:**

- **Not a re-judgment of M-2.** M-2's UNCLEAR stands. If M-2S
  returns JOINT β ESTABLISHED, the record reads: M-2 UNCLEAR
  under its rung as registered, AND M-2S's number under a
  differently formulated rung. Both stand, side by side.
- **Not an input to M-3.** M-3 has already run at the frozen
  β = 3 and returned **OUT-OF-SAMPLE FAILS (LIGHT SECTOR) —
  FAMILY SPLIT** (legs A FAIL, B FAIL, C PASS). That verdict
  stands, un-re-judged; nothing M-2S produces feeds, rescues, or
  re-opens it. M-2's §8 freeze trigger is spent history: M-3 ran
  under its UNCLEAR branch, and no M-2S outcome re-opens the
  β = 3 freeze, which is untouched by this study in either
  direction.
- **Not a refit of anything.** There is no freeze β in M-2S —
  the only fitted quantity is §5's joint β̂, computed exactly as
  M-2 §5 registers. The phrase "refit" does not apply to any
  part of this design.

**Fence (inherited from MERC §1/§7 via M-2 §1, verbatim in
force):** this is a classical two-body ODE study of an archive
formula, outside the STTAZ v2 freeze entirely. No result touches
the freeze, P-36, or the closed SPARC/dwarf line.

## 3. Carried-over registration (verbatim incorporation)

Everything in M-2 carries over unchanged except the §4
convergence rung, whose replacement is §5 of this design and
whose supporting pre-pricing is §4.0. Specifically:

- **Prescription:** M-2 §2, identical — RK4, dt = T_orb/20,000,
  24 orbits, perihelion passages by ṙ sign change with the
  driver's interpolation, apsidal angle from the
  Laplace–Runge–Lenz vector, rate = slope over window W0
  (passages 4 onward), converted to ″/century. No 1/r³ or GR
  term anywhere. The driver is `runs/mercury.py`, **never
  modified**; M-2S adds its own runner around it
  (`m2s_runner.py`), and the run record must verify the driver
  byte-untouched in-venue (clean git status/diff for
  `runs/mercury.py`), as M-2's run recorded.
- **Data:** M-2 §3, identical — central values Mercury 42.98,
  Venus 8.62, Earth 3.84, Mars 1.35 ″/cy; adopted σ_lit frozen
  at Mercury 0.10, Venus 4.80, Earth 0.10, Mars 0.05 ″/cy.
- **Estimator:** M-2 §5, identical — σ_i² = σ_lit,i² +
  σ_num,i² + σ_win,i²; WLS β̂, σ_β, χ² (dof 3); per-planet
  pulls, per-planet inversions, leave-one-out table (descriptive
  only) all printed.
- **Verdict grammar:** M-2 §6, identical — JOINT β ESTABLISHED
  (χ² ≤ 7.81 AND σ_β ≤ 0.05, all controls and the build gate
  passing) / FAMILY INCONSISTENT AT PRECISION (χ² > 7.81) /
  NOT PRICED (χ² ≤ 7.81, σ_β > 0.05) / UNCLEAR (named cause) /
  VOID (BUILD DRIFT). Every threshold is M-2's. The UNCLEAR
  cause list gains exactly one entry, FLOOR NOT SEPARABLE,
  belonging to the new rung machinery (§5, §6) — no existing
  cause's condition changes.

## 4. Pricing runs

### 4.0 Pre-pricing — the noise floor (NEW; runs first)

The floor is priced **before any β ≠ 0 integration runs**, from
integrator diagnostics on quantities with known answers. The
runner's execution order is part of this registration: §4.0's
integrations run first, the floor block (ladder rates, F_p, Φ_p,
ρ_N,p, the separability check) is **printed before the first
judged rate appears in the log**, and the log's line order is
the audit trail. A run whose log violates that order is not an
M-2S run and produces no verdict under this registration.

**Instrument: per-planet Newton ladders.** For each rung planet
p ∈ {Mercury, Mars} — the two planets M-2 §4 gives a dt/4 rung,
and no others — run the β = 0 control at dt, dt/2, dt/4 under
the production prescription and the production W0 readout:

  N_p(h) := rate_p(β = 0, dt_factor = h),  h ∈ {1, 1/2, 1/4}.

At β = 0 the dynamics are exactly Newtonian, the LRL vector is
exactly conserved, and the true precession rate is **identically
zero** — a known answer, not a fit. Every nonzero digit in
N_p(h) is therefore estimator-plus-integrator noise on that
orbit's shape, by construction. Floors are per-planet and never
borrowed across planets (MERC §4's own rule: one planet's σ must
not be borrowed for another — Mars's floor is Mars's).

**Floor definition (frozen).**

  F_p := max( |N_p(1)|, |N_p(1/2)|, |N_p(1/4)|,
              |N_p(1) − N_p(1/2)|, |N_p(1/2) − N_p(1/4)| ),
  Φ_p := 5 · F_p.

F_p is the estimator's total zero-signal excursion on that orbit
shape: the max over both its apparent offsets (the |N_p(h)|
terms — a constant readout bias on that geometry would appear
here) and its step jitter (the difference terms). A floor built
from differences alone would miss a constant offset; from values
alone, jitter. Φ_p prices the floor at **5× the worst observed
zero-signal excursion** — the multiple 5 is the programme's
registered "clearly above noise" factor (MERC §4 and M-2 §4:
C1's max(5σ_num, 0.5 ″/cy)).

**Richardson diagnostic (descriptive only; no verdict reads
it).** ρ_N,p := |N_p(1) − N_p(1/2)| / |N_p(1/2) − N_p(1/4)|
when the denominator is nonzero (else printed "undefined —
zero denominator"). ρ_N near 16 would show the control ladder
in RK4's asymptotic regime; ρ_N of order 1 shows the control
ladder itself is floor-dominated — the regime in which the
floor branch of §5 is the operative test. Printed as evidence
about the regime, decided by nothing.

**Energy witness.** The §4.0 ladders are production
integrations and stand under M-2 §4's energy bar like all
others (drift_tol from the Newton control, MERC §4 form:
max(10 × |Newton relative drift at production dt|, 10⁻⁸); any
breach → UNCLEAR (ENERGY FAIL)). The drifts' role here is a
regime witness — in M-2's run all drifts sat ≤ 2.2×10⁻¹³,
five orders inside tolerance, with no dt⁴ pattern (roundoff
regime, not truncation regime). No drift-to-rate conversion is
registered, because none exists in closed form; the floor's
numerical value comes from the Newton ladders alone.

**Separability stop (registered here; evaluated at pricing
time, before any judged rate exists).** Require, for both rung
planets:

  Φ_p ≤ 0.10 · σ_lit,p     (Mercury: Φ ≤ 0.0100; Mars: Φ ≤ 0.0050).

If either fails, the study stops: **UNCLEAR (FLOOR NOT
SEPARABLE)**, no fit is run, no joint number is reported. The
constant 0.10 is structural, not tuned: at Φ_p ≤ 0.1 σ_lit,p,
even if the entire floor were pessimistically added in
quadrature to σ_p, σ_p would move by ≤ 0.5% (√(1 + 0.1²) ≈
1.005) — the floor cannot materially move any §5 output, which
is what licenses using it in a convergence criterion at all.
The two constants pull against each other by construction: the
×5 makes the floor branch harder to reach only via a genuinely
quiet control ladder, and the 0.10 cap makes an honestly noisy
estimator stop the study instead of certifying it.

The Newton Mercury ladder also supplies M-2 §4's C1 and
drift_tol inputs (the same integrations M-2 ran for C1, plus
dt/4); **C1's definition is M-2 §4's verbatim** (|rate| ≤
max(5σ_num,Mercury, 0.5 ″/cy), σ_num from the judged ladder as
M-2 defines it), evaluated in §4.1's stop order.

### 4.1 The rest of M-2 §4 (verbatim)

Slope points (β = 1 and β = 3 at dt and dt/2 per planet), the
linearity check with its UNCLEAR (NONLINEAR) stop, the step
uncertainty **σ_num,i := |rate_i(dt) − rate_i(dt/2)| at β = 3 —
definition unchanged; Φ_p is never added to σ_num, σ_win,
σ_tot, or σ_β anywhere in this study** — the window uncertainty
over W1/W2 with its UNCLEAR (WINDOW-DOMINATED) stop, the C1
control, the energy bar on every production integration, and
the build gate (Mercury-only inversion reproducing MERC's
β̂ = 2.9998 within max(3σ_num,Mercury/k_Mercury, 0.01), else
VOID (BUILD DRIFT)) all stand exactly as M-2 §4 registers them.
The build gate is live in M-2S and can still void the study;
M-2 never reached it and no M-2S shortcut around it exists.

**Stop order:** separability (§4.0) → linearity → convergence
(§5) → window-dominated → C1 → energy → build gate → §5 fit.
This is M-2's §4/runner order with the separability stop at its
head, where its inputs exist.

**Print precision (reporting change, no bar changes).** All §4
quantities — ladder rates, step differences, floor terms — print
at full precision (repr or ≥ 10 significant digits). M-2's rung
failure was invisible at its own 6-decimal print precision (its
results file had to explain a False whose operands printed
equal); a successor whose decisive quantities print rounded
would repeat that defect in the record even with a sound
criterion.

## 5. The convergence rung — new formulation (the only change)

**M-2 §4's rung, verbatim (replaced):** "Convergence rung:
Mercury and Mars additionally at dt/4. Require |rate(dt/2) −
rate(dt/4)| ≤ |rate(dt) − rate(dt/2)|, else UNCLEAR
(CONVERGENCE NOT ESTABLISHED)."

**M-2S rung (frozen).** For each p ∈ {Mercury, Mars}, with
R_p(h) := rate_p(β = 3, dt_factor = h) and

  Δ₁_p := |R_p(1) − R_p(1/2)|   (= σ_num,p, as M-2 defines it),
  Δ₂_p := |R_p(1/2) − R_p(1/4)|,

the rung **passes for p** iff

  **(A)** Δ₂_p ≤ Δ₁_p   — M-2's original inequality, retained
  verbatim; **or**
  **(B)** max(Δ₁_p, Δ₂_p) ≤ Φ_p   — both step differences lie
  at or below the §4.0 floor priced from p's own Newton ladder
  before any judged rate was examined.

The branch by which each planet passed (A, B, or both) is
printed with Δ₁_p, Δ₂_p, and Φ_p at full precision. If either
planet fails both branches → **UNCLEAR (CONVERGENCE NOT
ESTABLISHED)**, as in M-2.

Reading of branch (B), stated plainly: if both successive step
differences on the judged orbit are no larger than the worst
excursion the same estimator produces on a zero-signal orbit of
the same shape, then their ordering carries no information
about convergence — the ladder is converged to within Φ_p, and
Φ_p ≤ 0.1 σ_lit,p (§4.0) bounds what "to within" can cost the
fit. A step difference **above** the floor that fails to
decrease still fails the rung: branch (A) fails and branch (B)
is unavailable. Non-convergence evidence at any scale the fit
could feel is exactly as fatal as it was in M-2.

## 6. Explicit diff against M-2 §4

- **Identical:** prescription (§2), data and σ_lit (§3), slope
  points, linearity check and its bound, σ_num's definition,
  window uncertainty and the window-dominated stop, C1, the
  energy bar and drift_tol, the build gate, the §5 estimator,
  the verdict grammar and every threshold in it, the stop order
  (after §4.0's head stop).
- **Replaced:** the convergence rung's pass condition only —
  M-2's bare monotone-decrease inequality becomes §5's
  (A)-or-(B), with (A) the original inequality verbatim.
- **Added (controls only):** four β = 0 integrations — the
  Newton Mars ladder (dt, dt/2, dt/4) and Newton Mercury at
  dt/4. Their outputs feed the floor, the Richardson
  diagnostic, and (for Mercury) the already-registered C1 /
  drift_tol inputs. No β = 0 output touches a judged rate, a
  slope point, or the fit.
- **Added (one UNCLEAR cause name):** FLOOR NOT SEPARABLE, for
  §4.0's separability stop. It names a failure of the new rung
  machinery, which is why it belongs to this change; the
  grammar's verdict set and thresholds are untouched.
- **Changed (reporting only):** §4 quantities print at full
  precision (§4.1). No bar, bound, or definition moves with it.

## 7. Anti-HARKing

This successor exists because M-2's rung failed. That knowledge
cannot be un-known, and it is the legitimate occasion for a
successor (programme precedent: M-3 §3 printed its expected
outcome in advance and fenced what the expectation could
decide). What would make M-2S illegitimate is narrower, and
this section states it so any reader can check:

1. **The illegitimacy test.** M-2S's criterion would be
   illegitimate if any of its constants — the ×5 in Φ_p, the
   0.10 separability fraction, the five-term max in F_p, the
   choice of per-planet β = 0 ladders as the pricing
   instrument — had been selected by testing alternatives
   against M-2's recorded Mars values (1.350941 / 1.350942 /
   1.350941 ″/cy) to find a formulation under which M-2 would
   have passed. A tuned constant carries a fingerprint: a
   non-round decimal fitted to the gap it must clear (a floor
   of 2.1×10⁻⁶, a fraction of 0.043). No constant in §4.0 or §5
   has that form.
2. **Where each constant actually comes from.** ×5: the
   programme's pre-existing "clearly above noise" multiple
   (MERC §4, M-2 §4 — written before M-2 ran). 0.10: the
   quadrature bound √(1 + 0.1²) ≈ 1.005 — the largest fraction
   of σ_lit whose worst-case effect on any §5 output stays at
   the half-percent level; a structural property of the fit,
   not of Mars. The five-term max: covers offset and jitter,
   the estimator's two zero-signal failure shapes (§4.0). The
   Newton ladder: the only integrations in the prescription
   whose true rate is known a priori (identically 0), hence
   the only honest source of a rate-noise price that no judged
   number can contaminate. Per-planet ladders: MERC §4's
   no-borrowing rule.
3. **Causal separation at run time.** Φ_p is a function of
   β = 0 integrations only, computed and printed before any
   β ≠ 0 integration runs (§4.0's registered order, auditable
   in the log). No judged rate can influence the floor it is
   judged against, in either direction.
4. **The criterion can still fail — in both directions.** A
   floor that prices too high stops the study (UNCLEAR (FLOOR
   NOT SEPARABLE), no fit, no number). Judged step differences
   above the floor that fail to decrease stop it too (UNCLEAR
   (CONVERGENCE NOT ESTABLISHED)). A device built to rescue
   M-2 would have no way to fail; this one has two, plus every
   other M-2 stop (NONLINEAR, WINDOW-DOMINATED, CONTROL FAIL,
   ENERGY FAIL, VOID (BUILD DRIFT)) and both adverse fit
   outcomes (FAMILY INCONSISTENT AT PRECISION, NOT PRICED)
   fully live. M-2S guarantees that the joint number gets
   *computed under a sound rung* — it does not guarantee the
   number, its sign, or its verdict.
5. **No shadow fit.** This design deliberately does not
   compute, estimate, or hint at the §5 fit from M-2's printed
   pricing numbers — not here, not in any accompanying record.
   M-2's lit/k ratios are on its record as descriptive
   arithmetic; what the joint WLS would have returned is a
   number that does not exist until an M-2S run produces it
   under this registration.
6. **No retroactive reach.** M-2S's rung applies to M-2S's run
   only. Nothing in this design re-evaluates M-2's Mars ladder
   under §5, and an M-2S report that described its outcome as
   overturning or correcting M-2's verdict would misstate the
   record: M-2's verdict is a fact about M-2's registration,
   and it stands.

## 8. Descriptive expectations (labelled; they decide nothing)

Printed in advance, M-3 §3 style, so the run can disappoint
them: M-2's Newton Mercury residuals were 1–2×10⁻⁶ ″/cy
(rate +0.000002 at dt, +0.000001 at dt/2), so floors of order
Φ ≈ 10⁻⁵ ″/cy are expected — two to three orders of magnitude
below the separability caps (0.0100 / 0.0050) — and ρ_N of
order 1 (floor regime) is expected on both ladders. If the run
contradicts these expectations, the registered criteria, not
the expectations, decide every outcome.

## 9. What this study can and cannot claim; stated limits

Can: exactly what M-2 §7 claims — a joint value of the family's
one constant with an honest, three-source-priced uncertainty,
and a consistency verdict on the family at that precision.
Cannot: everything M-2 §7 excludes (no constant of nature, no
statement about GR, no revival of β = 2), plus:

- **The floor is an empirical price, not a confidence
  interval.** F_p is the worst excursion of one deterministic
  ladder on one orbit shape; ×5 is a safety multiple with
  programme precedent, not a coverage guarantee. Branch (B)
  certifies convergence *to within Φ_p* — no stronger reading
  is registered.
- **Separability is the load-bearing assumption, and it can
  fail.** If the estimator's zero-signal noise on either rung
  planet's orbit shape prices above a tenth of that planet's
  σ_lit, this design registers UNCLEAR (FLOOR NOT SEPARABLE) as
  a live, honest outcome rather than engineering around it —
  at that point the prescription's readout cannot certify
  convergence at any precision the fit could use, and the
  correct successor would be a different readout or integrator,
  not a larger cap.
- **An anomalously clean control ladder disables branch (B).**
  If some N_p(h) and differences come out exactly or near
  zero, F_p ≈ 0 and branch (B) is effectively unavailable for
  that planet; the study is back to M-2's strict inequality
  there. Stated in advance so it cannot read as a surprise
  tightening.
- **No follow-up is pre-registered from any M-2S outcome.**
  JOINT β ESTABLISHED, FAMILY INCONSISTENT AT PRECISION, and
  NOT PRICED are each terminal for the Mercury line unless
  Skyler commissions otherwise; there is no M-2SS.

## 10. Sequencing

Mercury line, last: MERC (run), M-2 (run, UNCLEAR), M-3 (run,
FAMILY SPLIT), M-2S. Nothing waits on M-2S and M-2S waits on
nothing but a lane: it runs when a Codespaces or local desk
lane allows, in queue order behind the protected lanes, taking
no Kaggle slot and no home-VM heavy slot. There is **no freeze
trigger attached to M-2S** — M-2 §8's trigger governed M-3's
launch, M-3 has launched and concluded, and no M-2S outcome,
including an ESTABLISHED or INCONSISTENT verdict landing
outside the old |β̂ − 3| band, re-opens the β = 3 freeze or
calls for a new one; the number is of record only.

## 11. Cost

M-2's ~22 integrations of ≤ 24 orbits at the production
prescription, plus the four added §4.0 control integrations,
plus re-reads — labelled estimate < 20 min total, Codespaces or
local desk lane. No Kaggle slot.
