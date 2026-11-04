# GR binding dip — SETTLED-vs-SETTLED variant — DESIGN (pre-registration)

Written Oct 27, 2026, BEFORE any run of this experiment exists.
Authorized by Skyler, Oct 27, 2026 (development directive: "Start
developing all 12" — the STTAZ binding-dip development item). This
file is a DESIGN ONLY: it launches nothing, and heavy compute does
NOT start under it until its queue position (§8) is reached.

**What this is not.** This is NOT a re-judgement of the Tier 3
build-level GR shape check. That check (design §4.3 of
`phaseB2nbopt_tier3_design.md`) compared t=0 BUILD energies in the
BSSN GR measure and returned **NOT CONFIRMED**:
E(7.5) − E(14) = **+0.24** against the pre-stated ≤ −3 bar
(results file, "GR dip references"). That verdict stands,
unaltered, under its stated criterion. The Tier 3 results file
itself recorded the caveat that motivates this document: *"the
check compares builds; a settled-vs-settled comparison is a
different (unregistered) experiment."* This file registers that
different experiment. Nothing in it edits
`phaseB2nbopt_tier3_design.md`, `phaseB2nbopt_tier3_results.md`,
`phaseB2nbopt_tier3_predictions.md`, or any Tier 3 verdict.

House rules carried from the production chain: criteria recorded
before running; validated modules (`phaseB2nbopt_bssn.py`,
`phaseB2_bssn.py`) are NEVER modified — the driver is a copy of
the validated Tier 3 dip lineage with byte-level diffs recorded
before launch; every run checkpointed (atomic temp-file +
rename), launched detached, one heavy job at a time; t=0 lines
verified against pre-stated gates before a run proceeds;
constraint residuals of approximate initial data are printed and
recorded, never hidden.

---

## 1. The question, and why it is a different question

The flat binding dip is **CONFIRMED** (Tier 3 §4.4 criteria, E0
set + same-code threshold 673.581, independent BSSN production
lineage): depths E(d) − 673.581 of **+4.79 (d=6), −14.39 (6.5),
−21.17 (7), −21.06 (7.5), −17.95 (8), −10.57 (9), −5.57 (10),
−0.58 (14)** — a well of depth ≈21 with its minimum at d=7, an
inner wall at d=6, and an asymptote at d=14.

The build-level GR check did not test that well's GR analogue.
It compared two *builds* of approximate initial data (the §2.2
superposition of single-ball metric deviations — not
constraint-solved). Both builds sit far above twice the settled
single-ball energy in the same measure:

| quantity (G=0.001, L=15) | value |
|---|---|
| single ball, t=0 build | E = 196.001 |
| 2 × single ball | 392.002 |
| pair build, d=7.5 | E = 400.5161 (**+8.51** over 2×) |
| pair build, d=14 | E = 400.2771 (**+8.28** over 2×) |
| build difference E(7.5) − E(14) | **+0.24** |

The +8.3…+8.5 is common-mode content of the approximation (two
linearly superposed metric deviations are not the two-body
solution). The build check therefore measured the *difference of
two inflations* (+8.51 vs +8.28 → +0.24), not an interaction
energy. Whether the inflation difference is separation-dependent
in a way that masks — or mimics — a well is exactly what a build
comparison cannot say.

**This experiment's question:** build the same two-ball GR data
at each separation, evolve each configuration until its
superposition transient has shed and the pair reaches a settled
state, and compare the **settled** energies across separations
in the same GR measure. Settling is the GR analogue of the flat
protocol's own evolution leg: the flat confirmation itself was
not a builds-only result in the original — Phase 3 measured the
dip deepening under evolution (−21.13 at t=0 → −22.21 at t=100
at d=7), and Tier 3 design §4.1 recorded that "t=0-only
energetics would not be the same measurement."

A settled endpoint here means, honestly and only this: the
nearest settled two-ball state the evolution reaches from the
registered approximate data. No constraint-solved two-body build
exists in this codebase (Tier 3 §6 recorded this as the design
family's main technical risk); this experiment does not invent
one. If a separation's evolution does not reach a settled
two-ball state (§5 gates), that outcome is recorded as data —
it is not engineered around.

Frozen model throughout: m=1, λ=1, γ=0.5; ω=0.85 balls;
**G=0.001 only** (no G=0.005 arm: no registered prediction exists
for it — the Tier 3 D8 logic, unchanged).

---

## 2. Setup

### 2.1 Driver

New driver `phaseB2nbopt_t3dipsettled_ckpt.py`: a copy of
`phaseB2nbopt_t3dip_ckpt.py` (the validated Tier 3 dip lineage —
same superposition build path, same `charge_energy` integrands,
same masked-integral machinery from Revision R1), with only
these changes, each byte-diffed and recorded in the driver
docstring before any production launch:

1. Checkpoint prefix `t3dipsettled`, keyed additionally on the
   separation d (cells can never resume each other's
   checkpoints — the V5/Tier 3 lesson).
2. An online **settle check** (§3) evaluated on the diagnostics
   already printed: when the §3 rule first fires at t_s, the
   driver continues for exactly the 25-t measurement window and
   stops; if no t_s fires by t=175, it runs to the hard stop
   T=200 and ends. The settle check is a *stopping rule on
   printed diagnostics only* — it changes no evolution, gauge,
   boundary, or integrand. The analysis (§3.3) re-derives t_s
   from the printed rows with the identical rule; a mismatch
   between the driver's t_s and the analysis t_s invalidates
   the run (recorded verbatim; the point is re-run only on
   Skyler's call).
3. Final block prints measurements only — t_s, the settle-window
   and measurement-window means of E_m and whole-box E, the
   window ranges, and the §5 gate quantities. **No built-in
   verdict** (the Tier 3 t3flip precedent): verdicts are judged
   from the prints against §6 and recorded in the results file.

Evolution, gauge, boundary (Sommerfeld + sponge, onset r=12),
and diagnostics are inherited unchanged.

### 2.2 Configuration (every run)

- Two-ball initial data: the Tier 3 design §2.2 superposition
  construction at **G=0.001**, pair **at rest** (v=0), anti-phase
  (ball B conjugate, ω → −0.85), centres z = ∓d/2. Matter: the
  gravitating ω=0.85 profile (w_phys = 0.8370 at G=0.001).
- Box **L=15** (n=101 at dx=0.30; sponge onset r=12) — the Tier 3
  D5 discipline: at L=12 the r=9 sponge overlaps the starting
  configuration's tails.
- dx = 0.30, dt = 0.075 (production dt rule). Diagnostics every
  2.5. Checkpoint every 50 steps, atomic temp+rename,
  cell-keyed.
- Duration: adaptive per §2.1(2) — earliest end t=75, hard stop
  T=200 (2667 steps).

### 2.3 Diagnostics printed (every 2.5)

Identical set to the Tier 3 dip/flip drivers: whole-box Q, E
(`charge_energy`); masked peak-following integrals E_m, Q_Lm,
Q_Rm (the R1 machinery: the same pointwise integrands summed
over the union of two radius-6 spheres centred on the current
peaks); half-space charges Q_L, Q_R; per-half peak amplitude and
peak z; separation sep = |z_R − z_L|; max|phi|; min(1−2m/r);
H_L2, M_L2, GamC, H/maxrho, M/maxrho; energy centroid z.

### 2.4 Separations

Mirror of the flat curve's list (Tier 3 §4.2), all at G=0.001:

**Core set** (the verdict set, §6): **d ∈ {6, 7, 7.5, 14}** —
d=7.5 and d=14 are the §4.3 pair, now settled; d=7 is the flat
minimum (−21.17); d=6 is the inner-wall discriminator (flat:
+4.79, essentially at threshold while the minimum sits at −21).

**Curve set** (shape context, descriptive only, §6.4):
**d ∈ {6.5, 8, 9, 10}**, run after the core set, in that order.

No new single-ball run: the comparison reference is the settled
d=14 pair, same protocol (§7, decision S-D2). The V3 settled
single-ball values (E 196.001 → 194.571 over t=100) are reported
as context where relevant and are not part of any statistic.

---

## 3. The settle protocol (PRE-STATED)

### 3.1 Settle criterion

Applied to a run's printed diagnostics. The candidate settle
time t_s is the **first** diagnostic time with **t_s ≥ 50** at
which all four conditions hold over the trailing window
W = [t_s − 25, t_s] (11 prints at the 2.5 cadence):

- **(S1) Energy stationarity:** the least-squares slope of E_m
  over W satisfies **|slope| ≤ 0.02 per time unit** (≤ 0.5 units
  across the window — one sixth of the §6 verdict scale).
  Basis: the settled GR single ball's whole-box E slope averaged
  −0.0143/t over t=100 (196.001 → 194.571, V3); a settled pair
  must sustain a masked-energy slope no worse than that average
  over a full 25-t window.
- **(S2) Peak stability:** each half-space peak amplitude stays
  within **±2%** of its W-mean at every print in W.
- **(S3) Separation stability:** |sep(t) − sep(t_s − 25)| ≤
  **0.6** at every print in W (the pair is neither still falling
  together nor drifting apart at measurement time).
- **(S4) Constraints:** H/maxrho and M/maxrho < **1e-2** at
  every print in W (the V6/R2 standard).

The t_s ≥ 50 floor keeps the whole settle window clear of the
initial transient: in this code family the superposition pulse
and boundary-shell drain play out over the first ~5–10 t (Tier 3
R1 probes: the at-rest d=14 probe's whole-box E moved −1.05% in
the first 5 t with healthy peaks), and W must not straddle it.

### 3.2 Measurement

The measurement window is the 25 t **following** t_s:
M = [t_s, t_s + 25] (11 prints). The settled energy of the
separation is

**E_settled(d) = arithmetic mean of E_m over the prints of M,**

with the whole-box E mean over M computed and reported alongside
(§5.5). A run whose rule never fires by t_s = 175 ends at the
T=200 hard stop and is recorded **NO SETTLED STATE** for that
separation, with its full print record preserved.

### 3.3 Analysis rule

t_s, E_settled, and every §5 gate are re-derived from the
printed rows by the analysis, using exactly §3.1–§3.2 — never
taken from the driver's own summary block. The driver's block is
a cross-check only (§2.1(2)).

### 3.4 Reuse clause (run #10)

Tier 3 run #10 (dip evolve d=7.5, G=0.001, T=100, same lineage,
same diagnostics incl. E_m) precedes this experiment in the
queue. If it completes with §5-valid prints **and** the §3.1
rule fires at t_s ≤ 75 on its prints (so that M ⊆ [0, 100]),
its d=7.5 point **may** be taken from those prints under the
identical analysis rule — recorded as reused, with run #10's
checkpoint/resume history attached. If the rule does not fire by
t_s = 75 on its prints, the d=7.5 point is made by a fresh
§2 run. No other Tier 3 run is reusable (no other GR two-ball
evolution exists).

---

## 4. t=0 verification gates (pre-stated; a failed gate = no launch)

Per run, from its own t=0 print, before evolution proceeds:

- **Peaks** at measured z = ∓(d/2 − 0.1) ± 0.3 (the Tier 3
  measured convention: nominal ±7 printed ±6.90), each peak amp
  **1.0633 ± 0.01**.
- **Build reproduction (d=7.5, d=14 only):** whole-box t=0 E
  must reproduce the Tier 3 GR reference builds to print
  precision (|ΔE| ≤ 0.1): **400.5161 (d=7.5), 400.2771 (d=14)**.
  These builds already exist (Tier 3 run-table row 2); the new
  driver's build path must land on them or the run does not
  proceed. Other separations: t=0 E recorded fresh, no target.
- **Charge sanity:** |Q_L|, |Q_R| each within **3%** of the
  G=0.001 single-ball charge 202.81, opposite signs, and
  | |Q_L| − |Q_R| | / 202.81 ≤ 1% (symmetry). Basis for 3% rather
  than the Tier 3 2% line: the Tier 3 GR smoke, on the identical
  matter construction, printed **+2.30%** (207.47), with the cause
  identified in the record — √γ weighting of the charge integral
  on the superposed metric (the identical matter at G=0 printed
  −0.39%): a measure artefact of the approximate data, symmetric
  between the balls, not a build error. The 3% gate absorbs that
  recorded artefact with margin while still catching a real
  build error (which would present ≫3%, asymmetric, or
  wrong-signed). The exact t=0 charge values are printed and
  recorded either way; charge bookkeeping is reported, never
  scored (R2, §5.4).
- **D10 ceiling:** t=0 **H/maxrho < 1e-2**, else the cell is
  recorded **BLOCKED-BY-CONSTRUCTION** with the residual printed
  and does not evolve (Tier 3 D10, unchanged). Expected ≈2e-04
  (the recorded builds: 2.058e-04 at d=7.5, 8.713e-05 at d=14;
  the v=0.2 smoke printed 1.964e-04) — a ~50× margin. A breach at
  some untested separation is a legitimate, reportable endpoint,
  not something to engineer around mid-flight.

---

## 5. Validity gates during evolution (R2 pattern)

Judged per run, on all prints up to and including the end of the
measurement window M. **There is no scored drift test in this
design** — the R2 lesson, stated for this experiment: in this
off-centre geometry the whole-box accounting drains through the
boundary shells with healthy peaks (at-rest d=14 probe:
whole-box E −1.05% in 5 t), and even the masked accounting
drains ~1% per 10 t in a quiet cell (R2 probe: dE_m = −0.763%,
dQmag_m = −1.315% over T=10). A scored E or Q drift bar would
classify the bookkeeping, not the configuration. Both
accountings are printed at every diagnostic and reported with
every point (§5.4–§5.5) — as diagnostics, not scores.

- **(V-i) No NaN** at any print. A NaN invalidates the run; the
  separation is recorded INVALID (NaN), prints preserved.
- **(V-ii) Constraint validity (V6 standard):** H_L2, M_L2,
  GamC finite at every print; H/maxrho and M/maxrho < 1e-2 at
  every print; growth of each ratio over the final half of the
  used prints ≤ ×5. A breach invalidates the run
  (constraint-invalid), recorded with the offending prints.
- **(V-iii) Settled structure:** at every print of M — both
  half-space peak amps ≥ **0.6 × 1.0633 = 0.638** (the §4.3
  bounded-structure clause); energy centroid **|z| < 0.5**; sep
  within **1.0** of the run's own t=0 measured sep. A failure
  means the evolution did not hold a two-ball state at that
  separation: the point is recorded **NO SETTLED TWO-BALL
  STATE**, with the structural outcome stated from the prints
  (merged single structure / peaks lost / separation drifted).
  For small d this is a physical outcome of the experiment (a
  pair inside the wall, or deep in a well, may not sit still),
  reported as such — never repaired by re-seating the balls,
  adding damping, or any other mid-flight intervention.
- **(V-iv) Charge bookkeeping (reported, not scored):**
  whole-box and masked Q_L/Q_R accompany every point's report.
  If a run's masked charge-magnitude loss exceeds **25%** before
  its measurement window closes, the point carries the flag
  **"bulk-compromised (masked |Q| loss >25%)"** (R2's letter) —
  a reporting flag, never a silent reclassification. (The
  conjugate-pair mask-overlap caveat from run #3's judging is
  noted where it applies: at rest the masks overlap only at the
  smallest separations, and the union construction of R1 is
  used throughout.)
- **(V-v) Measurement quality:** the range (max − min) of E_m
  over M must be ≤ **2.0 units**. A wider range means the
  "settled" mean is not a stable number at the §6 verdict scale:
  the point is recorded **POORLY SETTLED — no settled value**,
  prints preserved.

A separation with no settled value (NO SETTLED STATE / NO
SETTLED TWO-BALL STATE / POORLY SETTLED / INVALID /
BLOCKED-BY-CONSTRUCTION) contributes no D(d) to §6.

---

## 6. Verdict criteria (PRE-STATED)

### 6.1 Statistic

For each core separation with a settled value,

**D(d) = E_settled(d) − E_settled(14)** (masked accounting,
§3.2), so D(14) ≡ 0 by construction. The d=14 reference is
same-G, same-construction, same-protocol: protocol-common
settling losses cancel in the difference the same way the build
offset cancelled in the flat confirmation's same-code threshold
(Tier 3 §4.1).

### 6.2 Bars

The scale: **3 units** in the GR measure — the §4.3 floor,
retained unchanged. Its basis, restated: ≈2× the GR single-ball
t=100 E drift (1.43 units, V3), above build/evolution noise in
this measure. For scale against the signal sought: the flat well
is −3.1% of its pair threshold (21.17 / 673.581); an analogous
relative well on the GR pair scale (~400) would be ≈ **−12
units** — four times the bar. A GR well existing only at the
build-differential scale (~0.2 units) is below this design's
resolution by intention: it will return NOT CONFIRMED or
UNCLEAR, and that is a legitimate, pre-accepted outcome.

### 6.3 Verdicts (core set)

- **CONFIRMED** — the settled GR comparison shows the well:
  **D(7.5) ≤ −3** AND **D(7) ≤ −3** AND **D(6) ≥ D(7) + 3**
  (the inner wall: the settled d=6 state sits at least 3 above
  the settled minimum, mirroring the flat curve's +4.79 wall
  against its −21.17 minimum) — with every contributing run
  §4-gated and §5-valid.
- **NOT CONFIRMED** — the settled comparison shows no well at
  the flat minimum: **D(7.5) ≥ 0** AND **D(7) ≥ 0**.
- **UNCLEAR** — everything else, including explicitly:
  D(7.5) or D(7) in (−3, 0); a deep point at d=6 only; D(6)
  failing the wall clause while both minimum points are deep
  (a settled well without the flat curve's wall is a different
  shape, reported as such, not rounded to CONFIRMED); any core
  separation (7, 7.5, or the reference 14) lacking a settled
  value for any §5 reason; a d=6 settled value missing while
  7/7.5/14 stand (the wall clause is then untestable); and the
  §6.5 accounting-disagreement rule.

### 6.4 Curve set role

The curve set (6.5, 8, 9, 10) is **descriptive**: its D(d)
values are reported as the settled curve's shape alongside the
verdict. It cannot change the §6.3 verdict. If a curve point
contradicts the core picture (e.g. D(9) deeper than the core
minimum by more than 3), the verdict text carries the recorded
annotation **"curve point outside the core minimum region is
deeper — minimum displaced, unresolved"**; any re-judgement
would require its own recorded revision, after the fact, in the
open — the chain's standing rule.

### 6.5 Accounting-disagreement rule

The whole-box settled means (§5.5) yield a secondary, unscored
statistic D_wb(7.5). If **sign(D_wb(7.5)) ≠ sign(D(7.5))** —
the two accountings of the same measure disagree on the sign of
the headline difference — the verdict is **UNCLEAR** regardless
of §6.3, and the disagreement is reported verbatim. Basis: the
masked accounting is primary because R1/R2 measured its boundary
contamination as the smaller of the two; but an effect whose
sign flips between accountings is at the accounting-noise
scale, and this design will not call it either way.

### 6.6 What a verdict here does and does not say

A CONFIRMED says: in the BSSN GR energy measure, the settled
two-ball states of this frozen model have an energy minimum at
d ∈ {7, 7.5} at least 3 units below the settled d=14 state,
with the d=6 state above it — the flat dip's shape, present in
settled GR energetics. It does **not** resurrect or alter the
build-level NOT CONFIRMED (a true statement about builds), does
not quote a GR "depth" against the flat 21–22 (different
measure, different protocol — Tier 3 §4.3's prohibition carries
over), and says nothing about nature: the Step 2 / SPARC contact
with data remains a separate, later step.

---

## 7. Decision points (recorded at design time)

- **S-D1 — Energy accounting.** ADOPTED: `charge_energy`
  integrands (identical to Tier 3's measure) under the R1
  peak-following masked accounting as the verdict statistic,
  whole-box reported alongside + the §6.5 sign rule. Basis:
  R1/R2 measured whole-box accounting in this geometry to be
  boundary-contaminated at the several-unit level over settle
  timescales — larger than the 3-unit verdict scale — while the
  t=0 build numbers on record are whole-box *instants* and are
  unaffected by that drain. Alternative (rejected): whole-box
  settled means as primary — would let a geometry-dependent
  boundary loss (worst at d=14, whose balls sit closest to the
  sponge) masquerade as, or erase, a separation-dependent
  effect.
- **S-D2 — Reference.** ADOPTED: settled d=14 pair as the zero
  of D(d) (mirrors §4.3's internal pair-vs-pair construction;
  protocol-common losses cancel). Alternative (rejected):
  2 × the settled single ball (V3's 194.571) — a different
  protocol (L=12, single-ball, no superposition transient), so
  its difference from a settled pair mixes protocol with
  interaction.
- **S-D3 — Verdict pair.** ADOPTED: the §4.3 pair (7.5 vs 14)
  as the headline difference, guarded by D(7) (the actual flat
  minimum) and the D(6) wall clause. Basis: continuity with the
  sealed build-level check (same pair, different protocol) plus
  the flat curve's own structure. Alternative (rejected):
  judging on the curve minimum alone — a single displaced deep
  point would then "confirm" a well the flat curve does not
  have.
- **S-D4 — Core/curve split.** ADOPTED: 4 core runs carry the
  verdict; 4 curve runs are descriptive (§6.4). Basis: the
  Tier 3 D4 cost/information logic — the verdict turns on the
  minimum region, the wall, and the asymptote; the remaining
  points add shape, not decision power. Alternative (rejected):
  all 8 separations verdict-bearing (≈59 h worst case, §8) —
  cost without a criterion that needs them.
- **S-D5 — Adaptive stop.** ADOPTED: the §2.1(2) online settle
  check with the §3.3 analysis re-derivation guard. Basis:
  settling time is unknown in advance (the transient is fast in
  every probe on record, but no GR pair has ever been evolved
  at rest); a fixed T=200 for all 8 runs costs ≈59 h regardless
  of when states settle. Alternative (rejected): fixed T=200,
  settle rule in analysis only — same information, ~2× the
  machine time, and T=200 of unnecessary boundary exposure for
  points that settled at t=50.
- **S-D6 — Bar retention.** ADOPTED: the §4.3 scale (−3 / 0)
  retained for the settled statistic. Basis: it is tied to the
  measure's own drift scale (2 × 1.43), not to the build
  protocol; changing it for the new protocol in either direction
  would invite exactly the goalpost question this design exists
  to avoid. Alternative (rejected): a percentage bar (−1% of
  E_settled(14) ≈ −4) — no record basis; the absolute scale is
  the chain's.

---

## 8. Run table, compute estimate, queue placement

Rate (measured, traced): **9.9 s/step at n=101** (L=15, dx=0.30 —
the L-scan settled rate; its T=100 = 1333 steps took 13,193 s ≈
3.66 h). Steps at dt=0.075: T=75 → 1000; T=100 → 1333; T=125 →
1667; T=200 → 2667. NB workspace at n=101 = 3.50 GB (observed
RSS ≈4.3 GB on the 7.9 GB VM — feasible, per the L-scan).

Per-run cost follows the §3 protocol: a run ends 25 t after its
t_s (earliest t_s = 50 → end t=75 ≈ **2.8 h**; t_s = 75–100 →
end t=100–125 ≈ **3.7–4.6 h**); a run that never settles costs
the T=200 hard stop ≈ **7.3 h**. Planning figure per run:
**≈3.7 h expected** (the Tier 3 table's T=100 convention),
**7.3 h worst case**.

| # | Run | Set | Est. wall-clock |
|---|---|---|---|
| S0 | Smoke: new driver, d=7.5 build + T=3 probe; §4 gates incl. build reproduction (400.5161) verified from the t=0 print | — | ~7 min |
| S1 | d=7.5 settled run (or §3.4 reuse of Tier 3 run #10, if its prints qualify) | core | ≈3.7 h (0 if reused) |
| S2 | d=14 settled run (reference) | core | ≈3.7 h |
| S3 | d=7 settled run (flat minimum) | core | ≈3.7 h |
| S4 | d=6 settled run (inner wall) | core | ≈3.7 h |
| S5 | d=6.5 settled run | curve | ≈3.7 h |
| S6 | d=8 settled run | curve | ≈3.7 h |
| S7 | d=9 settled run | curve | ≈3.7 h |
| S8 | d=10 settled run | curve | ≈3.7 h |

**Core set total ≈ 15 h expected** (≈11 h if run #10 is reused
for S1), **≈29 h worst case**. **Full table ≈ 30 h expected,
≈59 h worst case**, single-file machine time. Checkpoint/resume
follows the chain pattern: a killed run is relaunched
identically and resumes; the resume line and any re-printed t=0
are verified field-for-field against §4 before judging.

**Queue placement (binding):** this experiment sits **behind the
entire current Tier 3 table** (the dip evolutions #5/#8/#9 and
the GR spot-check run #10, in their recorded order; the held
flip cells #4/#6/#7 are not this design's to unblock, depend on,
or displace) **and behind Triage T-A** (the Step 8 map-code
triage, pre-registered in the Tier 3 design, queued Oct 27,
2026). Within the table above, S0 precedes S1. **No run of this
design is launched by this document**, and none launches until
the parent chain confirms the machine is free at this design's
turn, one heavy job at a time.

---

## 9. Scope limits and risks (stated plainly)

- **Approximate initial data remains the main technical risk.**
  Settling sheds the superposition transient, but the settled
  state is the evolution's endpoint for *that* data, not a
  constraint-solved two-body equilibrium (none exists in this
  codebase). The §4 ceiling and §5 constraint gates bound how
  wrong the data can be while still being judged; a
  BLOCKED-BY-CONSTRUCTION or constraint-invalid outcome at some
  separation is a legitimate endpoint of this design.
- **Settling may not preserve the built separation.** The flat
  well implies forces: a pair built off-minimum may drift,
  oscillate about the minimum, or (inside the wall / deep in
  the well) merge during the settle window. §3(S3) and §5(V-iii)
  decide what counts as a settled two-ball state at separation
  d, in advance; separations that cannot hold one return NO
  SETTLED TWO-BALL STATE — which, if it happens at d=7 or 7.5
  while d=14 settles cleanly, is itself the experiment's most
  informative possible outcome and will be reported in those
  words, not converted into an energy difference the record
  does not contain.
- **Single resolution.** dx=0.30 only (the VM's memory wall:
  n=121 workspace 6.0 GB, measured OOM in the V4 debug). No
  convergence claim attaches to any verdict here — the same
  framing Tier 3 carried.
- **G=0.001 only; ω=0.85 only; this frozen model only.** No
  statement about other G, other ω, or other models; nothing
  about nature (§6.6).
- **Relation to run #10.** Run #10 evolves d=7.5 under §4.3,
  whose verdict is already sealed by its t=0 leg; its prints are
  context for this experiment and, under §3.4 only, a possible
  source for the S1 point. This design's S1–S8 runs are fresh
  settle-protocol runs regardless of run #10's behavioural
  outcome.

---

## Appendix — record values this design rests on

- Flat dip (Tier 3 results, E0 set, G=0, L=15, threshold
  673.581): d=6 +4.79; 6.5 −14.39; 7 −21.17; 7.5 −21.06; 8
  −17.95; 9 −10.57; 10 −5.57; 14 −0.58. Point-by-point agreement
  with the Phase 3/Tier 1 original ≤0.5 everywhere.
- GR builds (Tier 3 results, G=0.001): d=7.5 E=400.5161,
  H/maxrho=2.058e-04; d=14 E=400.2771, H/maxrho=8.713e-05;
  E(7.5)−E(14) = +0.24 → §4.3 NOT CONFIRMED (stands).
- GR single ball (status file, V3): t=0 E=196.001, Q=202.81,
  w_phys=0.8370; t=100 E=194.571 (drift 1.43), Q=201.15.
- GR smoke 0b (Tier 3 results): H/maxrho=1.964e-04 at t=0;
  |Q_L|=207.47 vs 202.81 (+2.30%, √γ cause recorded); G=0
  identical matter −0.39%.
- R1/R2 probes (Tier 3 design): at-rest d=14 whole-box E
  673.004 → 665.954 over t=5 (healthy peaks); masked T=10 probe
  dE_m=−0.763%, dQmag_m=−1.315% — the basis for §5's
  no-scored-drift rule.
- Rate: 9.9 s/step at n=101 (L-scan, status file); T=100 =
  1333 steps = 13,193 s ≈ 3.66 h.
