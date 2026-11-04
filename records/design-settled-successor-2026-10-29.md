# GR binding dip — SETTLED-TEST SUCCESSOR (pre-relaxed initial data) — DESIGN (pre-registration)

Written Oct 29, 2026, BEFORE any run of this experiment exists.
Authorized by Skyler, Oct 29, 2026 ("Design the test, build it,
get it running" — master-queue item P-2, steer given after the
settled test's UNCLEAR). This file is a DESIGN ONLY: it launches
nothing. The Kaggle package built under it is registered in the
launch queue as READY; launches follow the queue order through
the main chat / queue cron, as with every other package.

**What this is not.** This is NOT a re-judgement of the settled
test (`phaseB2nbopt_gr_dip_settled_design.md`, Oct 27, 2026;
results `phaseB2nbopt_gr_dip_settled_results.md`). That test's
verdict stands, unaltered: **UNCLEAR** — all three launched core
legs (d=7.5 notebookbc1b5a9af6, d=7 notebook26cbc34de7,
d=14 notebook380bbedb75) ran to the T=200 hard stop with
settle_t_s=NONE; no E_settled exists for any separation; the
settled d=6 leg (notebookb4399ec689) is still running at the
time of writing and is OPTIONAL for that verdict (§6.3 of the
original design: UNCLEAR regardless). The build-level GR shape
check (Tier 3 §4.3, **NOT CONFIRMED**, E(7.5) − E(14) = +0.24
vs the ≤ −3 bar) also stands. This document registers a
DIFFERENT experiment — the one decisive successor Skyler
approved — with its own criterion and its own bars (§6 below).
Nothing in it edits the original design, its results file, or
any Tier 3 verdict.

**Skyler's framing (recorded at authorization, Oct 29, 2026):**
the original pairs were built "hot" — still buzzing with
construction energy, like a hot early universe. The successor
lets each lump relax to its natural low-energy state FIRST —
same physics, same energy rules, no invented levels — then
pairs the relaxed lumps and watches for settling at the dip
distance. Accepted design discipline: ONE decisive successor,
settle criterion pre-registered here, and a hard stop — if the
pairs still do not settle under this kindest legitimate
construction, the settled line CLOSES permanently and GR pair
binding is recorded as unmeasured.

House rules carried from the production chain: criteria
recorded before running; validated modules
(`phaseB2nbopt_bssn.py`, `phaseB2_bssn.py`,
`phaseB2_matter_reduction.py`) are NEVER modified — drivers are
copies of the settled lineage with byte-level diffs recorded
before launch; every run checkpointed (atomic temp-file +
rename), resumable on relaunch; t=0 lines verified against
pre-stated gates before a run proceeds; constraint residuals
printed and recorded, never hidden; drivers print measurements
only — verdicts are judged from the prints against §6 and
recorded in this experiment's results file.

---

## 1. The question, and what the original test measured

The flat binding dip is **CONFIRMED** (Tier 3 §4.4): depths
E(d) − 673.581 of +4.79 (d=6), −14.39 (6.5), **−21.17 (7)**,
−21.06 (7.5), −17.95 (8), −10.57 (9), −5.57 (10), −0.58 (14).

The settled test asked whether the GR analogue exists in
SETTLED energetics: evolve each separation's superposed build
until it settles, compare settled masked energies
D(d) = E_settled(d) − E_settled(14). It returned no settled
value at any separation in 200 t per leg. The legs' own prints
show what "not settled" looked like quantitatively — the
calibration basis for §3 of this design:

| leg | trailing window [175.7, 200.0] E_m range | implied late |slope of E_m| | sep motion over the run |
|---|---|---|---|
| d=14 | 27.6263 | ≈1.1 /t | 13.80 → 9.00 (still falling together at the stop) |
| d=7.5 | 32.2317 | ≈1.3 /t | drifted throughout (t=86.6 print: sep 7.20 and moving) |
| d=7 | 56.6159 | ≈2.3 /t | drifted throughout |

(Trailing means — d=14: E_m 366.3600; d=7.5: 332.5799;
d=7: 319.2999 — are diagnostics only, NOT measurements; they
are used here solely to size the drift the successor must
beat.) Against these, the original settle bar (S1: |slope of
E_m| ≤ 0.02/t) was never approached: the pairs were still
shedding masked energy at 50–100× the bar at t=200, and their
separations were still travelling. Two candidate causes are
entangled in that record: (a) the builds carry construction
content that must shed before any settling can register — the
superposed metric deviations are not the two-body solution
(builds sit +8.3…+8.5 above 2× the single-ball build in the
same measure, Tier 3 §1 table), and each lump's static build
must itself ring down to the dynamical attractor (the settled
GR single ball shed 196.001 → 194.571 over t=100, V3); and
(b) genuine pair dynamics (infall toward the well, oscillation,
radiation) that may simply not damp within 200 t. The original
test cannot separate (a) from (b). **This experiment removes
(a) as far as the validated code allows — each lump is evolved
alone until it is quiet, and only then paired — and asks the
settle question again.** If the answer is still no settling,
cause (b) is what remains, and per the accepted hard stop that
is the end of the settled line.

**This experiment's question:** with initial data built from
individually relaxed lumps (§2), does a pair at the dip
separations settle — by the pre-registered criterion of §3 —
and if so, what are the settled energies and D(d)?

Frozen model throughout: m=1, λ=1, γ=0.5; **G=0.001 only**;
ω=0.85 lineage (the relaxed lump's measured rotation rate is
an outcome of the relaxation, §2.2 — the model parameters do
not change). Box, resolution, gauge, boundary: identical to
the settled build (§2.4).

---

## 2. The pre-relaxation protocol

### 2.1 Method chosen, and why

The build path of the settled driver constructs a pair by
superposing per-ball radial profiles (f, alpha, a) taken from
the static ODE chain (`static_solution`, via the driver's
`solve_chain`) — the *static* single-lump solution. The
successor replaces exactly that input: the profiles are taken
from a single lump **evolved in isolation by the validated
evolution code itself** until it is quiet, then radially
extracted. Everything downstream — the superposition rule
(deviations from flat added, chi from the exact determinant,
GamT rebuilt by the base build's own loop, Pi = (dphi/dt)/α
pointwise, anti ball conjugate) — is byte-identical to the
settled driver. No validated module is modified; no new
physics, no invented energy levels: the relaxed lump is
whatever the model's own evolution settles to from the ω=0.85
build, in the model's own gauge and boundary.

Alternatives considered and rejected, with reasons on record:
- **Full-state superposition** (shift two evolved 3-D states
  and add): requires off-grid interpolation of all 28 fields
  (d/2 = 3.5 and 3.75 are not grid multiples at dx=0.30) — a
  new, unvalidated error source larger than the effect being
  removed.
- **Pair burn-in with the settle clock restarted** (evolve the
  pair, then start measuring): changes only the bookkeeping
  origin, not the initial data; the original legs already had
  200 t of exactly this and did not settle. It also does not
  implement the registered framing (lumps relax FIRST, then
  pairing).
- **Driver-level damping of the pair**: no damping route for
  the pair exists in the validated code, and damping the
  pair's relative motion would manufacture the settled state
  being tested for. (Single-lump relaxation needs no damping
  either — §2.2 uses plain evolution; the lump rings down by
  radiation through the same Sommerfeld + sponge boundary as
  every production run.)

### 2.2 Stage R — single-lump relaxation (per leg notebook, before the pair run)

Driver: `phaseB2nbopt_t3relax_ckpt.py` — a copy of
`phaseB2nbopt_t3dipsettled_ckpt.py` with recorded diffs
(single-ball mode d=0 only; checkpoint prefix `t3relax` keyed
on (G, dx, L); settle-stop disabled; final state saved, not
deleted; RELAX summary block). Command:

```
python3 phaseB2nbopt_t3relax_ckpt.py 0.001 0 0.30 100 2.5 15
```

One ball at the origin, G=0.001, L=15, dx=0.30, dt=0.075 —
the identical box/gauge/boundary as the pair legs (the V3
settled single was an L=12 protocol; this design relaxes in
the pair's own box so the extracted profiles carry no
box-change). Duration T=100 fixed (the span over which V3's
single ball completed its recorded shed). Checkpointed every
50 steps, atomic temp+rename; a killed session relaunches
identically and resumes.

**RELAX GATE (pre-stated; judged on the run's trailing 11
prints, [75, 100]):** |least-squares slope of E_m| ≤
**0.03/t** AND E_m range over the window ≤ **2.0** AND
H/maxrho, M/maxrho < 1e-2 at every print of the window.
Basis: the V3 settled single averaged −0.0143/t whole-box
over its full 100 t *including* its build transient; a
trailing-window slope at the pair-criterion scale (0.03, §3)
with a sub-verdict-scale range is the operational meaning of
"this lump is quiet now". If the gate FAILS, the leg does not
proceed: the outcome is recorded (relaxation failure — §6
UNCLEAR, procedural) and the notebook stops. No extension,
no second relaxation: one decisive successor.

At the end of Stage R the driver saves the full final state
(`relaxed_single_G0001_L15.npz`, atomic temp+rename) and
prints the state's whole-box charge_energy E and Q.

### 2.3 Stage X — profile extraction

Script: `extract_relaxed_profiles.py` (new; imports the
validated modules read-only). From the saved state it samples
the fields along 26 rays from the origin (axes, face and body
diagonals) on a 0.05 radial grid by trilinear interpolation,
averages over directions, and computes:
- f_rel(r) = direction-averaged |phi|;
- alpha_rel(r) = direction-averaged lapse;
- a_rel(r) = sqrt of the direction-averaged radial physical
  metric component n_i n_j gamma_ij (gamma = gt/chi);
- w_rel = the core phase-rotation rate, defined exactly as
  implemented: sum over grid points with |phi| ≥ 0.1·max|phi|
  of (phi1·Pi2 − phi2·Pi1)·alpha·chi^(−3/2), divided by the
  same-weighted sum of |phi|² — the relaxed lump's measured
  rotation rate in the build's own Pi convention.

Extraction covers r ≤ 12 directly (the sponge onset). The
saved table spans r ∈ [0, 40] on a 0.05 grid (the build
samples profiles out to the box corners): for r ≥ 12.3 the
table carries the static chain's values (both are the vacuum
tail there; the lump's field is spent), blended linearly
across [11.7, 12.3]. The script prints the extracted vs
static values at the splice, the maximum cross-direction
spread of |phi| (sphericity check — direction-averaging is
the only loss in the table besides interpolation), the
source state's E (recomputed), and the table's sha256. The
table is a small .npz staged inside the same Kaggle session
— each leg notebook relaxes and extracts its own (identical
deterministic protocol; any cross-leg difference in w_rel /
table sha is printed and is part of the record). Extraction
was validated before packaging by a synthetic-state
self-test: a single-ball state built from the static chain
with the driver's own formulas is recovered by the
extraction with f to 0.41%, alpha to 2.3e-04, a to 1.6e-04,
w_rel exact, and the state's E to 0.002 (Oct 29, 2026).

**Rebuild check (pre-stated, in-notebook):** the successor
pair driver, run build-only at d=0 WITH the extracted table,
must print a t=0 whole-box E within **1.0** of the relaxed
state's saved E. This proves the table faithfully carries the
relaxed lump back through the build path (radial averaging is
the only loss). Failure → the leg does not proceed (recorded;
§6 UNCLEAR, procedural).

### 2.4 Stage P — the pair leg

Driver: `phaseB2nbopt_t3dipsucc_ckpt.py` — a copy of
`phaseB2nbopt_t3dipsettled_ckpt.py` with recorded diffs
(checkpoint prefix `t3dipsucc` keyed additionally on the
profile source; optional profile-table argument replacing the
`solve_chain` spline source and w_phys; settle check S1
recalibrated per §3; print prefix T3RS). With no table
argument it is the settled driver (static profiles) — that
mode exists for the gate's build-reproduction control (§4).

Configuration (identical to the settled build): two-ball
superposition at **G=0.001**, pair **at rest**, anti-phase,
centres z = ∓d/2; box **L=15** (n=101, dx=0.30), dt=0.075,
diagnostics every 2.5, checkpoint every 50 steps (atomic
temp+rename, cell-keyed), sponge onset r=12, settle-stop
protocol of §3 with the T=200 hard stop (2667 steps).

### 2.5 Separations

**Core set: d ∈ {7, 7.5, 14}** — d=7 the flat minimum
(−21.17), d=7.5 its companion (−21.06) and the §4.3 pair
member, d=14 the reference (D(14) ≡ 0 by construction, same
protocol, same relaxed build — protocol-common content
cancels in D the same way it did in the flat confirmation).
Run order: **d=7, then d=7.5, then d=14** — the minimum
first, because a NOT SETTLED outcome on any leg closes the
test (§6) and the remaining legs need not be spent.

**d=6 is EXCLUDED, on the record:** the original design's S0
smoke measured the d=6 superposed build's half-space maxima
at sep 3.60, not 6 — the two lumps (R_rms ≈ 3.5) overlap into
one structure at build level, identically in the unmodified
parent. That overlap is geometry, not transient: relaxed
profiles centred 6 apart present the same merged build, so a
"settled d=6" would measure a merged configuration, not an
inner-wall pair state. Consequence, stated plainly: the
original design's CONFIRMED clause D(6) ≥ D(7) + 3 (the wall)
is **not carried** into this design and cannot be issued by
it; §6's verdicts are this experiment's own. If §6 returns
SETTLED, a wall test at a separation whose build presents two
lumps is a separate future registration, not a gap in this
one. No curve set is registered (the original's was
descriptive only; this design spends its sessions on the
verdict set).

---

## 3. The settle criterion (PRE-STATED; successor calibration)

Applied identically online (driver stopping rule) and in
analysis (re-derived from the printed rows, §3.3 of the
original design carried over: a driver/analysis t_s mismatch
invalidates the run, recorded verbatim). The candidate settle
time t_s is the **first** diagnostic time with **50 ≤ t_s ≤
175** at which all four conditions hold over the trailing
window W = [t_s − 25, t_s] (11 prints at the 2.5 cadence):

- **(S1) Energy stationarity (RECALIBRATED):** the
  least-squares slope of E_m over W satisfies **|slope| ≤
  0.03 per time unit** AND the E_m range over W is ≤ **2.0**.
  *Calibration, from the record:* the original legs' trailing
  windows imply late slopes of ≈1.1–2.3/t (§1 table) — this
  bar is 37–77× tighter than what unsettled pairs actually
  showed, so it cannot be met by a pair still shedding like
  the originals. In the other direction, the settled GR
  single ball's whole-box slope averaged −0.0143/t over
  t=100 *including* its transient (V3): a pair of relaxed
  lumps near equilibrium is not required to be quieter than
  ~2× one lump's transient-inclusive average. The added
  range clause (≤ 2.0 across W, the original design's V-v
  measurement-quality bar applied to the settle window as
  well) closes the sawtooth loophole: a window can have zero
  mean slope while wandering, and such a window does not
  settle anything. At the bar, E_m drifts ≤ 0.75 across W —
  one quarter of the 3-unit verdict scale (§5).
- **(S2) Peak stability (unchanged):** each half-space peak
  amplitude within **±2%** of its W-mean at every print in W.
- **(S3) Separation stability (unchanged):** |sep(t) −
  sep(t_s − 25)| ≤ **0.6** at every print in W.
- **(S4) Constraints (unchanged):** H/maxrho and M/maxrho
  < **1e-2** at every print in W.

**Measurement (unchanged):** the measurement window is
M = [t_s, t_s + 25]; **E_settled(d) = arithmetic mean of E_m
over the prints of M**, whole-box E mean over M reported
alongside. A run whose rule never fires by t_s = 175 ends at
the T=200 hard stop: **NO SETTLED STATE** for that separation,
full print record preserved.

**Validity gates (carried verbatim from the original §5):**
(V-i) no NaN at any print (NaN → INVALID); (V-ii) constraint
validity — H_L2, M_L2, GamC finite, H/maxrho and M/maxrho
< 1e-2 at every print, growth of each ratio over the final
half of the used prints ≤ ×5 (breach → constraint-invalid);
(V-iii) settled structure over M — both peak amps ≥ 0.638,
|cen_z| < 0.5, sep within **1.0** of the run's own t=0
measured sep (failure → **NO SETTLED TWO-BALL STATE**, with
the structural outcome stated from the prints: merged /
peaks lost / separation drifted); (V-iv) masked charge
bookkeeping reported, with the >25% bulk-compromised flag
(reporting only); (V-v) E_m range over M ≤ **2.0**, else
**POORLY SETTLED — no settled value**. There is no scored
drift test (the original §5 reasoning stands).

---

## 4. Gates before and inside each leg notebook (pre-stated)

Per leg notebook, in order; a failed gate stops the notebook
and nothing downstream runs.

- **(G1) Static pair-build reproduction (control):** the
  successor driver with NO profile table, build-only at this
  leg's d, must reproduce the recorded settled-driver S0
  build to |ΔE| ≤ 0.1 — **398.4727 (d=7), 400.5161 (d=7.5),
  400.2771 (d=14)** — and H/maxrho < 1e-2 (D10 ceiling).
  This proves the copy's build path is the settled driver's.
- **(G2) Single-lump reproduction (control):** the successor
  driver, d=0, static profiles, build-only: t=0 whole-box
  **E = 196.001 ± 0.1** and **Q = 202.81** within the recorded
  3% band — the frozen G=0.001 single-ball reference (status
  file, V3 lineage). (If the L=15 build print departs from
  196.001 by more than 0.1 while G1 passes exactly, the
  departure is recorded and the launcher rules before any
  leg proceeds — the value is not silently re-targeted.)
- **(G3) RELAX GATE** (§2.2) on Stage R's trailing window.
- **(G4) Rebuild check** (§2.3): d=0 build from the extracted
  table within 1.0 of the relaxed state's E.
- **(G5) Relaxed pair build:** the leg's own t=0 print with
  the table loaded must satisfy the D10 ceiling
  (H/maxrho < 1e-2), else **BLOCKED-BY-CONSTRUCTION**,
  recorded, no evolution. The relaxed build's t=0 E is
  printed beside the static build's (G1) value — the
  difference is the measured construction content the
  relaxation removed, reported as a headline diagnostic.

The original §4 peak/amp/charge bands are printed as reported
checks only, exactly as the settled package's launcher
resolution recorded (the registered builds themselves depart
from several bands, identically in the parent; build
reproduction + D10 are the gating checks).

---

## 5. Statistic and scale

For each core separation with a settled value,
**D(d) = E_settled(d) − E_settled(14)** (masked accounting),
D(14) ≡ 0. The scale for reading D is the original design's
**3 units** (its §6.2 basis: ≈2× the GR single-ball t=100
drift of 1.43, retained unchanged — decision S-D6 of the
original design carries over: the scale is tied to the
measure, not the protocol). The whole-box settled means
yield the secondary D_wb(7.5); the original §6.5
accounting-disagreement rule carries over to the §6 reading:
if sign(D_wb(7.5)) ≠ sign(D(7.5)), the D reading is reported
as accounting-disputed, in those words.

## 6. Verdict bars (PRE-STATED — written before any run)

Judged per leg first (a leg SUCCEEDS iff the §3 criterion
fires, its measurement window closes, and all §3 validity
gates pass, yielding a quotable E_settled), then for the
experiment:

- **SETTLED** — all three core legs (7, 7.5, 14) SUCCEED.
  The settled GR pair energies are quotable:
  E_settled(7), E_settled(7.5), E_settled(14), and the GR
  binding measure D(7), D(7.5) against the settled reference.
  The D reading is reported against the §5 scale in exactly
  one of these registered forms: **both D(7) ≤ −3 and
  D(7.5) ≤ −3** → "a settled GR well at the dip distances,
  at the registered scale"; **both ≥ 0** → "settled states
  exist; no GR well at the registered scale"; **otherwise**
  → "settled states exist; the D values fall between the
  registered markers" (with the §5 accounting-disagreement
  rider applied if it triggers). A SETTLED verdict does not
  resurrect the original test (its UNCLEAR stands), does not
  issue the original §6.3 CONFIRMED (the wall clause is not
  registered here, §2.5), and does not alter the build-level
  NOT CONFIRMED.
- **NOT SETTLED** — any core leg reaches the T=200 hard stop
  with settle_t_s=NONE, or returns NO SETTLED TWO-BALL STATE
  or POORLY SETTLED, under the pre-relaxed construction.
  **Consequence (the accepted hard stop): the settled line
  CLOSES permanently.** GR pair binding is recorded as
  UNMEASURED — the flat dip remains confirmed in flat space;
  its GR settled analogue was tested twice (superposed
  builds; pre-relaxed builds) and no settled GR pair state
  was obtained either time. No third settled attempt is
  registered, designed, or launched. Remaining legs after a
  NOT SETTLED leg need not run.
- **UNCLEAR** — ONLY for numerical/procedural failure, from
  this closed list: a NaN-invalidated leg (V-i); a
  constraint-invalid leg (V-ii); a driver/analysis t_s
  mismatch; a RELAX GATE failure (the single lump itself did
  not quiet — the construction premise failed before
  pairing); a rebuild-check failure (G4); a
  BLOCKED-BY-CONSTRUCTION relaxed build (G5). Each UNCLEAR
  names its cause. There is no other route to UNCLEAR in
  this design: in particular, mixed D values are a SETTLED
  outcome with a between-markers reading, never UNCLEAR.

## 7. Run table, compute estimate, queue placement

Rate (measured): 9.9 s/step at n=101 home-VM; Kaggle rate
unmeasured (labelled estimate: comparable or better). Steps
at dt=0.075: Stage R T=100 → 1333 steps ≈ 3.7 h; Stage P
ends 25 t after t_s (earliest end t=75 ≈ 2.8 h; worst case
T=200 → 2667 steps ≈ 7.3 h). Extraction: minutes. Session
total per leg ≈ **6.5 h expected, ≈11 h worst case** —
inside Kaggle's 12-h session cap with the gate smokes
(build-only, minutes each) included. One separation per
"Save & Run All" session, as with the settled package.

| # | Notebook | Content | Est. wall-clock |
|---|---|---|---|
| R1 | settled2-d7-kaggle.ipynb | G1/G2 gates → Stage R → Stage X → G4/G5 → Stage P at d=7 | ≈6.5 h (11 h worst) |
| R2 | settled2-d7.5-kaggle.ipynb | same, d=7.5 | ≈6.5 h (11 h worst) |
| R3 | settled2-d14-kaggle.ipynb | same, d=14 (reference) | ≈6.5 h (11 h worst) |

**Queue placement:** physics slot 1, in queue order behind
settled d=6 (item 11, RUNNING at registration; its outcome
cannot change the original test's UNCLEAR and does not gate
this experiment). Within the experiment: R1 → R2 → R3, with
the §6 early-stop rule (a NOT SETTLED leg closes the test;
later legs need not launch). The original settled test's
curve set is not revived.

## 8. Scope limits and risks (stated plainly)

- **What pre-relaxation does and does not remove.** It
  removes each lump's individual build transient (the V3
  single shed 1.43 E over 100 t) and replaces the static
  profile with the lump's dynamical attractor shape, in the
  evolution gauge. It does NOT solve the two-body constraints:
  the superposition common-mode content (+8.3…+8.5 at build
  in the original measure) is still present in the relaxed
  build — G5 prints exactly how much of it the relaxation
  removed, and if that number is ~0 the premise is measured,
  not assumed. The D10 ceiling and §3(V-ii) bound how wrong
  the data can be while still judged. Pair dynamics (cause
  (b), §1) are untouched by construction — deliberately:
  they are the physics being asked about.
- **The relaxed lump is a slightly different lump.** It shed
  energy; its measured w_rel and profiles are its own. The
  frozen model (m, λ, γ) is unchanged; ω is a state
  parameter, and the settled state's ω is reported, not
  assumed to be 0.85/0.8370.
- **Radial extraction** averages over directions: any
  non-sphericity the lump developed is averaged out and its
  size reported (cross-direction spread print, §2.3). A lump
  that relaxed into a strongly non-spherical state would show
  there first.
- **Single resolution** (dx=0.30), G=0.001 only, this frozen
  model only — the original design's §9 framing carries
  over. No statement about nature: SPARC contact is a
  separate step, and this experiment's outcome cannot affect
  the SPARC Route A verdict (separate, mass-floor driven).
- **Feeds:** Paper 5 §5.3/§6 (the successor's record is the
  settled line's last word, either way) and the true-bound
  register (a SETTLED outcome is the first candidate GR pair
  entry; a NOT SETTLED outcome records GR pair binding as
  unmeasured).

## Appendix — record values this design rests on

- Flat dip (Tier 3 results, E0 set, threshold 673.581):
  d=6 +4.79; 6.5 −14.39; 7 −21.17; 7.5 −21.06; 8 −17.95;
  9 −10.57; 10 −5.57; 14 −0.58.
- Settled test (results file, authoritative harvests):
  d=14 COMPLETE NO SETTLED STATE (13335.8s; trailing E_m
  mean 366.3600, range 27.6263; final sep 9.00 vs build
  13.80); d=7 COMPLETE NO SETTLED STATE (13307.4s; trailing
  E_m mean 319.2999, range 56.6159); d=7.5 COMPLETE NO
  SETTLED STATE (23457.5s; trailing E_m mean 332.5799, range
  32.2317). All T3DS FINAL t=200.03 settle_t_s=NONE.
- Settled S0 builds (settled driver, T=0, L=15): d=7.5
  E=400.5161 (peaks ∓3.60, amps 1.0899, Q ±205.2654,
  H/maxrho 2.058e-04); d=14 E=400.2771 (∓6.90, 1.0634,
  ±207.4117, 8.713e-05); d=7 E=398.4727 (∓3.00, 1.1033,
  ±203.3218, 2.550e-04); d=6 E=393.5427 (maxima at sep 3.60,
  1.1655, ±196.6383 — charge −3.04%, outside the 3% band by
  0.09; H/maxrho 3.688e-04).
- GR single ball (status file, V3): t=0 E=196.001,
  Q=202.81, w_phys=0.8370; t=100 E=194.571 (shed 1.43;
  average slope −0.0143/t).
- GR build inflation (Tier 3 design §1): pair builds
  400.5161 (d=7.5) / 400.2771 (d=14) vs 2 × 196.001 =
  392.002 → +8.51 / +8.28 common-mode.
- Rate: 9.9 s/step at n=101 (L-scan); T=100 = 1333 steps
  ≈ 3.66 h; T=200 = 2667 steps ≈ 7.3 h.
