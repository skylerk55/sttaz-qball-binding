# Phase B2nbopt gate + production results — CURRENT STATE (updated Oct 26, 2026)

**Current headline: GATE PASSED (Oct 26, 2026, orders 4.37 / 3.00 / 3.80,
all >= 1.5 — the Oct 25 "FAIL" below was a test-harness Gamma-index bug,
proven and fixed; the optimized module was never wrong). V3 gate legs
PASSED at t=10 and at t=100 for both G=0.001 and G=0.005 (see the
appended PASS sections at the end of this file). Next chain step: V4
flat Step 7 reproduction. Sections 1–7 below are the Oct 25, 2026
historical record of the original (harness-bug) gate attempt, kept
verbatim for provenance.**

## 1. Gate (a): V2 gauge wave, optimized code — FAIL (substance)

Optimized code, cubic grids (the opt module is cubic-only), harmonic
slicing, beta frozen, t=10:

| Resolution | Opt L2err gxx | Opt L2err alpha | Python reference (same grids) |
|---|---|---|---|
| nx=32 | **1.428e-02** | 5.559e-03 | 2.085e-05 / 1.103e-05 |
| nx=48 | not completed (killed when the gate failed) | — | 3.543e-06 (Python, (nx,8,8)) |
| nx=64 | not run | — | 1.494e-06 (Python, (nx,8,8)) |

Orders were therefore NOT measured for the optimized code; the failure
is the nx=32 absolute discrepancy itself: **685× the Python error on
identical grids, identical initial data, identical parameters** — and
the opt error (1.43e-02) exceeds the wave's own amplitude (~0.01), i.e.
the evolved solution is distorted by more than the signal. A code that
disagrees with the validated code by that much at long times cannot be
trusted to meet the V3 bars (0.1–2% matches), so proceeding to V3
would have been meaningless. No parameters were tuned.

## 2. Geometry ruled out (control experiment)

Python code itself, run on a cubic 32^3 grid
(`phaseB2_v2cubic.py`, same initial data and parameters), gives
**bit-identical** numbers to its (nx,8,8) run: gxx 2.085e-05, alpha
1.103e-05, max|gxx-H| 3.004e-05. The cubic-vs-(nx,8,8) grid difference
does NOT explain the opt discrepancy. (The cubic script's printed
"V2 VERDICT: PASS" is vacuous — single resolution, empty order loop —
and is not a verdict; only its error line counts.)

## 3. Short-time fidelity — exact (this is what makes the failure subtle)

Lockstep opt-vs-Python evolution, 32^3, same initial data:

| Steps | Worst relative opt-vs-Python diff | gxx L2err, both codes (vs correct time-shifted analytic) |
|---|---|---|
| 1 | 2.213e-16 | 3.471e-04 (wave-motion artifact of comparing at t=0 in the first diag; see note) |
| 10 | 5.449e-15 | 3.436e-03 (same artifact) |
| 100 | 8.786e-14 | 8.973e-03 (same artifact: at t=0.78 the wave has moved; the number equals the analytic wave-motion difference) |
| 200 | 1.39e-13 (fields 14/15/16) | 3.173e-04, identical for both codes (correct time-shifted analytic) |

Single-RHS fidelity was already exact (opt vs Python 4.163e-17). The
port is faithful at short times; the divergence develops later.

## 4. Long-time growth curve (opt only, 32^3, vs time-shifted analytic)

| Steps | t | gxx L2err (opt) | min det(gt) | max\|K\| | max\|At\| | max\|Gam\| |
|---|---|---|---|---|---|---|
| 200 | 1.56 | 3.173e-04 | 1.0000 | 3.163e-02 | 2.116e-02 | 4.194e-02 |
| 400 | 3.12 | 1.422e-03 | 1.0000 | 3.175e-02 | 2.127e-02 | 4.213e-02 |
| 800 | 6.25 | 5.644e-03 | 1.0000 | 3.241e-02 | 2.191e-02 | 4.208e-02 |
| 1280 | 10.00 | 1.428e-02 | 1.0000 | 3.334e-02 | 2.241e-02 | 4.189e-02 |

Shape: smooth growth (×4.5, then ×4.0, then ×2.5 per interval), fields
bounded, determinant exactly 1, everything finite — a bounded
distortion, NOT a blow-up or NaN. No sudden jump, no det<0 branch
event. The mechanism is NOT identified: candidate explanations
eliminated by the evidence are grid geometry (control above),
single-RHS error (exact), RK staging weights (1-step diff 2e-16 rules
out wrong weights), KO treatment (identical all-field KO in both
codes), and parallel races (all kernels partitioned without overlap
by inspection). What is still needed to identify it is the Fourier
mode structure of the opt-minus-Python difference field at t=10 —
the lockstep run that would have produced it was killed by a runtime
restart at 200 steps and was not relaunched (see §6).

## 5. Not run (blocked by the STOP rule)

- Gate (b) V3 t=0 match and gate (c) V3 t=10 match: NOT run.
- V3 G=0.001 / G=0.005 to t=100, V4, V5, V6, Phase B production: NOT run.
- No horizon claim is made anywhere.

## 6. Interruptions (for the record)

- The optimized V2 nx=48 leg was killed by this agent when the gate
  failed at nx=32, to free cores for diagnosis.
- The lockstep diagnostic to 1280 steps was killed by a runtime
  restart after its 200-step checkpoint; its 400/800/1280 checkpoints
  and the planned Fourier mode analysis were NOT obtained.
- The slow Python V3 run is DEAD (killed by an earlier runtime
  restart at t~19.9); it was not restarted and is not claimed alive.
- Nothing is currently running.

## 7. What remains / options for the parent

1. Debug the optimized code's long-time divergence (needs the
   opt-minus-Python difference field's mode structure at t=10;
   ~1 h for a fresh lockstep run, at restart risk), OR
2. Fall back to the validated Python code for V3/production
   (~9 h per t=100 run at 81^3, known-good V2), OR
3. Pause until the Oct 30 token reset and decide then.
The V3 driver for the optimized code (`phaseB2nbopt_v3.py`, initial
data/diagnostics/boundaries identical to `phaseB2_v3.py`) is written
and ready if option 1 succeeds, but must NOT be used for production
until the V2 gate passes.

## Files (all under ~/workspace/research/sttaz-v2/)

- Gate V2 script: `phaseB2nbopt_v2.py`; output: `phaseB2nbopt_v2_output.txt`
- Cubic control (Python): `phaseB2_v2cubic.py`; output: `phaseB2_v2cubic_output.txt`
- Lockstep diag (to 200 steps): `phaseB2nbopt_v2diag.py`; output: `phaseB2nbopt_v2diag_output.txt`
- Lockstep diag2 (killed at 200 steps): `phaseB2nbopt_v2diag2.py`; output: `phaseB2nbopt_v2diag2_output.txt`
- Opt-only trajectory: `phaseB2nbopt_v2traj.py`; output: `phaseB2nbopt_v2traj_output.txt`
- V3 driver (written, NOT run): `phaseB2nbopt_v3.py`
- Status: `phaseB2nbopt_status.md`
- Prior records: `phaseB2nbopt_results.md` (optimization), `phaseB2_results.md` (Python V2 pass)

## V3 t=100 G=0.001 (checkpointed driver) — PASS (Oct 26, 2026, ~10:35 AM CDT)
- Run: phaseB2nbopt_v3_ckpt.py 0.001 0.30 100, launched 08:52 CDT, DONE (checkpoint auto-removed on success; elapsed 6113 s).
- Final t=100.0: Q=201.15 (from 202.81, -0.82%), E=194.571, max|phi|=1.0631, alpha0=0.9074, m_axis(8,10,11)=0.1883/0.1895/0.1898 (flat), min(1-2m/r)=0.9230, H_L2=3.576e-04, M_L2=5.960e-05, GamC=5.291e-05.
- Driver: V3 VERDICT: PASS. Ball survived the full t=100 in full GR at G=0.001: no collapse (min_inv never near 0), no dispersal (max|phi| held at 1.063), mass profile flat. Small Q/E drift (-0.8%/-0.7%) tracked smoothly, constraint norms small and steady.
- Chain continuity: next step V3 G=0.005 t=100 launched immediately with the same checkpointed driver.

## V3 t=100 G=0.005 (checkpointed driver) — PASS (Oct 26, 2026, ~2:35 PM CDT)
- Run history: first launch died to a VM environment break (a deployment dropped numba/scipy from the system python); relaunched under the persistent venv (~/workspace/research/sttaz-v2/venv), then killed once by a runtime restart at ~step 700 (partial output preserved as phaseB2nbopt_v3_ckpt_G0005_t100_output_part1.txt); relaunched ~1:24 PM CDT and resumed from checkpoint to completion. Final elapsed 3522 s.
- Final t=100.0: Q=90.67 (from 90.80, -0.14%), E=93.878, max|phi|=1.0624, alpha0=0.6940, m_axis(8,10,11)=0.4241/0.4256/0.4262 (flat), min(1-2m/r)=0.7743, H_L2=8.247e-04, M_L2=1.317e-04, GamC=1.204e-04.
- Driver: V3 VERDICT: PASS. Ball survived the full t=100 in full GR at G=0.005: no collapse (min_inv unchanged from its t=0 value 0.7743, never near 0), no dispersal (max|phi| held at 1.062), mass profile flat, Q/E drift tiny (-0.14%/-0.13%) and smooth, constraint norms small and steady.
- Chain continuity: V3 gate legs now both PASSED at t=100 (G=0.001 and G=0.005). Next in the chain: V4 flat Step 7 reproduction — NOT launched here (the big-box fine-scan queue owns the machine); the 6-hourly queue-check cron advances the chain.

## V4 flat Step 7 reproduction (G=0, checkpointed driver) — LAUNCHED Oct 26, 2026, 21:46 UTC (verdict pending)
- Driver: phaseB2nbopt_v4_ckpt.py — copy of the validated phaseB2nbopt_v3_ckpt.py; byte-level diff = docstring, V4 checkpoint filenames, print labels, one diag0 line, and a G == 0.0 verdict branch on the Phase A design V4 bars (E within 2% of 337.36, Q within 2% of 365.45, drift <= 0.1% to t=100). Physics identical; validated modules untouched. Full record in phaseB2nbopt_status.md (V4 section). Authorization: Skyler's Oct 26 blanket approval for this chain section.
- Validation: t=0 exact-flat (Q=364.45, E=336.786, max|phi|=1.0633, w_phys=0.8501, alpha0=1.0000, GamC=0.000e+00 — PASS); kill/resume proven (a fresh T=10 was runtime-killed after its step-100 checkpoint, resumed to completion, and its final t=10 line is identical in every physics field to a fresh uninterrupted T=10). Recorded flag: T=10 drift Q 0.1814% / E 0.1375% already exceeds the design's <=0.1%-to-t=100 drift bar — the t=100 verdict is judged from the production run itself against the pre-stated bars; the bar has NOT been revised.
- Running: pid 2508, `./venv/bin/python phaseB2nbopt_v4_ckpt.py 0 0.30 100`, output phaseB2nbopt_v4_ckpt_t100_output.txt, checkpointed every 100 steps; launch verified (alive, FRESH START, t=0 line identical to validation). ETA ~23:35-23:50 UTC Oct 26 (estimate). Next after V4 is judged: V5 convergence -> V6 constraint monitoring -> Phase B production singles.

## V4 t=100 — VERDICT: FAIL (Oct 26, 2026, ~6:37 PM CDT, run DONE, elapsed 6036 s)
- Final t=100.0: Q=357.66, E=331.163, max|phi|=1.0630, alpha0=1.0000, m_axis=0.0000/0.0000/0.0000, min(1−2m/r)=1.0000, H_L2=3.095e-21, GamC=1.888e-20. The ball itself held (max|phi| 1.0633→1.0630, no dispersal, no collapse) — the failure is bookkeeping drift, not stability.
- Driver's printed bars: E=331.163 within 2% of 337.36: OK (−1.84%); Q=357.66 within 2% of 365.45: FAIL (−2.13%, misses the bar by ~0.13 points); drift Q=1.8644% / E=1.6696% vs ≤0.1%: FAIL.
- **V4 VERDICT: FAIL. STOP RULE APPLIED: the production chain HALTS here. V5 does NOT start.** Next step is the standard debug protocol (harness-vs-code-vs-bar): quantify the drift curve (roughly steady leak, ~0.19%/10t early, ~1.87% cumulative at t=100), test resolution dependence (short runs at finer dx), check boundary losses vs bulk dissipation, and compare against the original Step 7 run's own drift before any bar is questioned. Context: the V3 gravity runs drifted LESS (Q −0.82% at G=0.001, −0.14% at G=0.005 over the same t=100) — the flat G=0 case is the worst drifter in the family so far, which is itself a diagnostic clue.

## V4 FAIL — debug pass (Oct 26, 2026, diagnosis only; no bar revised, V4 FAIL stands as printed)

Protocol: harness-vs-code-vs-bar, as for the V2/V3 disputes. All runs below used `./venv/bin/python` from ~/workspace/research/sttaz-v2, one heavy job at a time. Experiment drivers: `phaseB2nbopt_v4dbg_ckpt.py` (byte-identical to `phaseB2nbopt_v4_ckpt.py` except checkpoint filenames carry a `v4dbg` prefix — diff-verified, 2 lines) and `phaseB2nbopt_v4dbg2_ckpt.py` (v4dbg + a memory-trim `del` of dead build temporaries + `v4dbg2` checkpoint prefix — diff-verified; physics untouched; validated modules `phaseB2nbopt_bssn.py` / `phaseB2_bssn.py` NOT modified by this pass).

### 1. Drift curve from the production t=100 output (phaseB2nbopt_v4_ckpt_t100_output.txt; Q0=364.45, E0=336.786)

| t | Q | cum. Q drift | E | cum. E drift |
|---|---|---|---|---|
| 0.0 | 364.45 | 0% | 336.786 | 0% |
| 10.0 | 363.79 | 0.181% | 336.323 | 0.138% |
| 19.9 | 362.87 | 0.434% | 335.594 | 0.354% |
| 29.9 | 362.40 | 0.563% | 335.053 | 0.515% |
| 39.9 | 361.78 | 0.733% | 334.635 | 0.639% |
| 49.9 | 360.85 | 0.988% | 333.844 | 0.874% |
| 59.8 | 360.47 | 1.092% | 333.409 | 1.003% |
| 69.8 | 359.75 | 1.290% | 332.925 | 1.147% |
| 79.8 | 358.89 | 1.526% | 332.146 | 1.378% |
| 89.8 | 358.54 | 1.622% | 331.781 | 1.486% |
| 99.8 | 357.70 | 1.852% | 331.198 | 1.659% |
| 100.0 | 357.66 | 1.864% | 331.163 | 1.670% |

Per-10t Q losses: 0.66, 0.92, 0.47, 0.62, 0.93, 0.38, 0.72, 0.86, 0.35, 0.88 (mean 0.68; first-half mean 0.72, second-half 0.64). Shape: **steady, roughly linear leak with an oscillation superposed — not accelerating, not decaying.**

Fine-grained early curve (new dx=0.30 debug run, diag every 2.5; output `phaseB2nbopt_v4dbg_dx030_T10_output.txt`): t=0 Q=364.45/E=336.786 → t≈2.5 Q=364.24 (−0.058%) / E=336.691 (−0.028%) → t≈5.0 Q=363.81 (−0.176%) / E=336.386 (−0.119%) → t≈7.4 Q=363.86 (−0.162%, Q ROSE +0.05 vs t=5) / E=336.309 (−0.142%) → t≈9.9 Q=363.80 (−0.178%) / E=336.328 (−0.136%, E rose +0.019) → t=10.0 Q=363.79 (−0.181%) / E=336.323 (−0.138%). The final line reproduces the validation T=10 exactly (Q=363.79, E=336.323). Shape in 0–10: **loss concentrated in the t≈2.5–5 window, then a partial recovery (Q is non-monotone) and a plateau** — a transient pulse plus breathing oscillation, not a monotone sink acting from t=0.

### 2. Resolution dependence (T=10, same driver family, G=0)

- dx=0.30 (production copy): drift Q=0.1814% / E=0.1375% (Q=363.79, E=336.323).
- dx=0.25 (run completed, 1649 s; output `phaseB2nbopt_v4dbg_dx025_T10_output.txt`): drift **Q=0.1819% / E=0.1376%** (Q=363.79, E=336.324). Every intermediate print matches dx=0.30 to ≤0.01 Q-units (t=2.5: 364.24 = 364.24; t=5: 363.81 = 363.81; t=7.5: 363.87 vs 363.86; t=10: 363.79 = 363.79). Measured convergence order of the drift: p = ln(0.1819/0.1814)/ln(0.30/0.25) ≈ **0.015 ≈ 0**. A KO-dissipation-dominated drift (p≈5) would have printed 0.073% at dx=0.25; 2nd-order truncation (p=2) 0.126%. Observed 0.182%. **The drift is resolution-independent: it is NOT bulk numerical dissipation (the KO term, eps=0.2, 6th-difference, phaseB2nbopt_bssn.py ko_kernel) and NOT evolution truncation error.**
- dx=0.20: **infeasible on this VM with this driver.** Two attempts, both SIGKILL (OOM) immediately after the t=0 line, during the first RK4 step: (a) the identical driver (`phaseB2nbopt_v4dbg_dx020_T10_output.txt` ends at the t=0 line; shell reported "Killed"); (b) the memory-trimmed copy v4dbg2 (same death after t=0). Arithmetic from code read: `NB.__init__` (phaseB2nbopt_bssn.py) allocates 425 full-grid buffers (D 51 + D1b 33 + D2 117 + k1–k4 112 + s2–s4 84 + out 28); at n=121 one buffer is 121³×8 B = 14.17 MB → workspace ≈ 6.0 GB, before driver state and per-step temporaries, on a 7.9 GB no-swap VM. The trim freed ~38 build arrays (~0.54 GB at n=121) — not enough. Trim control: v4dbg2 at dx=0.30 reproduced the untrimmed driver print-for-print at every diagnostic (final Q=363.79, E=336.323, drift 0.1814%/0.1375%, H_L2 digits identical), so the trim is physics-transparent and the dx=0.20 failure is memory, not physics.
- dx=0.15: **infeasible, one attempt made.** Killed during setup after the build line (n=161), before the t=0 diagnostics. NB workspace alone would be 425 × 33.4 MB ≈ 14.2 GB > total RAM (7.9 GB).
- t=0 diagnostic consistency: Q0 printed 364.45 at dx=0.30, 0.25 and 0.20 (E0 336.786 / 336.787 / 336.788) — the diagnostic does not manufacture the drift; the loss is in the evolved state / what leaves the box.

### 3. Boundary treatment and the diagnostics (code read, no code changed)

- The driver evolves non-periodically (`nb.rk4_step(..., periodic=False, ...)`) and after EVERY step calls `apply_boundaries` (phaseB2_bssn.py, line 442), which applies to ALL 28 variables: (i) a **sponge** for r > L−3 = 9 — relaxation toward the t=0 state, u → u0 + (u−u0)·exp(−σ·dt), σ ramping quadratically to σ_max=3.0 at the boundary; (ii) an **axis-aligned Sommerfeld outgoing condition** on the six faces (speed 1) plus a (u−u0)/r decay term. The function's own docstring: design §1.5 mandates Sommerfeld + sponge; "the reflecting box is banned."
- The diagnostics (`charge_energy`, phaseB2_bssn.py line 613) are **whole-box Riemann-sum volume integrals including the sponge shell**: Q = 2Σ√γ(φ₁Π₂−φ₂Π₁)dx³, E = Σ√γ ρ dx³ (at G=0, χ=1 ⇒ √γ=1). Any charge/energy that propagates into r > 9 and is absorbed by the sponge/Sommerfeld registers as drift. The diagnostics cannot distinguish "still in the box" from "left the box" — by construction they measure what remains.
- Timing consistency: the fine curve's loss window (t≈2.5–7.5) matches a pulse shed by the interpolated initial data travelling at speed 1 from the ball (R_rms 3.53, tail to r≈5) into the sponge (r≥9); the continuing steady loss to t=100 matches ongoing breathing radiation being absorbed instead of reflected. The Q non-monotonicity at t≈7.4 (+0.05 recovery) confirms an oscillatory (breathing) component in the exchange.

### 4. Comparison with the original Step 7 flat run

- `step7_3d.py` / `step7_3d_output.txt`: SAME ±12 box, SAME dx=0.30, SAME ω=0.85 ball, t=100, but leapfrog scalar evolution with **reflecting φ=0 faces** and Simpson-rule integrals. Printed: t=100 E=337.37, Q=365.45; SUMMARY drift E=0.006% / Q=0.003% ((max−min)/initial over t=100). Q at t=50/75/100 = 365.46/365.45/365.45 — no leak at all.
- But the comparison cuts the other way than it first appears: Step 7's reflecting faces trap ALL radiated content inside the box and inside its integrals, so its near-zero drift shows a closed box conserves its integrals — it does NOT show the ball emits nothing. V4's design-mandated open boundary guarantees that whatever the ball sheds (initial transient + breathing radiation) leaves the measured integrals. A ≤0.1%-to-t=100 drift bar is a closed-box number; applied to an open-box run it fails by construction at the observed ~1.9% level. **Bar-vs-design mismatch, stated with numbers; the bar is NOT revised here.**
- Decomposition of the Q target miss: the V4 bars judge the final Q against Step 7's 365.45, but V4's own build starts at Q0=364.45 — a −1.00 (−0.27%) offset already present at t=0 (profile interpolation onto the grid + Riemann-sum vs Simpson quadrature). Of the final −2.13% vs target: ≈0.27 points is build/quadrature offset, ≈1.86 points is evolution drift. (E likewise starts −0.17% from its 337.36 target at t=0: 336.786.)

### 5. Why does G=0 drift MORE than the V3 gravity runs?

Same driver family, same box/boundary, same dx=0.30; printed t=100 Q drifts: G=0.005 → −0.14%, G=0.001 → −0.82%, G=0 → −1.86%. **Monotone in G: less gravity, more drift.** Printed build facts that differ: w_phys (G=0: 0.8501; G=0.001: 0.8370) and the dressed balls are different, more compact objects (Q0 = 202.81 at G=0.001, 90.80 at G=0.005, vs 364.45 at G=0) held by their own potential well — less breathing radiation reaching r=9. At G=0 the geometry sector is exactly inert (alpha0 = alpha_min = 1.0000 and H_L2 ≈ 3.1e-21 at every printed diagnostic, vs H_L2=3.576e-04 at G=0.001): it is a pure scalar evolution in an open box, the configuration in this family with the freest radiation escape. A second, unseparated contributor may be a larger initial transient from the G=0 interpolation route (CubicSpline of the BVP chain solution) vs the dressed builds. The ordering is a printed fact; the split between these two contributors is not separated by these runs.

### Classified verdict: BAR (bar/design mismatch) — evolution and harness cleared; one sub-question still open

- **Harness: cleared.** The production prints reproduce exactly under an independent run of a checkpoint-renamed copy, under a control copy at a second resolution, and the t=0 state matches the design's exact-flat targets. Kill/resume already proven.
- **Code (bulk evolution): cleared of the dissipation charge.** Measured convergence order of the t=10 drift between dx=0.30 and 0.25 is ≈0 (0.1814% → 0.1819%); KO dissipation and truncation error are excluded as the drift's origin at that precision. Ball integrity held throughout the t=100 run (max|phi| 1.0633→1.0630, constraints ~1e-21, steady).
- **Bar: the failure originates here.** The ≤0.1% drift bar (and the Q-within-2% bar that silently includes a −0.27% t=0 build offset) was calibrated on the reflecting-box Step 7 code, whose volume integrals cannot lose flux. The Phase A design simultaneously mandated an open (Sommerfeld + sponge) boundary, whose whole-box integrals MUST register absorbed radiation as drift. The measured drift (1.86% over t=100, steady, oscillation-modulated, resolution-independent) is the expected bookkeeping of that design, not a code defect.
- **Still open (one sub-question):** the split of the boundary flux into (a) the initial-data transient, (b) continuous breathing radiation, and (c) any direct sponge absorption of the ball's tail at r>9. A single L-scan at fixed dx (e.g. L=18: sponge onset moves to r=15, pulse arrival and tail overlap change predictably) would split them. NOT run in this pass (diagnosis scope) and NOT required for the classification above.
- No verdict bar was changed. V4 VERDICT: FAIL stands as printed. Per the stop rule, V5 was NOT launched by this pass.

Debug artifacts: `phaseB2nbopt_v4dbg_ckpt.py`, `phaseB2nbopt_v4dbg2_ckpt.py` (experiment copies; originals untouched); outputs `phaseB2nbopt_v4dbg_dx030_T10_output.txt`, `phaseB2nbopt_v4dbg_dx025_T10_output.txt`, `phaseB2nbopt_v4dbg_dx020_T10_output.txt` (OOM), `phaseB2nbopt_v4dbg2_dx030_T10_output.txt` (control), `phaseB2nbopt_v4dbg2_dx020_T10_output.txt` (OOM), `phaseB2nbopt_v4dbg_dx015_T10_attempt_output.txt` (OOM).

## V4 criterion revision (Skyler-approved Oct 26, 2026) — L-scan result and V4 re-judgement (executed Oct 27, 2026)

Authorization: Skyler's options tap Oct 26, 2026, ~7:48 PM CDT — "Run the bigger-box test, then re-judge V4 with corrected bookkeeping" — under the condition recorded with that decision (criterion revision recorded openly BEFORE re-judging; original FAIL preserved; if re-judged PASS, the chain resumes at V5 under the existing blanket approval), and the strengthened overnight physics authorization (Oct 26, 2026, ~7:53–7:54 PM CDT). **The original V4 bars and the V4 VERDICT: FAIL printed by the L=12 production run stand unaltered in the sections above. This section does not edit them; it records a corrected criterion and a separate re-judgement under it.**

### The original criterion and its result (preserved)
Phase A design bars, applied to the L=12 production run (sponge onset r=9): E within 2% of 337.36; Q within 2% of 365.45; whole-box Q and E drift vs t=0 ≤ 0.1% to t=100. Printed result: E OK (−1.84%), Q FAIL (−2.13%), drift FAIL (Q 1.8644% / E 1.6696%) → **V4 VERDICT: FAIL**.

### Why the whole-box drift bar is not a property of the ball (debug pass + this L-scan)
- The drift is resolution-independent (debug: dx=0.25 vs 0.30, measured order ≈0) — not bulk numerical dissipation or truncation error.
- The drift is box-dependent (this L-scan, same dx=0.30, same ball, same boundary family): whole-box t=100 drift falls from Q 1.8644% / E 1.6696% at L=12 to Q 0.0840% / E 0.0754% at L=15 — a factor ≈22 — while the ball region's own emission (below) is 0.0746% / 0.0676%.
- The ≤0.1% figure traces to the reflecting-box Step 7 code, whose volume integrals cannot lose flux by construction. The design (§1.5) mandates the opposite boundary (Sommerfeld + sponge).

### Corrected open-box criterion for V4 (recorded before re-judging)
Applied to a run of the design family (Sommerfeld + sponge) at dx=0.30 in a box whose sponge does not overlap the ball's tail region (demonstrated below: L=15, sponge onset r=12):
1. **Ball-region conservation:** Q and E integrated over the interior sphere r ≤ 9 (the region inside the original design's sponge onset) each drift ≤ 0.1% from their own t=0 values by t=100.
2. **Ball-region totals vs the Step 7 targets:** interior Q within 2% of 365.45 and interior E within 2% of 337.36 at t=100. Stated build offsets: the whole-box t=0 build sits −0.27% (Q) / −0.17% (E) from the targets (profile interpolation + Riemann-sum vs Simpson quadrature — the offset identified in the debug pass); the interior t=0 values sit −0.42% (Q) / −0.37% (E) from the targets because the build places Q=0.55 / E=0.69 (0.15% / 0.20% of the totals) outside r=9.
3. **Reported, not scored:** whole-box Q/E and whole-box drift (a property of the box at fixed t — measured 22× variation between L=12 and L=15), and ball integrity (max|phi|, constraint norms).

### L-scan run (the evidence)
- **Feasibility first:** NB workspace = 425 buffers × 101³ × 8 B = 3.50 GB at n=101 (L=15, dx=0.30) — predicted before launch; observed process RSS 4.25–4.34 GB on the 7.9 GB no-swap VM. (The debug pass's dx=0.20 / n=121 case needs 6.0 GB of workspace alone and remains infeasible here.) A T=0.15 smoke run and a T=3 probe validated the driver, the t=0 line, and the settled rate (≈9.7–9.9 s/step at n=101) before the production launch.
- **Driver:** `phaseB2nbopt_v4lscan_ckpt.py` — copy of the debug pass's memory-trimmed `phaseB2nbopt_v4dbg2_ckpt.py` (itself control-validated print-for-print identical to the production `phaseB2nbopt_v4_ckpt.py` at dx=0.30). Byte-diff vs the production V4 driver, in full: the v4dbg2 memory trim (dead build temporaries deleted; debug-recorded); docstring; imports add `matter, unpack` (read-only); L becomes CLI arg 5 (default 12.0); checkpoint filenames carry a `v4lscan` prefix and the L value, and L is stored in / checked from the checkpoint; print labels V4Lopt/V4L; one added diagnostic block computing Qin/Ein over r ≤ 9 from the SAME pointwise integrands as `charge_energy` (self-check at t=0: unmasked masked-integrand sums Q=364.4566, E=336.7905 — identical to `charge_energy` to all printed digits; mask partitions the grid, Qin + Qshell = whole-box Q by construction); the G==0 final block prints the ORIGINAL bars against the whole-box values as a REFERENCE line plus an interior line and prints NO verdict; checkpoint cadence 100 → 50 steps (execution change after run 1's kill, below). Physics/build/gauge/boundary/evolution code paths identical. Validated modules `phaseB2nbopt_bssn.py` / `phaseB2_bssn.py` NOT modified.
- **Execution history (two runtime kills, both recovered):** Run 1 launched Oct 27, 2026, 01:00:42 UTC; killed after its t=5.0 print (last file write 01:10:39 UTC), before the first step-100 checkpoint, when the launching exec session was torn down (no traceback in the output; output preserved as `phaseB2nbopt_v4lscan_L15_t100_run1_killed_output.txt`; its t=2.5 / t=5.0 prints are identical to run 2's). Cadence then raised to every 50 steps. Run 2 launched ~01:17 UTC detached (setsid, pid 1804); killed after checkpoint step 800 and the t=61.9 print (checkpoint file mtime 03:25 UTC); partial output preserved as `phaseB2nbopt_v4lscan_L15_t100_part1_output.txt`. Relaunched ~03:33 UTC (pid 1649): printed "RESUMED from checkpoint step 800 (t=60.00)", ran to t=100 (part-2 elapsed 5195 s; DONE; checkpoint auto-removed). Resume verification: the resumed run's t=61.9 diagnostic line is identical to part 1's in every printed field. Canonical merged output: `phaseB2nbopt_v4lscan_L15_t100_output.txt` (part1 + part2). Total evolution wall-clock 7998 + 5195 = 13,193 s.
- **t=0 (validated before the run proceeded):** whole-box Q=364.4566, E=336.7905, max|phi|=1.0633, w_phys=0.8501, alpha0=1.0000, GamC=0.000e+00 — the V4 targets (the whole-box values sit +0.007/+0.005 above the L=12 build's 364.45/336.786 because the larger cube contains more of the tail; interior Qin=363.9063, Ein=336.1054; shell r>9 content Q=0.5503, E=0.6851).

### L-scan results (t=100, G=0, dx=0.30, L=15; L=12 production run alongside)

| quantity | L=12 (production) | L=15 (L-scan) |
|---|---|---|
| whole-box Q | 357.66 (drift 1.8644%) | 364.15 (drift **0.0840%**) |
| whole-box E | 331.163 (drift 1.6696%) | 336.537 (drift **0.0754%**) |
| whole-box Q vs 365.45 | −2.13% | −0.36% |
| whole-box E vs 337.36 | −1.84% | −0.24% |
| interior (r≤9) Q | not measured | 363.63 (drift **0.0746%**; vs target −0.50%) |
| interior (r≤9) E | not measured | 335.878 (drift **0.0676%**; vs target −0.44%) |
| max\|phi\| | 1.0633 → 1.0630 | 1.0633 → 1.0633 |
| H_L2 / GamC at t=100 | 3.1e-21 / 1.9e-20 | 2.0e-21 / 1.5e-20 |

Note: the L=15 run passes even the ORIGINAL bars on its whole-box values (driver's reference line: E OK, Q OK, drift OK) — the corrected bookkeeping is confirmed by two independent accountings (interior integrals, and whole-box integrals in the bigger box).

### The loss split (the debug pass's open sub-question, now measured)
Reservoir accounting at L=15 (each run's loss measured from its own t=0): whole-box ΔQ = −0.31, ΔE = −0.25; interior ΔQ = −0.27, ΔE = −0.23; shell (r>9) content 0.5503 → 0.52 (ΔQ ≈ −0.03), and Δwhole = Δinterior + Δshell within print rounding. Against L=12's whole-box loss (ΔQ = −6.79, ΔE = −5.62):
- **Box-configuration component: ΔQ = 6.49 of 6.79 (95.5%); ΔE = 5.37 of 5.62 (95.5%).** This charge did not leave the physical system: with the sponge at r=12 instead of r=9, it is still inside the box at t=100. In drift points: 1.7804 of L=12's 1.8644 Q points (1.5942 of 1.6696 E points).
- **Onset:** L=12's whole-box had lost 0.21 by t≈2.5 and 0.64 by t≈5 (debug fine curve — the pulse arriving at the r=9 sponge). At L=15 the whole box had lost 0.007 by t=2.5 and 0.027 by t=5.0, and the interior ≈0.00 by t=5 (Ein rose +0.005). No pulse-loss window appears at the shifted arrival time either; the residual decline is gradual at all times.
- **(a) Initial transient:** the pulse shed by the interpolated initial data is real, but in L=15 it transits the shell without being booked as loss (shell prints 0.54 / 0.52 / 0.50 at t=2.5 / 5.0 / 9.9). Its absorption in L=12 is part of the box-configuration component above; the ball region's own net loss during t=0–10 at L=15 is ≈0 (Qin 363.9063 → 363.92, including a +0.02 excursion at t=7.4 — breathing return).
- **(b) Continuous breathing radiation (genuine emission by the ball region):** the L=15 interior loss, ΔQ = 0.27 / ΔE = 0.23 over t=100 (drift 0.0746% / 0.0676%), accruing at a roughly steady ≈0.003 Q per unit time after t≈10 (interval losses from the prints: t=10–30: 0.08; t=30–62: 0.11; t=62–100: 0.10). This is the only component that is a property of the ball + initial data rather than of the box.
- **(c) Sponge sink action:** the remainder of the box-configuration component — content absorbed by the r>9 sponge in L=12 (shell-resident tail/pulse content, plus any sink-fed extraction through the shell). The sub-split between direct shell absorption and sink-enhanced extraction is not separated by these two runs; both are boundary effects, and the L=12 curve's steady ~0.68/10t loss rate against a measured free-emission rate of ~0.003/t (0.03/10t) excludes a ball-intrinsic explanation of the L=12 drift.

### V4 re-judgement under the corrected criterion
1. Ball-region conservation: interior drift Q = 0.0746% ≤ 0.1% **OK**; E = 0.0676% ≤ 0.1% **OK**.
2. Ball-region totals vs targets: interior Q = 363.63 vs 365.45 → −0.50% **OK** (within 2%); interior E = 335.878 vs 337.36 → −0.44% **OK**.
3. Reported alongside: whole-box drift Q 0.0840% / E 0.0754%; whole-box vs targets −0.36% / −0.24%; max|phi| 1.0633 → 1.0633; constraints at roundoff throughout.

**V4 RE-JUDGED: PASS** — under the corrected open-box criterion recorded above. The original **V4 VERDICT: FAIL** (L=12, original bars) remains in the record; both judgements stand, each under its stated criterion, and the L=12 whole-box drift is now a measured boundary-bookkeeping quantity (box-configuration component 95.5% of it), not a ball instability. Per the condition attached to Skyler's Oct 26 approval, the production chain may resume at V5. (No V5 or production run was launched by this pass.)

Artifacts: `phaseB2nbopt_v4lscan_ckpt.py` (driver), `phaseB2nbopt_v4lscan_L15_t100_output.txt` (canonical merged output), `phaseB2nbopt_v4lscan_L15_t100_part1_output.txt`, `phaseB2nbopt_v4lscan_L15_t100_part2_output.txt`, `phaseB2nbopt_v4lscan_L15_t100_run1_killed_output.txt`, `phaseB2nbopt_v4lscan_L15_T3_probe_output.txt`.

## V5 convergence — DESIGN recorded BEFORE running (Oct 27, 2026, overnight chain worker)

- **Original design intent:** "V5 three-resolution convergence" (phaseB_results.md), specified at dx 0.20/0.15 (phaseB2_results.md §2). Both INFEASIBLE on this VM (measured OOM in the V4 debug pass: NB workspace 425 buffers = 6.0 GB at n=121, 14.2 GB at n=161; 7.9 GB RAM, no swap). This adaptation is recorded openly before any V5 run.
- **Question:** is the corrected V4 bookkeeping (interior r≤9 accounting, L=15 open box) resolution-robust? The V4 debug showed the L=12 whole-box drift was resolution-INDEPENDENT (order ≈0) — boundary bookkeeping. The interior quantities are claimed to be properties of the ball; V5 tests whether they converge with dx, order estimated from the runs themselves.
- **Design:** flat G=0; validated driver `phaseB2nbopt_v4lscan_ckpt.py` unchanged; L=15 (sponge onset r=12); T=100; diag every 2.5; checkpoint every 50 steps; detached, one heavy job at a time. Resolutions **dx = 0.50 (n=61), 0.375 (n=81), 0.30 (n=101)** — the spacings that divide the 30-wide box exactly (n = round(2L/dx)+1 makes the grid spacing exactly the requested dx). The dx=0.30 leg is the completed L-scan run (same driver/box/diagnostics; it is the third leg, not re-run). New runs: dx=0.375, then dx=0.50. NB workspace 1.81 GB (n=81) / 0.77 GB (n=61); the n=101 leg observed RSS 4.3 GB — feasible.
- **Scope, stated plainly:** the ladder approaches dx=0.30 from the COARSE side (fine side memory-blocked) — the order estimate is a coarse-side estimate; Richardson extrapolations carry that caveat. Flat G=0 because (i) V4's question was flat-space bookkeeping and the certified quantities are flat-sector; (ii) GR-sector convergence evidence already exists (gate (a) orders 4.37/3.00/3.80 vs ≥1.5 bar; V3 t=100 legs at two G); (iii) a GR ladder finer than 0.30 hits the same n=121 wall. **Cannot support:** new GR convergence-order claims; flat-sector claims at dx<0.30. **Can support:** whether the V4 corrected-criterion numbers (interior drift 0.0746%/0.0676%; interior totals −0.50%/−0.44% vs targets) are converged at the ~0.1% level or resolution artifacts.
- **Quantities:** per leg, from its own prints — t=0 interior Qin/Ein; t=100 interior Qin/Ein and drifts vs own t=0; t=100 whole-box Q/E; max|phi| at t=100; H_L2 level. Orders via the non-uniform-ratio three-point formula, primarily on the t=100 interior totals (Qin print precision 0.01 limits drift-order estimation at the ~0.07% level — stated limitation).
- **V5 PASS criteria (before running):** (a) interior Q(t=100), E(t=100) converge monotonically toward the dx=0.30 values, estimated order p ≥ 1 for both; (b) dx=0.375 interior drifts within a factor 2 of the dx=0.30 drifts (0.0746%/0.0676%); (c) integrity at all resolutions: max|phi|(t=100) within 1% of 1.0633, constraints at roundoff. Otherwise FAIL, parked per the revised stop rule.
- **V6 criteria (before analysis):** constraint monitoring on the production configuration (full GR, dx=0.30, L=12 — V3 legs, extended by tonight's production singles). PASS requires on every printed diagnostic: (a) H_L2, M_L2, GamC finite t=0→100; (b) H/maxrho and M/maxrho < 1e-2 throughout; (c) each norm's growth factor over t∈[50,100] ≤ 5.
- **Production singles plan (before running):** the G=0.001 / G=0.005 baseline t=100 singles were already executed as the V3 t=100 legs — identical driver (`phaseB2nbopt_v3_ckpt.py`), setup (dx=0.30, L=12) and bars, both PASS — and are reported as the production baseline verdicts with those numbers; literal re-runs of a deterministic computation add no information and are queued only if time remains after the kick. The unexecuted single is the **triaxial kick**: driver = copy of `phaseB2nbopt_v4lscan_ckpt.py` with (1) scalar profile at the triaxial radius r_eff = sqrt((x/1.20)² + (y/0.90)² + z²) (the Step 7 / Phase 6.1 kick 1.20x, 0.90y, 1.00z) on the spherical G=0.001 metric/lapse build — a matter perturbation of the spherical equilibrium; the induced t=0 constraint residual is printed and reported; (2) added diagnostics: energy-weighted moments m_i = 3Σρx_i²/Σρr² (spherical = 1/1/1; Phase 6.1 kick t=0: 1.308/0.764/0.928) and energy centroid; (3) checkpoint prefix v5triax; (4) final block prints measurements only. Setup: G=0.001, dx=0.30, L=12, T=100, diag every 2.5. **Kick PASS criteria (before running):** (i) no NaN, min(1−2m/r) > 0.5 at all prints; (ii) max|phi| ∈ [0.95, 1.15] at all prints; (iii) whole-box Q/E drifts vs own t=0 within 2%; (iv) moments ∈ [0.5, 1.6] and |centroid| < 0.5 at all prints; (v) constraints satisfy the V6 criteria.

## V5 convergence — VERDICT: PASS (Oct 27, 2026, ~02:05 CDT; overnight chain worker #3)

Legs (all G=0, L=15, T=100, driver `phaseB2nbopt_v4lscan_ckpt.py`; interior = r≤9):

| dx | n | steps | Qin t=0 → t=100 | Ein t=0 → t=100 | interior drift Q / E | max\|phi\| t=100 | H_L2 t=100 |
|---|---|---|---|---|---|---|---|
| 0.50 | 61 | 800 | 363.90 → 363.45 | 336.082 → 335.702 | 0.1242% / 0.1133% | 1.0633 | 0.000e+00 |
| 0.375 | 81 | 1067 | 363.90 → 363.60 | 336.097 → 335.842 | 0.0833% / 0.0756% | 1.0633 | 1.837e-21 |
| 0.30 | 101 | 1333 | 363.9063 → 363.63 | 336.1054 → 335.878 | 0.0746% / 0.0676% | 1.0633 | 1.996e-21 |

Against the pre-stated criteria: (a) monotone convergence toward the dx=0.30 values — Q: 363.45 → 363.60 → 363.63; E: 335.702 → 335.842 → 335.878 — estimated orders (non-uniform three-point, spacings 0.50/0.375/0.30) p_Q ≈ 5.17, p_E ≈ 4.23, both ≥ 1 (p is soft at the prints' 2-decimal precision; worst-case rounding keeps p ≳ 3.8). (b) dx=0.375 drift ratios vs dx=0.30: 1.12 (Q), 1.12 (E) — within factor 2. (c) max|phi| = 1.0633 at all resolutions; constraints at roundoff. **V5 VERDICT: PASS** — the corrected interior bookkeeping is resolution-robust.

## V6 constraint monitoring — VERDICT: PASS (Oct 27, 2026; overnight chain worker #3)

Production configuration (full GR, dx=0.30, L=12; the V3 t=100 legs, standing as the production baselines per the recorded plan):

| leg | max H/maxrho | max M/maxrho | growth t≈50→100 (H / M / GamC) | final H_L2 / M_L2 / GamC |
|---|---|---|---|---|
| G=0.001 | 2.325e-04 | 3.907e-05 | ×1.57 / ×1.00 / ×1.19 | 3.576e-04 / 5.960e-05 / 5.291e-05 |
| G=0.005 | 4.128e-04 | 6.590e-05 | ×1.61 / ×1.00 / ×1.27 | 8.247e-04 / 1.317e-04 / 1.204e-04 |

(a) all norms finite at every print; (b) H/maxrho, M/maxrho < 1e-2 throughout (margins 24×–256×); (c) no runaway (worst growth ×1.61 ≤ 5). **V6 VERDICT: PASS.**

## Phase B production baselines — from the V3 legs (recorded plan; no re-runs)

- **G=0.001 baseline t=100: PASS** — Q=201.15, E=194.571, max|phi|=1.0631, alpha0=0.9074, min(1−2m/r)=0.9230.
- **G=0.005 baseline t=100: PASS** — Q=90.67, E=93.878, max|phi|=1.0624, alpha0=0.6940, min(1−2m/r)=0.7743.
- **Triaxial kick:** driver `phaseB2nbopt_v5triax_ckpt.py` built per the recorded plan and launched detached Oct 27, 2026 by worker #3; verdict by the kick-verdict worker against the pre-recorded kick criteria.

## Triaxial kick (Phase B production single) — VERDICT: PASS (Oct 27, 2026, ~03:51 CDT; overnight chain worker #4)

Run: `phaseB2nbopt_v5triax_ckpt.py 0.001 0.3 100 2.5 12` (G=0.001, dx=0.30, L=12, T=100, diagnostics every 2.5), output `phaseB2nbopt_v5triax_G0001_t100_output.txt`. Judged against the kick PASS criteria (i)-(v) recorded before running (V5 design section of this record / production plan in the status file). The driver prints measurements only; the verdict is recorded here.

**Run history (for the record):** the original process (pid 5839, launched by worker #3) died at/just after checkpoint step 50 (~02:11 CDT; checkpoint file written 07:11 UTC; last pre-kill print t=2.5). Worker #4 relaunched the identical driver detached at 02:12 CDT (pid 1661); it printed "checkpoint state loaded: S shape (28, 81, 81, 81), resuming at step 50", and its re-printed t=0 diagnostic is identical field-for-field to the pre-kill print (Q=218.86, E=210.881, max|phi|=1.0633, H_L2=7.326e-04, mom=(1.304, 0.766, 0.929), cen=(0,0,0)) — checkpoint resume verified consistent; no overlapping-step discrepancy. Run completed: DONE at 03:51 CDT (08:51 UTC); the driver's evolution-elapsed counter reads 5971 s (excludes the dead interval).

**Final measurements (driver's final block, verbatim values):** t=100: Q=215.65 (t=0: 218.86; whole-box drift Q=1.4660%), E=207.781 (t=0: 210.881; drift E=1.4697%), max|phi|=1.0724, min(1-2m/r)=0.9261, mom=(0.828, 1.161, 1.011), cen=(-0.000, +0.000, +0.000), H_L2=1.889e-03, M_L2=7.527e-05, GamC=2.388e-04. t=0 constraint residual (recorded at build): H_L2=7.326e-04, M_L2=0, GamC=0.

**Criteria, applied to all 42 diagnostic prints (t=0 to 100, diag every 2.5):**
- (i) No NaN at any print; min(1-2m/r) worst print 0.9215 (t=66.8) > 0.5 throughout — PASS.
- (ii) max|phi| in [1.0615, 1.0750] at all prints, inside [0.95, 1.15] — PASS.
- (iii) Whole-box drifts vs own t=0: Q 1.4660%, E 1.4697%, both < 2% — PASS. (Interior Qin(r<=9) goes 218.60 -> 215.50, -1.42%, tracking the whole-box figure: the drift is genuine slow loss through the open boundary, not shell bookkeeping.)
- (iv) Moments in [0.766, 1.304] at all prints, inside [0.5, 1.6]; centroid = 0.000 at every print, |cen| < 0.5 — PASS.
- (v) V6 criteria on the kick's own prints: (a) H_L2, M_L2, GamC finite at every print; (b) max H/maxrho = 1.299e-03, max M/maxrho = 1.009e-04, both < 1e-2 (margins 7.7x / 99x); (c) growth over t in [50,100] vs the t=49.5 print: H_L2 x1.40, M_L2 x1.06, GamC x2.25, all <= 5, no runaway — PASS.

**TRIAXIAL KICK VERDICT: PASS** — all five pre-stated criteria met. Phase B production singles are complete: G=0.001 baseline PASS, G=0.005 baseline PASS, triaxial kick PASS.

**What the wobble did:** the kick's quadrupole wobble persists undamped for the full t=100 in full GR at G=0.001. The energy-weighted moments counter-oscillate — m1: 1.304 -> 0.776 (t=14.8) -> 1.255 (t=29.7) -> 0.807 (t=44.5) -> 1.229 (t=56.9) -> 0.815 (t=71.8) -> 1.216 (t=86.6) -> 0.828 (t=100); m2 in antiphase (0.766 -> 1.218 -> ... -> 1.161) — with period ~29-30 time units. The swing amplitude in the last cycle (m1 in [0.828, 1.216] over t=80-100) is the same size as in the first cycle ([0.776, 1.267]): no visible damping. The centroid stays at 0.000 at every print — a pure shape oscillation, no walk-off. No collapse and no dispersal: max|phi| stays in [1.0615, 1.0750] and min(1-2m/r) in [0.9215, 0.9303] (spherical baseline 0.9227) throughout. **Comparison with the Phase 6.1 weak-field stepping stone:** there the same kick's moments wobble persisted with no damping and no collapse — full GR at G=0.001 AGREES on all three points (persistence, no damping, no collapse). The full-GR run adds one measured effect the weak-field run did not isolate: a slow ~1.5% radiative shedding of Q and E through the open boundary over t=100, with the ball otherwise intact.

**Full print table** (run's own diagnostic prints; t=0 printed once — the pre-kill and post-resume prints are identical):

| t | Q | E | max|phi| | min(1-2m/r) | H_L2 | M_L2 | GamC | mom (m1, m2, m3) |
|---|---|---|---|---|---|---|---|---|
| 0.0 | 218.86 | 210.881 | 1.0633 | 0.9227 | 7.326e-04 | 0.000e+00 | 0.000e+00 | (1.304, 0.766, 0.929) |
| 2.5 | 218.76 | 210.822 | 1.0615 | 0.9254 | 1.103e-03 | 1.365e-04 | 4.392e-04 | (1.267, 0.800, 0.933) |
| 5.0 | 218.57 | 210.684 | 1.0649 | 0.9246 | 8.851e-04 | 1.358e-04 | 5.319e-04 | (1.166, 0.889, 0.946) |
| 7.4 | 218.60 | 210.739 | 1.0695 | 0.9273 | 5.944e-04 | 1.565e-04 | 3.833e-04 | (1.030, 1.006, 0.963) |
| 9.9 | 218.53 | 210.780 | 1.0750 | 0.9269 | 6.014e-04 | 1.591e-04 | 3.179e-04 | (0.892, 1.122, 0.985) |
| 12.4 | 218.38 | 210.653 | 1.0701 | 0.9260 | 6.948e-04 | 1.262e-04 | 3.416e-04 | (0.794, 1.204, 1.003) |
| 14.8 | 218.36 | 210.563 | 1.0697 | 0.9262 | 7.761e-04 | 1.159e-04 | 3.042e-04 | (0.776, 1.218, 1.006) |
| 17.3 | 218.31 | 210.444 | 1.0684 | 0.9254 | 8.542e-04 | 1.177e-04 | 3.721e-04 | (0.832, 1.170, 0.998) |
| 19.8 | 218.22 | 210.326 | 1.0665 | 0.9245 | 1.015e-03 | 1.234e-04 | 4.364e-04 | (0.945, 1.075, 0.980) |
| 22.3 | 218.08 | 210.146 | 1.0666 | 0.9242 | 1.114e-03 | 1.122e-04 | 3.672e-04 | (1.071, 0.967, 0.962) |
| 24.8 | 218.08 | 210.068 | 1.0683 | 0.9250 | 1.235e-03 | 1.388e-04 | 2.246e-04 | (1.182, 0.871, 0.947) |
| 27.2 | 217.81 | 209.862 | 1.0643 | 0.9277 | 1.390e-03 | 1.064e-04 | 4.517e-04 | (1.250, 0.812, 0.938) |
| 29.7 | 217.68 | 209.635 | 1.0628 | 0.9295 | 1.481e-03 | 1.172e-04 | 5.894e-04 | (1.255, 0.807, 0.939) |
| 32.2 | 217.65 | 209.599 | 1.0660 | 0.9289 | 1.479e-03 | 1.073e-04 | 5.735e-04 | (1.207, 0.848, 0.944) |
| 34.6 | 217.41 | 209.434 | 1.0640 | 0.9264 | 1.418e-03 | 1.182e-04 | 3.661e-04 | (1.106, 0.934, 0.960) |
| 37.1 | 217.40 | 209.440 | 1.0664 | 0.9245 | 1.387e-03 | 1.112e-04 | 2.013e-04 | (0.988, 1.034, 0.977) |
| 39.6 | 217.37 | 209.476 | 1.0740 | 0.9237 | 1.328e-03 | 8.918e-05 | 3.201e-04 | (0.878, 1.126, 0.996) |
| 42.1 | 217.24 | 209.415 | 1.0732 | 0.9222 | 1.307e-03 | 1.092e-04 | 4.566e-04 | (0.809, 1.183, 1.008) |
| 44.5 | 217.18 | 209.304 | 1.0704 | 0.9222 | 1.310e-03 | 9.422e-05 | 5.397e-04 | (0.807, 1.184, 1.009) |
| 47.0 | 217.18 | 209.197 | 1.0687 | 0.9242 | 1.332e-03 | 1.133e-04 | 4.120e-04 | (0.866, 1.134, 1.000) |
| 49.5 | 217.10 | 209.112 | 1.0631 | 0.9268 | 1.425e-03 | 1.108e-04 | 2.643e-04 | (0.971, 1.046, 0.984) |
| 52.0 | 217.00 | 209.004 | 1.0644 | 0.9283 | 1.539e-03 | 9.211e-05 | 3.059e-04 | (1.082, 0.950, 0.968) |
| 54.4 | 217.04 | 209.006 | 1.0689 | 0.9295 | 1.659e-03 | 9.179e-05 | 4.590e-04 | (1.177, 0.867, 0.955) |
| 56.9 | 216.87 | 208.926 | 1.0647 | 0.9303 | 1.767e-03 | 1.041e-04 | 5.950e-04 | (1.229, 0.823, 0.948) |
| 59.4 | 216.72 | 208.730 | 1.0642 | 0.9290 | 1.750e-03 | 1.176e-04 | 5.323e-04 | (1.219, 0.831, 0.950) |
| 61.9 | 216.75 | 208.725 | 1.0674 | 0.9260 | 1.655e-03 | 1.020e-04 | 3.387e-04 | (1.159, 0.884, 0.957) |
| 64.3 | 216.57 | 208.623 | 1.0646 | 0.9231 | 1.629e-03 | 9.525e-05 | 2.459e-04 | (1.057, 0.971, 0.971) |
| 66.8 | 216.53 | 208.599 | 1.0678 | 0.9215 | 1.631e-03 | 8.740e-05 | 3.271e-04 | (0.946, 1.066, 0.988) |
| 69.3 | 216.54 | 208.640 | 1.0732 | 0.9216 | 1.649e-03 | 8.696e-05 | 3.904e-04 | (0.858, 1.140, 1.002) |
| 71.8 | 216.42 | 208.573 | 1.0707 | 0.9236 | 1.689e-03 | 9.564e-05 | 4.020e-04 | (0.815, 1.176, 1.010) |
| 74.2 | 216.33 | 208.449 | 1.0700 | 0.9267 | 1.685e-03 | 1.002e-04 | 3.414e-04 | (0.837, 1.157, 1.006) |
| 76.7 | 216.31 | 208.346 | 1.0682 | 0.9289 | 1.647e-03 | 9.108e-05 | 2.300e-04 | (0.907, 1.097, 0.995) |
| 79.2 | 216.25 | 208.277 | 1.0626 | 0.9294 | 1.676e-03 | 8.339e-05 | 2.358e-04 | (1.011, 1.010, 0.979) |
| 81.7 | 216.10 | 208.139 | 1.0653 | 0.9287 | 1.781e-03 | 8.323e-05 | 3.497e-04 | (1.111, 0.924, 0.965) |
| 84.1 | 216.12 | 208.117 | 1.0681 | 0.9280 | 1.904e-03 | 8.564e-05 | 4.124e-04 | (1.185, 0.859, 0.955) |
| 86.6 | 215.99 | 208.071 | 1.0648 | 0.9269 | 1.994e-03 | 8.954e-05 | 3.868e-04 | (1.216, 0.833, 0.951) |
| 89.1 | 215.81 | 207.874 | 1.0666 | 0.9254 | 1.994e-03 | 8.843e-05 | 3.510e-04 | (1.186, 0.857, 0.957) |
| 91.6 | 215.86 | 207.883 | 1.0673 | 0.9242 | 1.919e-03 | 8.102e-05 | 3.118e-04 | (1.115, 0.918, 0.966) |
| 94.0 | 215.73 | 207.823 | 1.0651 | 0.9238 | 1.849e-03 | 8.409e-05 | 2.556e-04 | (1.013, 1.005, 0.982) |
| 96.5 | 215.65 | 207.771 | 1.0699 | 0.9245 | 1.823e-03 | 7.411e-05 | 2.241e-04 | (0.912, 1.091, 0.997) |
| 99.0 | 215.66 | 207.789 | 1.0715 | 0.9256 | 1.859e-03 | 7.385e-05 | 2.255e-04 | (0.842, 1.149, 1.008) |
| 100.0 | 215.65 | 207.781 | 1.0724 | 0.9261 | 1.889e-03 | 7.527e-05 | 2.388e-04 | (0.828, 1.161, 1.011) |

## Tier 2 / Tier 3 pointers (Oct 27, 2026; worker #4)

Tier 2 (weak-field map) COMPLETED Oct 27, 2026, 05:21 CDT — 11/11 cells; full table, deliverable statement (no clean (G, v) flip threshold within the recorded tolerances; the G=0.001 v=0.2 anti capture flip stands uncontradicted; all four G=0.005 cells non-finite at overlap in the weak-field scheme) and per-cell narratives are recorded in `phaseB2nbopt_status.md` ("Tier 2 — COMPLETE") and `map_tier2/TIER2_SUMMARY.md`, with per-cell records in `map_tier2/results/`. Tier 3 pre-registered predictions were written BEFORE any Tier 3 run in `phaseB2nbopt_tier3_predictions.md`; Tier 3 runs await a recorded design pass (G value, full-GR collision setup, drift tolerance are not specified by the plan).
