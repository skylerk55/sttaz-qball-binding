#!/usr/bin/env python3
"""
STTAZ v2 — Tier 1 collision map: ONE cell per invocation.

Plan: ~/workspace/goals/road-to-real-physics-sttaz-weekly-project/files/
      mapping-tiers-plan-2026-10-25.md  (approved Oct 25, 2026)
Outcome definitions are the plan's pre-stated definitions, copied into
classify() below. Do not edit the definitions without editing the plan.

Code families reused (solvers / initial data / diagnostics copied from,
originals NOT modified):
  * inphase / outofphase : step5_collisions.py axisymmetric solver,
    but on the LARGE box of step5b (rho 0..20, z -36..36, d=0.20,
    dt=0.08) so the out-of-phase bounce is not a boundary artefact.
  * anti                 : step8_collisions.py / phase3_anti_long.py
    full-3D solver (x,y +-12, z +-36, dx=0.30, dt=0.12).
  * binding              : phase3_binding_curve.py / _fine.py method
    (pair at rest, same-grid single-ball threshold).

Freeze: m=1, lambda=1, gamma=0.5, xi=0; both balls omega=0.85,
centres z = +/-7 (collisions) or z = +/-d/2 at rest (binding).

Cells already done per the plan are NOT re-run: invoking one writes
an entered-from-file record (DONE_CELLS / DONE_BINDING below) unless
--force is passed.

Flat-space (Tier 1) labelled tolerances used by the classifier:
  * energy drift > 1.0% over the run  -> UNCLEAR (plan: "any run whose
    energy drift exceeds its tier's labelled tolerance" is UNCLEAR;
    the Step 5/8/Phase 3 family historically drifts <= 0.66%).
  * total-Q drift > 1.0% (non-anti)   -> CAPTURE test fails; a Q
    violation that large also makes the run UNCLEAR (see classify()).
  * boundary contact: any sampled peak with |z| >= 34 (box is +-36)
    -> UNCLEAR (boundary-contact artefact, per plan).
"""
import argparse
import json
import os
import sys
import time

import numpy as np
from scipy.integrate import simpson, solve_bvp

BASE = os.path.dirname(os.path.abspath(__file__))
RESULTS_DIR = os.path.join(BASE, "results")

M, LAM, GAM, W = 1.0, 1.0, 0.5, 0.85
E_DRIFT_TOL_PCT = 1.0     # Tier 1 labelled tolerance (see header)
Q_DRIFT_TOL_PCT = 1.0     # plan: CAPTURE needs total Q within 1%
BOUNDARY_Z = 34.0         # box half-length 36; contact threshold

# ----------------------------------------------------------------------
# Cells already done per the plan — entered from their results files,
# never re-run by the queue. Classifications use the plan's labels.
# ----------------------------------------------------------------------
DONE_CELLS = {
    ("inphase", 0.10): dict(
        classification="MERGE", tfinal=150.0,
        source="step5_collisions_results.md",
        note="Merged at every speed tested; final t=150 central amp 1.062."),
    ("inphase", 0.20): dict(
        classification="MERGE", tfinal=150.0,
        source="step5_collisions_results.md",
        note="Final t=150 central amp 1.104, R_rms 7.81."),
    ("inphase", 0.40): dict(
        classification="MERGE", tfinal=150.0,
        source="step5_collisions_results.md",
        note="Final t=150 central amp 1.148, R_rms 10.22."),
    ("outofphase", 0.20): dict(
        classification="BOUNCE", tfinal=100.0,
        source="step5_collisions_results.md (large-box rerun, step5b)",
        note="Peaks approach to +/-3.8, turn near t~25, separate to "
             "+/-17.8 by t=100, amp 1.064 throughout."),
    ("anti", 0.05): dict(
        classification="CAPTURE", tfinal=600.0,
        source="phase3_anti_long_v005_results.md",
        note="Captured and oscillating to t=600; peaks within +/-6.6, "
             "amp oscillates, E drift 0.657%. Fate past t=600 open."),
    ("anti", 0.10): dict(
        classification="CAPTURE", tfinal=600.0,
        source="phase3_anti_long_v01_results.md",
        note="Captured and oscillating to t=600; peaks within +/-7.5, "
             "E drift 0.414%. Fate past t=600 open."),
    ("anti", 0.20): dict(
        classification="PASS-THROUGH", tfinal=100.0,
        source="step8_collisions_results.md",
        note="Charge signs flip sides (Q_L +365 -> -329), peaks back at "
             "+/-6.9 separating at t=100, amp 1.068, E drift 0.069%."),
}
# Existing binding points per the plan, E - 674.72 threshold at t=0
# (same-grid single-ball threshold 2*337.36 from Phase 3.2).
DONE_BINDING = {
    6.0: dict(e_minus_thr_t0=5.24, e_minus_thr_t100=3.19,
              source="phase3_binding_fine_results.md"),
    7.0: dict(e_minus_thr_t0=-21.13, e_minus_thr_t100=-22.21,
              source="phase3_binding_curve_results.md"),
    8.0: dict(e_minus_thr_t0=-18.02, e_minus_thr_t100=-18.90,
              source="phase3_binding_fine_results.md"),
    9.0: dict(e_minus_thr_t0=-10.64, e_minus_thr_t100=-11.15,
              source="phase3_binding_fine_results.md"),
    10.0: dict(e_minus_thr_t0=-5.61, e_minus_thr_t100=-6.09,
               source="phase3_binding_curve_results.md"),
    14.0: dict(e_minus_thr_t0=-0.43, e_minus_thr_t100=-0.43,
               source="phase3_binding_curve_results.md"),
}
BINDING_THRESHOLD_PLAN = 674.72  # plan value, for entered-from-file rows


def cell_id(case, velocity=None, separation=None):
    if case == "binding":
        return f"binding_d{separation:g}"
    return f"{case}_v{velocity:g}"


# ----------------------------------------------------------------------
# Profile (identical BVP construction in step5 / step8 / phase3)
# ----------------------------------------------------------------------
def get_profile(w, R=40.0, n=800):
    x = np.linspace(0, R, n)

    def fun(x, y):
        f, fp = y
        base = (M * M - w * w) * f - 2 * LAM * f**3 + 3 * GAM * f**5
        d2 = np.where(x > 1e-10, base - 2 * fp / np.maximum(x, 1e-10),
                      base / 3.0)
        return np.vstack((fp, d2))

    sol = solve_bvp(fun, lambda a, b: np.array([a[1], b[0]]), x,
                    np.vstack((0.95 * np.exp(-(x / 4) ** 2) + 0.05,
                               np.zeros_like(x))),
                    tol=1e-9, max_nodes=20000)
    xs = np.linspace(0, 40, 8001)
    return xs, sol.sol(xs)[0]


# ----------------------------------------------------------------------
# Classifier — ONLY the plan's pre-stated definitions.
# rows: list of dicts with keys t, E, Q, Q_left, Q_right, Rrms, maxamp,
#       peakL_z, peakL_amp, peakR_z, peakR_amp  (peakL is the z<0 peak)
# ----------------------------------------------------------------------
def classify(case, rows, amp0):
    reasons = []
    diag = {}
    if not rows:
        return "UNCLEAR", ["no diagnostic rows"], diag
    ts = np.array([r["t"] for r in rows], dtype=float)
    Es = np.array([r["E"] for r in rows], dtype=float)
    Qs = np.array([r["Q"] for r in rows], dtype=float)
    seps = np.array([r["peakR_z"] - r["peakL_z"] for r in rows],
                    dtype=float)
    fin = rows[-1]
    sep_f = float(seps[-1])
    amp_f = fin["maxamp"]
    diag.update(
        final_t=fin["t"], final_peakL_z=fin["peakL_z"],
        final_peakR_z=fin["peakR_z"], final_separation=sep_f,
        final_peakL_amp=fin["peakL_amp"], final_peakR_amp=fin["peakR_amp"],
        final_maxamp=amp_f, initial_maxamp=amp0,
        final_E=fin["E"], final_Q=fin["Q"],
        final_Q_left=fin["Q_left"], final_Q_right=fin["Q_right"],
        final_Rrms=fin["Rrms"], min_separation=float(np.min(seps)),
        initial_separation=float(seps[0]))

    # NaN / non-finite anywhere -> UNCLEAR (plan)
    allvals = np.concatenate([Es, Qs, seps,
                              [r["maxamp"] for r in rows]])
    if not np.all(np.isfinite(allvals)):
        reasons.append("non-finite value in diagnostics -> UNCLEAR (plan)")
        return "UNCLEAR", reasons, diag

    # Energy drift (max-min span, the convention of the source scripts)
    e_drift_pct = float((np.max(Es) - np.min(Es)) / abs(Es[0]) * 100.0)
    diag["E_drift_pct"] = e_drift_pct
    reasons.append(f"E drift {e_drift_pct:.3f}% (Tier 1 tolerance "
                   f"{E_DRIFT_TOL_PCT}%)")
    if e_drift_pct > E_DRIFT_TOL_PCT:
        reasons.append("energy drift exceeds Tier 1 labelled tolerance "
                       "-> UNCLEAR (plan)")
        return "UNCLEAR", reasons, diag

    # Boundary contact at any sampled time -> UNCLEAR (plan)
    peak_z_abs = np.maximum(np.abs([r["peakL_z"] for r in rows]),
                            np.abs([r["peakR_z"] for r in rows]))
    diag["max_peak_abs_z"] = float(np.max(peak_z_abs))
    if np.max(peak_z_abs) >= BOUNDARY_Z:
        reasons.append(f"peak reached |z|={np.max(peak_z_abs):.1f} >= "
                       f"{BOUNDARY_Z} (box +-36) -> boundary-contact "
                       "artefact -> UNCLEAR (plan)")
        return "UNCLEAR", reasons, diag

    # Total-Q conservation (within 1%, plan's CAPTURE wording).
    # Anti case: total Q ~ 0 by construction, so test |Q| against 1%
    # of the two-ball charge scale 2*365.45 instead of a % of ~0.
    if case == "anti":
        q_scale = 2 * 365.45
        q_ok = bool(np.max(np.abs(Qs)) <= 0.01 * q_scale)
        diag["Q_check"] = (f"max |Q_total| {np.max(np.abs(Qs)):.3f} vs "
                           f"1% of {q_scale:.1f}")
    else:
        q_drift_pct = float((np.max(Qs) - np.min(Qs)) / abs(Qs[0]) * 100.0)
        diag["Q_drift_pct"] = q_drift_pct
        q_ok = q_drift_pct <= Q_DRIFT_TOL_PCT
        diag["Q_check"] = f"Q drift {q_drift_pct:.3f}% vs 1%"
    reasons.append(f"total-Q conserved within 1%: {q_ok} "
                   f"({diag['Q_check']})")
    if not q_ok:
        reasons.append("total Q not conserved within 1% -> no category "
                       "can be trusted -> UNCLEAR (plan)")
        return "UNCLEAR", reasons, diag

    # Final-third separation behaviour
    third = ts >= ts[-1] * 2.0 / 3.0
    if np.sum(third) < 2:
        third = np.zeros(len(ts), dtype=bool)
        third[-2:] = True
    seps3 = seps[third]
    diffs = np.diff(seps3)
    mono_increasing = bool(np.all(diffs > 0))
    if len(seps3) >= 2 and ts[third][-1] > ts[third][0]:
        slope = float(np.polyfit(ts[third], seps3, 1)[0])
    else:
        slope = 0.0
    diag["final_third_separation_slope_per_t"] = slope
    diag["final_third_mono_increasing"] = mono_increasing
    reasons.append(f"final separation {sep_f:.2f}; final-third slope "
                   f"{slope:+.4f}/t; monotonically increasing in final "
                   f"third: {mono_increasing}")

    # DISPERSED / ANNIHILATED: max amp < 0.3 x initial, no pair above
    if amp_f < 0.3 * amp0:
        reasons.append(f"max amp {amp_f:.3f} < 0.3 x initial "
                       f"{amp0:.3f} -> DISPERSED")
        return "DISPERSED", reasons, diag

    # MERGE: one central peak, |peak z| < 1, max amp >= 0.8 x initial
    central = abs(fin["peakL_z"]) < 1 and abs(fin["peakR_z"]) < 1
    if central and amp_f >= 0.8 * amp0:
        reasons.append(f"both half-peaks within |z|<1 (zL="
                       f"{fin['peakL_z']:.2f}, zR={fin['peakR_z']:.2f}) "
                       f"and max amp {amp_f:.3f} >= 0.8 x {amp0:.3f} "
                       "-> MERGE")
        return "MERGE", reasons, diag

    # BOUNCE (out-of-phase only): approach, turn at separation > 2,
    # then separate again.
    if case == "outofphase":
        approached = float(np.min(seps)) < float(seps[0]) - 1.0
        turned = float(np.min(seps)) > 2.0
        separating = sep_f > float(np.min(seps)) + 2.0 and slope > 0
        reasons.append(f"bounce test: approached {approached}, min "
                       f"separation {np.min(seps):.2f} > 2: {turned}, "
                       f"separating after turn: {separating}")
        if approached and turned and separating:
            reasons.append("-> BOUNCE")
            return "BOUNCE", reasons, diag

    # PASS-THROUGH / ESCAPE: separating, final separation > 20 OR
    # still increasing at > 0.05 per time unit, peak amps >= 0.6 x init
    amps_ok = (fin["peakL_amp"] >= 0.6 * amp0 and
               fin["peakR_amp"] >= 0.6 * amp0)
    far_or_fast = (sep_f > 20 and slope > 0) or slope > 0.05
    reasons.append(f"pass-through test: separation>20 or slope>0.05: "
                   f"{far_or_fast} (sep {sep_f:.2f}, slope "
                   f"{slope:+.4f}); peak amps >= 0.6 x initial: {amps_ok}")
    if far_or_fast and amps_ok and sep_f > 10:
        reasons.append("-> PASS-THROUGH")
        return "PASS-THROUGH", reasons, diag

    # CAPTURE / BOUND: two peaks (or one oscillating structure) with
    # separation staying < 10 and not monotonically increasing over
    # the final third; total Q conserved within 1% (checked above).
    if sep_f < 10 and not mono_increasing:
        reasons.append("separation < 10 at final time and not "
                       "monotonically increasing over the final third, "
                       "Q conserved -> CAPTURE")
        return "CAPTURE", reasons, diag

    reasons.append("no pre-stated category matched -> UNCLEAR (plan: "
                   "UNCLEAR is a valid result, never reclassified)")
    return "UNCLEAR", reasons, diag


# ----------------------------------------------------------------------
# Axisymmetric solver (step5_collisions.py; large box of step5b)
# ----------------------------------------------------------------------
def run_axisym(case, v, tfinal):
    xs, f_prof = get_profile(W)
    f_deriv = np.gradient(f_prof, xs)
    print(f"profile: f(0)={f_prof[0]:.4f}", flush=True)
    d = 0.20
    rho = np.arange(0, 20.0 + d / 2, d)
    z = np.arange(-36.0, 36.0 + d / 2, d)
    RHO, Z = np.meshgrid(rho, z, indexing='ij')
    dt = 0.4 * d
    steps = int(round(tfinal / dt))
    print(f"axisym grid: {len(rho)}x{len(z)}, d={d}, dt={dt}, "
          f"steps={steps}, T={tfinal}", flush=True)

    def laplacian(u):
        lap = np.zeros_like(u)
        lap[1:-1, :] = ((u[2:, :] - 2 * u[1:-1, :] + u[:-2, :]) / d**2
                        + (1.0 / rho[1:-1, None])
                        * (u[2:, :] - u[:-2, :]) / (2 * d))
        lap[0, :] = 4.0 * (u[1, :] - u[0, :]) / d**2
        lap[:, 1:-1] += (u[:, 2:] - 2 * u[:, 1:-1] + u[:, :-2]) / d**2
        lap[-1, :] = 0.0
        lap[:, 0] = 0.0
        lap[:, -1] = 0.0
        return lap

    def accel(a, b):
        s = a * a + b * b
        coef = (M * M - 2 * LAM * s + 3 * GAM * s * s)
        return laplacian(a) - coef * a, laplacian(b) - coef * b

    def totals(a, b, pa, pb):
        s = a * a + b * b
        V = M * M * s - LAM * s**2 + GAM * s**3
        ga_r = np.gradient(a, d, axis=0)
        ga_z = np.gradient(a, d, axis=1)
        gb_r = np.gradient(b, d, axis=0)
        gb_z = np.gradient(b, d, axis=1)
        edens = (pa**2 + pb**2) + (ga_r**2 + ga_z**2) \
            + (gb_r**2 + gb_z**2) + V
        E = 2 * np.pi * simpson(simpson(edens * RHO, rho, axis=0), z)
        qdens = a * pb - b * pa
        Q = 4 * np.pi * simpson(simpson(qdens * RHO, rho, axis=0), z)
        wgt = s * RHO
        norm = simpson(simpson(wgt, rho, axis=0), z)
        mr2 = simpson(simpson(wgt * RHO**2, rho, axis=0), z) / norm
        mz2 = simpson(simpson(wgt * Z**2, rho, axis=0), z) / norm
        Rrms = np.sqrt(mr2 + mz2)
        qz = 4 * np.pi * simpson(qdens * RHO, rho, axis=0)
        QL = np.sum(qz[z < 0]) * d
        QR = np.sum(qz[z > 0]) * d
        maxamp = np.max(np.hypot(a, b))
        axis = np.hypot(a[0, :], b[0, :])
        iL = np.argmax(np.where(z < 0, axis, -1))
        iR = np.argmax(np.where(z > 0, axis, -1))
        return dict(E=float(E), Q=float(Q), Rrms=float(Rrms),
                    Q_left=float(QL), Q_right=float(QR),
                    maxamp=float(maxamp),
                    peakL_z=float(z[iL]), peakL_amp=float(axis[iL]),
                    peakR_z=float(z[iR]), peakR_amp=float(axis[iR]))

    def boosted(z0, vv, phase):
        g = 1.0 / np.sqrt(1 - vv * vv)
        Delta = Z - z0
        R = np.sqrt(RHO**2 + (g * Delta)**2)
        Theta = -W * g * vv * Delta + phase
        f = np.interp(R, xs, f_prof)
        fp = np.interp(R, xs, f_deriv)
        dRdt = np.where(R > 1e-9,
                        -g * g * vv * Delta / np.maximum(R, 1e-9), 0.0)
        re, im = np.cos(Theta), np.sin(Theta)
        phi1, phi2 = f * re, f * im
        A = fp * dRdt
        B = W * g * f
        pi1 = A * re - B * im
        pi2 = A * im + B * re
        return phi1, phi2, pi1, pi2

    phase_b = np.pi if case == "outofphase" else 0.0
    pa = boosted(-7.0, +v, 0.0)
    pb = boosted(+7.0, -v, phase_b)
    phi1, phi2 = pa[0] + pb[0], pa[1] + pb[1]
    pi1, pi2 = pa[2] + pb[2], pa[3] + pb[3]
    rows = [dict(t=0.0, **totals(phi1, phi2, pi1, pi2))]
    print(f"t=0: E={rows[0]['E']:.2f} Q={rows[0]['Q']:.2f} "
          f"maxamp={rows[0]['maxamp']:.3f}", flush=True)
    a1, a2 = accel(phi1, phi2)
    next_diag = 10.0
    for k in range(1, steps + 1):
        pi1 += 0.5 * dt * a1
        pi2 += 0.5 * dt * a2
        phi1 += dt * pi1
        phi2 += dt * pi2
        phi1[-1, :] = 0.0
        phi2[-1, :] = 0.0
        phi1[:, 0] = 0.0
        phi2[:, 0] = 0.0
        phi1[:, -1] = 0.0
        phi2[:, -1] = 0.0
        a1, a2 = accel(phi1, phi2)
        pi1 += 0.5 * dt * a1
        pi2 += 0.5 * dt * a2
        t = k * dt
        if t >= next_diag - 1e-9 or k == steps:
            rows.append(dict(t=round(t, 4),
                             **totals(phi1, phi2, pi1, pi2)))
            r = rows[-1]
            print(f"t={r['t']:6.1f} E={r['E']:8.2f} Q={r['Q']:8.2f} "
                  f"Rrms={r['Rrms']:5.2f} maxamp={r['maxamp']:.3f} "
                  f"peakL z={r['peakL_z']:+.1f} peakR z="
                  f"{r['peakR_z']:+.1f}", flush=True)
            next_diag += 10.0
    grid = dict(family="step5 axisymmetric (large box, step5b)",
                d=0.20, dt=dt, rho_max=20.0, z_half=36.0)
    return rows, grid


# ----------------------------------------------------------------------
# Full-3D solver (step8_collisions.py / phase3_anti_long.py grid)
# ----------------------------------------------------------------------
def _grid3d():
    dx = 0.30
    ax = np.arange(-12.0, 12.0 + dx / 2, dx)
    ay = np.arange(-12.0, 12.0 + dx / 2, dx)
    az = np.arange(-36.0, 36.0 + dx / 2, dx)
    X, Y, Z = np.meshgrid(ax, ay, az, indexing='ij')
    return dx, ax, ay, az, X, Y, Z


def _totals3d(dx, ax, ay, az, X, Y, Z, a, b, pa, pb, with_peaks=True):
    s = a * a + b * b
    V = M * M * s - LAM * s**2 + GAM * s**3
    ga = np.gradient(a, dx, axis=0)
    ga2 = np.gradient(a, dx, axis=1)
    ga3 = np.gradient(a, dx, axis=2)
    gb = np.gradient(b, dx, axis=0)
    gb2 = np.gradient(b, dx, axis=1)
    gb3 = np.gradient(b, dx, axis=2)
    edens = (pa**2 + pb**2) + (ga**2 + ga2**2 + ga3**2) \
        + (gb**2 + gb2**2 + gb3**2) + V
    E = simpson(simpson(simpson(edens, az, axis=2), ay, axis=1), ax,
                axis=0)
    qdens = a * pb - b * pa
    Q = 2.0 * simpson(simpson(simpson(qdens, az, axis=2), ay, axis=1),
                      ax, axis=0)
    qz = 2.0 * simpson(simpson(qdens, ay, axis=1), ax, axis=0)
    QL = np.trapz(qz[az < 0], az[az < 0])
    QR = np.trapz(qz[az > 0], az[az > 0])
    norm = simpson(simpson(simpson(s, az, axis=2), ay, axis=1), ax,
                   axis=0)
    mx = simpson(simpson(simpson(s * X**2, az, axis=2), ay, axis=1),
                 ax, axis=0) / norm
    my = simpson(simpson(simpson(s * Y**2, az, axis=2), ay, axis=1),
                 ax, axis=0) / norm
    mz = simpson(simpson(simpson(s * Z**2, az, axis=2), ay, axis=1),
                 ax, axis=0) / norm
    Rrms = np.sqrt(mx + my + mz)
    amp = np.hypot(a, b)
    out = dict(E=float(E), Q=float(Q), Q_left=float(QL),
               Q_right=float(QR), Rrms=float(Rrms),
               maxamp=float(np.max(amp)))
    if with_peaks:
        halfL = np.where(Z < 0, amp, -1.0)
        halfR = np.where(Z > 0, amp, -1.0)
        iL = np.unravel_index(np.argmax(halfL), amp.shape)
        iR = np.unravel_index(np.argmax(halfR), amp.shape)
        out.update(peakL_z=float(az[iL[2]]), peakL_amp=float(amp[iL]),
                   peakR_z=float(az[iR[2]]), peakR_amp=float(amp[iR]))
    return out


def _evolve3d(tfinal, make_fields, label):
    dx, ax, ay, az, X, Y, Z = _grid3d()
    dt = 0.4 * dx
    steps = int(round(tfinal / dt))
    print(f"3D grid: {len(ax)}x{len(ay)}x{len(az)}, dx={dx}, dt={dt}, "
          f"steps={steps}, T={tfinal}", flush=True)

    def laplacian(u):
        lap = np.zeros_like(u)
        lap[1:-1, :, :] += (u[2:, :, :] - 2 * u[1:-1, :, :]
                            + u[:-2, :, :]) / dx**2
        lap[:, 1:-1, :] += (u[:, 2:, :] - 2 * u[:, 1:-1, :]
                            + u[:, :-2, :]) / dx**2
        lap[:, :, 1:-1] += (u[:, :, 2:] - 2 * u[:, :, 1:-1]
                            + u[:, :, :-2]) / dx**2
        return lap

    def accel(a, b):
        s = a * a + b * b
        coef = (M * M - 2 * LAM * s + 3 * GAM * s * s)
        return laplacian(a) - coef * a, laplacian(b) - coef * b

    phi1, phi2, pi1, pi2 = make_fields(X, Y, Z)
    rows = [dict(t=0.0, **_totals3d(dx, ax, ay, az, X, Y, Z,
                                   phi1, phi2, pi1, pi2))]
    print(f"{label} t=0: E={rows[0]['E']:.2f} Q={rows[0]['Q']:.2f} "
          f"maxamp={rows[0]['maxamp']:.3f}", flush=True)
    a1, a2 = accel(phi1, phi2)
    next_diag = 10.0
    for k in range(1, steps + 1):
        pi1 += 0.5 * dt * a1
        pi2 += 0.5 * dt * a2
        phi1 += dt * pi1
        phi2 += dt * pi2
        for arr in (phi1, phi2):
            arr[0, :, :] = 0.0
            arr[-1, :, :] = 0.0
            arr[:, 0, :] = 0.0
            arr[:, -1, :] = 0.0
            arr[:, :, 0] = 0.0
            arr[:, :, -1] = 0.0
        a1, a2 = accel(phi1, phi2)
        pi1 += 0.5 * dt * a1
        pi2 += 0.5 * dt * a2
        t = k * dt
        if t >= next_diag - 1e-9 or k == steps:
            rows.append(dict(t=round(t, 4),
                             **_totals3d(dx, ax, ay, az, X, Y, Z,
                                         phi1, phi2, pi1, pi2)))
            r = rows[-1]
            extra = ""
            if "peakL_z" in r:
                extra = (f" peakL z={r['peakL_z']:+.1f} peakR z="
                         f"{r['peakR_z']:+.1f}")
            print(f"t={r['t']:6.1f} E={r['E']:8.2f} Q={r['Q']:8.2f} "
                  f"Rrms={r['Rrms']:5.2f} maxamp={r['maxamp']:.3f}"
                  f"{extra}", flush=True)
            next_diag += 10.0
    grid = dict(family="step8/phase3 full 3D", dx=dx, dt=dt,
                xy_half=12.0, z_half=36.0)
    return rows, grid


def run_anti(v, tfinal):
    xs, fp = get_profile(W)
    prof = (xs, fp, np.gradient(fp, xs))
    print(f"profile: f(0)={fp[0]:.4f}", flush=True)

    def boosted(X, Y, Z, z0, vv, anti):
        xs_, fp_, fpd_ = prof
        g = 1.0 / np.sqrt(1 - vv * vv)
        DZ = Z - z0
        R = np.sqrt(X**2 + Y**2 + (g * DZ)**2)
        Theta = -W * g * vv * DZ
        f = np.interp(R, xs_, fp_)
        fpr = np.interp(R, xs_, fpd_)
        dRdt = np.where(R > 1e-9,
                        -g * g * vv * DZ / np.maximum(R, 1e-9), 0.0)
        re, im = np.cos(Theta), np.sin(Theta)
        phi1, phi2 = f * re, f * im
        A = fpr * dRdt
        B = W * g * f
        pi1 = A * re - B * im
        pi2 = A * im + B * re
        if anti:
            phi2 = -phi2
            pi2 = -pi2
        return phi1, phi2, pi1, pi2

    def make_fields(X, Y, Z):
        pa = boosted(X, Y, Z, -7.0, +v, False)
        pb = boosted(X, Y, Z, +7.0, -v, True)
        return (pa[0] + pb[0], pa[1] + pb[1], pa[2] + pb[2],
                pa[3] + pb[3])

    return _evolve3d(tfinal, make_fields, f"anti v={v}")


def run_binding(d_sep, tfinal=100.0):
    """Phase 3.2 method: single ball on the same grid -> threshold,
    then the at-rest anti pair at separation d_sep."""
    xs, fp = get_profile(W)
    print(f"profile: f(0)={fp[0]:.4f}", flush=True)

    def rest_ball(X, Y, Z, z0, anti):
        R = np.sqrt(X**2 + Y**2 + (Z - z0)**2)
        f = np.interp(R, xs, fp)
        phi1 = f
        phi2 = np.zeros_like(f)
        pi1 = np.zeros_like(f)
        pi2 = W * f
        if anti:
            pi2 = -pi2
        return phi1, phi2, pi1, pi2

    def single_fields(X, Y, Z):
        return rest_ball(X, Y, Z, 0.0, False)

    def pair_fields(X, Y, Z):
        pa = rest_ball(X, Y, Z, -d_sep / 2, False)
        pb = rest_ball(X, Y, Z, +d_sep / 2, True)
        return (pa[0] + pb[0], pa[1] + pb[1], pa[2] + pb[2],
                pa[3] + pb[3])

    srows, grid = _evolve3d(tfinal, single_fields, "single (threshold)")
    prows, _ = _evolve3d(tfinal, pair_fields, f"anti pair d={d_sep}")
    thr = 2.0 * srows[0]["E"]
    out = dict(
        separation=d_sep, tfinal=tfinal,
        E_single_t0=srows[0]["E"], threshold=thr,
        E_pair_t0=prows[0]["E"], E_pair_final=prows[-1]["E"],
        E_minus_threshold_t0=prows[0]["E"] - thr,
        E_minus_threshold_final=prows[-1]["E"] - thr,
        pair_final_maxamp=prows[-1]["maxamp"],
        pair_final_Rrms=prows[-1]["Rrms"],
        pair_rows=prows, single_rows=srows, grid=grid)
    print(f"BINDING d={d_sep}: threshold={thr:.2f} "
          f"E0-thr={out['E_minus_threshold_t0']:+.2f} "
          f"Efinal-thr={out['E_minus_threshold_final']:+.2f}",
          flush=True)
    return out


# ----------------------------------------------------------------------
# Output writers
# ----------------------------------------------------------------------
def write_result(payload):
    os.makedirs(RESULTS_DIR, exist_ok=True)
    cid = payload["cell_id"]
    jpath = os.path.join(RESULTS_DIR, cid + ".json")
    with open(jpath, "w") as f:
        json.dump(payload, f, indent=2)
    lines = [f"# Tier 1 cell {cid}", "",
             f"- case: {payload['case']}"
             + (f", velocity: {payload['velocity']}"
                if payload.get("velocity") is not None else "")
             + (f", separation: {payload['separation']}"
                if payload.get("separation") is not None else ""),
             f"- status: {payload['status']}",
             f"- classification: **{payload['classification']}**"]
    if payload["status"] == "entered_from_file":
        lines.append(f"- source: {payload['source']}")
        lines.append(f"- note: {payload['note']}")
    else:
        d = payload["diagnostics"]
        lines += ["",
                  "| diagnostic | value |", "|---|---|"]
        for k in sorted(d):
            if k == "Q_check":
                continue
            lines.append(f"| {k} | {d[k]} |")
        lines += ["", "## Classification reasons"]
        lines += [f"- {r}" for r in payload["classification_reasons"]]
    mpath = os.path.join(RESULTS_DIR, cid + ".md")
    with open(mpath, "w") as f:
        f.write("\n".join(lines) + "\n")
    print(f"WROTE {jpath}")
    print(f"WROTE {mpath}")
    return jpath, mpath


def entered_from_file(case, velocity, separation):
    if case == "binding":
        info = DONE_BINDING[float(separation)]
        payload = dict(
            cell_id=cell_id(case, separation=separation), tier=1,
            case=case, velocity=None, separation=float(separation),
            status="entered_from_file", classification="BINDING_POINT",
            source=info["source"],
            note=("Existing binding point from the Phase 3 curve; "
                  "not re-run."),
            diagnostics=dict(
                threshold=BINDING_THRESHOLD_PLAN,
                E_minus_threshold_t0=info["e_minus_thr_t0"],
                E_minus_threshold_t100=info["e_minus_thr_t100"]))
    else:
        info = DONE_CELLS[(case, float(velocity))]
        payload = dict(
            cell_id=cell_id(case, velocity=velocity), tier=1,
            case=case, velocity=float(velocity), separation=None,
            tfinal=info["tfinal"], status="entered_from_file",
            classification=info["classification"],
            source=info["source"], note=info["note"], diagnostics={})
    return payload


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--case", required=True,
                    choices=["inphase", "outofphase", "anti", "binding"])
    ap.add_argument("--velocity", type=float, default=None)
    ap.add_argument("--separation", type=float, default=None)
    ap.add_argument("--tfinal", type=float, default=None,
                    help="default: plan standard (collisions 100, "
                         "binding 100)")
    ap.add_argument("--force", action="store_true",
                    help="re-run even if the cell is marked done "
                         "in the plan")
    args = ap.parse_args()

    if args.case == "binding":
        if args.separation is None:
            ap.error("--separation is required for --case binding")
        key_done = float(args.separation) in DONE_BINDING
    else:
        if args.velocity is None:
            ap.error("--velocity is required for collision cases")
        key_done = (args.case, float(args.velocity)) in DONE_CELLS

    if key_done and not args.force:
        payload = entered_from_file(args.case, args.velocity,
                                    args.separation)
        write_result(payload)
        print(f"ENTERED FROM FILE: {payload['cell_id']} -> "
              f"{payload['classification']} (not re-run)")
        return 0

    tfinal = args.tfinal if args.tfinal is not None else 100.0
    t_start = time.time()
    base = dict(tier=1, case=args.case,
                velocity=(None if args.case == "binding"
                          else float(args.velocity)),
                separation=(float(args.separation)
                            if args.case == "binding" else None),
                tfinal=tfinal, status="completed_run",
                started_unix=t_start)

    if args.case == "binding":
        out = run_binding(float(args.separation), tfinal)
        payload = dict(base,
                       cell_id=cell_id("binding",
                                       separation=args.separation),
                       classification="BINDING_POINT",
                       classification_reasons=[
                           "binding cell: reports E(d) minus the "
                           "same-grid two-ball threshold; bound vs "
                           "unbound is read off the refined curve, "
                           "not a collision category"],
                       diagnostics={k: v for k, v in out.items()
                                    if k not in ("pair_rows",
                                                 "single_rows")},
                       history=out["pair_rows"],
                       grid=out["grid"])
    else:
        if args.case in ("inphase", "outofphase"):
            rows, grid = run_axisym(args.case, float(args.velocity),
                                    tfinal)
        else:
            rows, grid = run_anti(float(args.velocity), tfinal)
        cls, reasons, diag = classify(args.case, rows, rows[0]["maxamp"])
        payload = dict(base,
                       cell_id=cell_id(args.case,
                                       velocity=args.velocity),
                       classification=cls,
                       classification_reasons=reasons,
                       diagnostics=diag, history=rows, grid=grid)
    payload["duration_s"] = round(time.time() - t_start, 1)
    write_result(payload)
    print(f"RESULT {payload['cell_id']}: {payload['classification']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
