"""
STTAZ v2 — Tier 3 TRIAGE T-A driver (registered Oct 27, 2026 in
phaseB2nbopt_tier3_design.md, section Triage T-A, BEFORE launch).

PURPOSE: re-run the Step 8 anti-Q-ball cell (the run the map
PASS-THROUGH verdict rests on; entered-from-file into Tier 1/2)
in its own code, at production spacing (dx=0.30 — Step 8's native
spacing; see design T-A.1 premise correction), with
production-grade diagnostic cadence, to test whether the map
classification survives fine trajectory diagnostics
(final-third sep slope vs the +0.05 bar; turnaround test —
design T-A.4).

PROVENANCE: copy of step8_collisions.py (Oct 24, 2026; original
NOT modified). Physics, grid, box, boundary, dt, initial data,
T: byte-identical to the original. DIFFS, in full:
  1. Runs ONLY the anti case (original line-137 call, unchanged
     arguments); the glancing and unequal cases are not run
     (not the cell in dispute).
  2. Diagnostics (the original totals(), read-only) are computed
     and printed every 21 steps (t spacing 2.52) and at the
     original gate cadence (abs(t % 25) < dt/2, flagged [GATE])
     and at the final step; rows are printed as produced (the
     original printed them at the end) and carry an appended
     sep column (peakR_z - peakL_z, from the same totals row).
  3. Checkpointing (house pattern): every 100 steps, phi1, phi2,
     pi1, pi2, a1, a2 + step + config are saved to
     step8_triageA_ckpt.npz via temp file + os.replace; on start,
     an exact-config checkpoint is resumed (RESUMED line
     printed), otherwise a fresh start with the reason printed.
     Checkpoint file removed on successful DONE. If resumed, the
     SUMMARY line describes the final segment's rows only; the
     verdict record is the appended output file's rows.
Grid: x,y in [-12,12], z in [-24,24], dx=0.30, dt=0.12, T=100.
Boundary: phi=0 on outer faces (reflecting; claims only to t=100).
"""
import os

import numpy as np
from scipy.integrate import solve_bvp, simpson

# ENV-COMPAT (recorded Oct 27, 2026, Tier 3 results file): venv numpy is
# 2.5.4; numpy 2.0 removed np.trapz (renamed np.trapezoid, identical rule).
# Alias restores the original diagnostic line unchanged; verified by the
# T-A.4 validity gate against Step 8's printed gate rows.
if not hasattr(np, "trapz"):
    np.trapz = np.trapezoid

m, lam, gam = 1.0, 1.0, 0.5

def get_profile(w, R=40.0, n=800):
    x = np.linspace(0, R, n)
    def fun(x, y):
        f, fp = y
        base = (m*m - w*w)*f - 2*lam*f**3 + 3*gam*f**5
        d2 = np.where(x > 1e-10, base - 2*fp/np.maximum(x, 1e-10), base/3.0)
        return np.vstack((fp, d2))
    sol = solve_bvp(fun, lambda a, b: np.array([a[1], b[0]]), x,
                    np.vstack((0.95*np.exp(-(x/4)**2)+0.05, np.zeros_like(x))),
                    tol=1e-9, max_nodes=20000)
    xs = np.linspace(0, 40, 8001)
    return xs, sol.sol(xs)[0]

prof = {}
for w in (0.85, 0.90):
    xs, fp = get_profile(w)
    prof[w] = (xs, fp, np.gradient(fp, xs))
    print(f"profile w={w}: f(0)={fp[0]:.4f}", flush=True)

dx = 0.30
ax = np.arange(-12.0, 12.0 + dx/2, dx)
ay = np.arange(-12.0, 12.0 + dx/2, dx)
az = np.arange(-24.0, 24.0 + dx/2, dx)
X, Y, Z = np.meshgrid(ax, ay, az, indexing='ij')
dt = 0.4 * dx
T = 100.0; steps = int(T / dt)
print(f"grid: {len(ax)}x{len(ay)}x{len(az)} = {len(ax)*len(ay)*len(az)} points, dt={dt:.3f}, steps={steps}", flush=True)

def laplacian(u):
    lap = np.zeros_like(u)
    lap[1:-1, :, :] += (u[2:, :, :] - 2*u[1:-1, :, :] + u[:-2, :, :]) / dx**2
    lap[:, 1:-1, :] += (u[:, 2:, :] - 2*u[:, 1:-1, :] + u[:, :-2, :]) / dx**2
    lap[:, :, 1:-1] += (u[:, :, 2:] - 2*u[:, :, 1:-1] + u[:, :, :-2]) / dx**2
    return lap

def accel(a, b):
    s = a*a + b*b
    coef = (m*m - 2*lam*s + 3*gam*s*s)
    return laplacian(a) - coef*a, laplacian(b) - coef*b

def totals(a, b, pa, pb):
    s = a*a + b*b
    V = m*m*s - lam*s**2 + gam*s**3
    ga = np.gradient(a, dx, axis=0); ga2 = np.gradient(a, dx, axis=1); ga3 = np.gradient(a, dx, axis=2)
    gb = np.gradient(b, dx, axis=0); gb2 = np.gradient(b, dx, axis=1); gb3 = np.gradient(b, dx, axis=2)
    edens = (pa**2+pb**2) + (ga**2+ga2**2+ga3**2) + (gb**2+gb2**2+gb3**2) + V
    E = simpson(simpson(simpson(edens, az, axis=2), ay, axis=1), ax, axis=0)
    qdens = a*pb - b*pa
    Q = 2.0 * simpson(simpson(simpson(qdens, az, axis=2), ay, axis=1), ax, axis=0)
    # charge per z-slice, then split at z=0
    qz = 2.0 * simpson(simpson(qdens, ay, axis=1), ax, axis=0)
    QL = np.trapz(qz[az < 0], az[az < 0]); QR = np.trapz(qz[az > 0], az[az > 0])
    wgt = s
    norm = simpson(simpson(simpson(wgt, az, axis=2), ay, axis=1), ax, axis=0)
    mx = simpson(simpson(simpson(wgt*X**2, az, axis=2), ay, axis=1), ax, axis=0) / norm
    my = simpson(simpson(simpson(wgt*Y**2, az, axis=2), ay, axis=1), ax, axis=0) / norm
    mz = simpson(simpson(simpson(wgt*Z**2, az, axis=2), ay, axis=1), ax, axis=0) / norm
    Rrms = np.sqrt(mx + my + mz)
    amp = np.hypot(a, b)
    maxamp = np.max(amp)
    # peak in each half: max amplitude and its (x,y,z)
    halfL = np.where(Z < 0, amp, -1.0); halfR = np.where(Z > 0, amp, -1.0)
    iL = np.unravel_index(np.argmax(halfL), amp.shape); iR = np.unravel_index(np.argmax(halfR), amp.shape)
    return (E, Q, QL, QR, Rrms, maxamp,
            (ax[iL[0]], ay[iL[1]], az[iL[2]], amp[iL]),
            (ax[iR[0]], ay[iR[1]], az[iR[2]], amp[iR]))

def boosted(x0, z0, v, w, phase=0.0, anti=False):
    xs, fp, fpd = prof[w]
    g = 1.0 / np.sqrt(1 - v*v)
    DX = X - x0; DZ = Z - z0
    R = np.sqrt(DX**2 + Y**2 + (g*DZ)**2)
    Theta = -w * g * v * DZ + phase
    f = np.interp(R, xs, fp)
    fpr = np.interp(R, xs, fpd)
    # dR/dt at t=0: centre moves with v in z, so dR/dt = -g^2 v DZ / R (for the z part)
    dRdt = np.where(R > 1e-9, -g*g * v * DZ / np.maximum(R, 1e-9), 0.0)
    re = np.cos(Theta); im = np.sin(Theta)
    phi1 = f * re; phi2 = f * im
    A = fpr * dRdt; B = w * g * f
    pi1 = A * re - B * im
    pi2 = A * im + B * re
    if anti:
        phi2 = -phi2; pi2 = -pi2
    return phi1, phi2, pi1, pi2

CKPT = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                    "step8_triageA_ckpt.npz")
CONFIG = dict(case="anti_v0.2_step8_triageA", dx=dx, dt=dt, T=T,
              steps=steps)

def ckpt_save(step, phi1, phi2, pi1, pi2, a1, a2):
    tmp = CKPT + ".tmp"
    # CKPT-FIX (recorded Oct 27, 2026, Tier 3 results file): np.savez appends
    # ".npz" to a filename not ending in .npz, so saving to the ".tmp" name
    # wrote a different file and os.replace failed; save via a file handle.
    with open(tmp, "wb") as fh:
        np.savez(fh, step=step, phi1=phi1, phi2=phi2, pi1=pi1, pi2=pi2,
                 a1=a1, a2=a2, **CONFIG)
    os.replace(tmp, CKPT)

def print_row(t, row, gate=False):
    E, Q, QL, QR, Rr, mx, pL, pR = row
    sep = pR[2] - pL[2]
    tag = " [GATE]" if gate else ""
    print(f"t={t:5.1f}: E={E:7.2f} Q={Q:7.2f} Q_L={QL:7.2f} Q_R={QR:7.2f} Rrms={Rr:5.2f} max|phi|={mx:.3f} peakL=({pL[0]:.1f},{pL[1]:.1f},{pL[2]:.1f},{pL[3]:.3f}) peakR=({pR[0]:.1f},{pR[1]:.1f},{pR[2]:.1f},{pR[3]:.3f}) sep={sep:5.2f}{tag}", flush=True)

def evolve(label, ball_a, ball_b):
    start = 0
    state = None
    if os.path.exists(CKPT):
        try:
            z = np.load(CKPT)
            ok = (int(z["step"]) > 0
                  and all(str(z[k]) == str(v) or float(z[k]) == float(v)
                          for k, v in CONFIG.items() if k != "case")
                  and str(z["case"]) == CONFIG["case"])
            if ok:
                state = z
                start = int(z["step"])
        except Exception:
            state = None
    rows = []
    if state is not None:
        phi1, phi2 = state["phi1"].copy(), state["phi2"].copy()
        pi1, pi2 = state["pi1"].copy(), state["pi2"].copy()
        a1, a2 = state["a1"].copy(), state["a2"].copy()
        print(f"RESUMED from checkpoint step {start} (t={start*dt:.2f})", flush=True)
        print(f"--- {label} resumed ---", flush=True)
    else:
        if os.path.exists(CKPT):
            print("FRESH START (checkpoint present but config mismatch or unreadable)", flush=True)
        else:
            print("FRESH START (no checkpoint)", flush=True)
        pa = boosted(*ball_a); pb = boosted(*ball_b)
        phi1, phi2 = pa[0] + pb[0], pa[1] + pb[1]
        pi1, pi2 = pa[2] + pb[2], pa[3] + pb[3]
        row0 = totals(phi1, phi2, pi1, pi2)
        rows.append((0.0, *row0))
        print_row(0.0, row0)
        print(f"--- {label} t=0 done ---", flush=True)
        a1, a2 = accel(phi1, phi2)
    for k in range(start+1, steps+1):
        pi1 += 0.5*dt*a1; pi2 += 0.5*dt*a2
        phi1 += dt*pi1; phi2 += dt*pi2
        for arr in (phi1, phi2):
            arr[0, :, :] = 0.0; arr[-1, :, :] = 0.0; arr[:, 0, :] = 0.0; arr[:, -1, :] = 0.0; arr[:, :, 0] = 0.0; arr[:, :, -1] = 0.0
        a1, a2 = accel(phi1, phi2)
        pi1 += 0.5*dt*a1; pi2 += 0.5*dt*a2
        t = k*dt
        gate = abs(t % 25) < dt/2
        if k % 21 == 0 or gate or k == steps:
            row = totals(phi1, phi2, pi1, pi2)
            rows.append((t, *row))
            print_row(t, row, gate=gate)
        if k % 100 == 0:
            ckpt_save(k, phi1, phi2, pi1, pi2, a1, a2)
            print(f"checkpoint step {k}/{steps} saved", flush=True)
    print(f"\n=== {label} ===")
    Es = [x[1] for x in rows]; Qs = [x[2] for x in rows]
    print(f"SUMMARY {label}: E drift {(max(Es)-min(Es))/Es[0]*100:.3f}% | Q drift {(max(Qs)-min(Qs))/Qs[0]*100:.3f}% (abs, total Q may be ~0) | final Q_L={rows[-1][3]:.1f} Q_R={rows[-1][4]:.1f} max|phi|={rows[-1][6]:.3f} Rrms={rows[-1][5]:.2f} peakL={rows[-1][7]} peakR={rows[-1][8]}")
    if os.path.exists(CKPT):
        os.remove(CKPT)
    return rows

# (x0, z0, v, w, phase, anti) — the original step8 line-137 anti call, unchanged
evolve("anti-Q-ball w=+0.85 vs -0.85, head-on, v=0.2 [TRIAGE A]", (0.0, -7.0, +0.2, 0.85, 0.0, False), (0.0, +7.0, -0.2, 0.85, 0.0, True))
print("\nDONE")
