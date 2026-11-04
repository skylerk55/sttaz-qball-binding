"""
STTAZ v2 — Step 8: glancing, unequal, and anti-Q-ball collisions (full 3D).
Step 5 was head-on, identical, axisymmetric. Step 8 breaks those limits:
  1. Glancing: identical w=0.85, v=0.2, impact parameter b=3 in x
     (centres (0,0,-7) and (3,0,+7)).
  2. Unequal: w=0.85 (large) vs w=0.90 (smaller), head-on, v=0.2, in-phase.
  3. Anti-Q-ball: w=+0.85 vs w=-0.85 (complex-conjugate second ball),
     head-on, v=0.2. Total Q ~ 0; if it annihilates, charge should
     vanish from both sides and max|phi| should collapse as energy
     goes into radiation; if it bounces/passes, +/- charge survives.
Boosted initial data follows Step 5 exactly (Lorentz-boosted profile
superposition, Theta = w*gamma*(t - v*(z-z0)) at t=0).
Grid: x,y in [-12,12], z in [-24,24], dx=0.30, dt=0.12, T=100.
Boundary: phi=0 on outer faces (reflecting; claims only to t=100).
Diagnostics: E, Q, Q_left (z<0) / Q_right (z>0), Rrms, max|phi|,
peak position and amplitude in each half (max over x,y at each z-half).
"""
import numpy as np
from scipy.integrate import solve_bvp, simpson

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

def evolve(label, ball_a, ball_b):
    pa = boosted(*ball_a); pb = boosted(*ball_b)
    phi1, phi2 = pa[0] + pb[0], pa[1] + pb[1]
    pi1, pi2 = pa[2] + pb[2], pa[3] + pb[3]
    rows = [(0.0, *totals(phi1, phi2, pi1, pi2))]
    print(f"--- {label} t=0 done ---", flush=True)
    a1, a2 = accel(phi1, phi2)
    for k in range(1, steps+1):
        pi1 += 0.5*dt*a1; pi2 += 0.5*dt*a2
        phi1 += dt*pi1; phi2 += dt*pi2
        for arr in (phi1, phi2):
            arr[0, :, :] = 0.0; arr[-1, :, :] = 0.0; arr[:, 0, :] = 0.0; arr[:, -1, :] = 0.0; arr[:, :, 0] = 0.0; arr[:, :, -1] = 0.0
        a1, a2 = accel(phi1, phi2)
        pi1 += 0.5*dt*a1; pi2 += 0.5*dt*a2
        t = k*dt
        if abs(t % 25) < dt/2 or k == steps:
            rows.append((t, *totals(phi1, phi2, pi1, pi2)))
            print(f"  {label} t={t:.1f} done", flush=True)
    print(f"\n=== {label} ===")
    for t, E, Q, QL, QR, Rr, mx, pL, pR in rows:
        print(f"t={t:5.1f}: E={E:7.2f} Q={Q:7.2f} Q_L={QL:7.2f} Q_R={QR:7.2f} Rrms={Rr:5.2f} max|phi|={mx:.3f} peakL=({pL[0]:.1f},{pL[1]:.1f},{pL[2]:.1f},{pL[3]:.3f}) peakR=({pR[0]:.1f},{pR[1]:.1f},{pR[2]:.1f},{pR[3]:.3f})")
    Es = [x[1] for x in rows]; Qs = [x[2] for x in rows]
    print(f"SUMMARY {label}: E drift {(max(Es)-min(Es))/Es[0]*100:.3f}% | Q drift {(max(Qs)-min(Qs))/Qs[0]*100:.3f}% (abs, total Q may be ~0) | final Q_L={rows[-1][3]:.1f} Q_R={rows[-1][4]:.1f} max|phi|={rows[-1][6]:.3f} Rrms={rows[-1][5]:.2f} peakL={rows[-1][7]} peakR={rows[-1][8]}")
    return rows

# (x0, z0, v, w, phase, anti)
evolve("glancing b=3, in-phase, v=0.2", (0.0, -7.0, +0.2, 0.85, 0.0, False), (3.0, +7.0, -0.2, 0.85, 0.0, False))
evolve("unequal w=0.85 vs 0.90, head-on, in-phase, v=0.2", (0.0, -7.0, +0.2, 0.85, 0.0, False), (0.0, +7.0, -0.2, 0.90, 0.0, False))
evolve("anti-Q-ball w=+0.85 vs -0.85, head-on, v=0.2", (0.0, -7.0, +0.2, 0.85, 0.0, False), (0.0, +7.0, -0.2, 0.85, 0.0, True))
print("\nDONE")
