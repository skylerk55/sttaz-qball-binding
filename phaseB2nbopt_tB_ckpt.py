"""Tier 3 TRIAGE T-B driver — production BSSN code, MAP-STYLE initial data.

Design: phaseB2nbopt_tier3_design.md, section "Triage T-B"
(RECORDED Oct 27, 2026, BEFORE this driver was built; Skyler's
tap ~6:17 PM CDT). The cell: anti-phase, G=0, v=0.2 — the same
nominal cell as run #3 (production code + production ID;
verdict UNCLEAR) and Step 8 / Triage T-A (map code; MAP
PASS-THROUGH CONFIRMED). T-B changes ONLY the initial-data
construction, to isolate where the map-vs-production split
lives. Classification criteria: design section 3.1 verbatim,
via the T-B.3 registration; validity gates in T-B.2 (t=0 smoke
against BOTH parents' brackets before any full run). This
driver prints measurements only and NO verdict.

Base file: phaseB2nbopt_t3flip_ckpt.py (the Tier 3 flip-test
driver; itself from the validated V4/V5 lineage). Changes vs
that base (byte-diffed at build time; recorded here):
(1) this docstring;
(2) checkpoint filenames carry a tB prefix (no collision with
    the t3flip cell keys; the key still carries the full cell
    config incl. T, so a short smoke and the full run never
    share a checkpoint);
(3) MATTER BUILD replaced — the registered T-B swap (design
    T-B.1, item (i), the ONLY differing ID ingredient): the
    matter build is a VERBATIM transplant of Step 8's profile
    build (get_profile via solve_bvp, tol 1e-9; prof[w] =
    (xs, fp, np.gradient(fp, xs)), xs in [0,40] @ 8001 points)
    and Step 8's boosted(), from step8_collisions.py (original
    unmodified), bound to the production grid arrays (X, Y, Z),
    with the per-ball tuples of Step 8's anti call unchanged —
    A: (0.0, -7.0, +0.2, 0.85, 0.0, False);
    B: (0.0, +7.0, -0.2, 0.85, 0.0, True).
    Superposition = straight sums, as in both parents. Pi is
    then formed by the production line (Pi = dphi/dt /
    alpha_superposed; inert at G=0, where alpha = 1).
(4) print prefixes T3F -> TB (identity only).
Everything else is production, unchanged: the superposed-metric
build, BSSN evolution at G=0, L=15 cube, dx=0.30, dt=0.075,
Sommerfeld + sponge boundary (apply_boundaries), section 3.1
diagnostics with the R1 masked integrals, checkpoint every 50
steps (cell-keyed). Validated modules phaseB2nbopt_bssn.py /
phaseB2_bssn.py NOT modified.
Usage: python3 phaseB2nbopt_tB_ckpt.py case G v dx T [diag_every] [L]
"""
import numpy as np, sys, time, os
from scipy.interpolate import CubicSpline
from phaseB2_bssn import State, constraints, gamma_constraint, apply_boundaries, charge_energy, d, matter, unpack
from phaseB2nbopt_bssn import NB

from scipy.integrate import solve_bvp, cumulative_trapezoid
src = open('/home/hatch/workspace/research/sttaz-v2/phaseB2_matter_reduction.py').read()
exec(src[src.index('def V_of'):src.index('def solve_chain')])

case = sys.argv[1]
assert case in ('anti', 'inphase'), case
G = float(sys.argv[2]); v = float(sys.argv[3]); dx = float(sys.argv[4]); T = float(sys.argv[5])
diag_every = float(sys.argv[6]) if len(sys.argv) > 6 else 2.5
L = float(sys.argv[7]) if len(sys.argv) > 7 else 15.0
ANTI_B = (case == 'anti')

# ---- checkpoint config (cell-keyed; base pattern from v4lscan) ----
CKPT_EVERY = 50
_HERE = os.path.dirname(os.path.abspath(__file__))
_gstr = f"{int(round(G * 1000)):04d}"
_vstr = f"{int(round(v * 100)):03d}"
_tstr = f"{int(T)}" if T == int(T) else f"{T}"
_lstr = f"{L:g}"
CKPT = os.path.join(_HERE, f"phaseB2nbopt_tB_ckpt_{case}_G{_gstr}_v{_vstr}_L{_lstr}_T{_tstr}.npz")
CKPT_TMP = CKPT.replace('.npz', '.tmp.npz')
_dt_pre = 0.25 * dx
resume_step = 0
_resume = False
if os.path.exists(CKPT):
    _cfg = np.load(CKPT)
    _ok = (str(_cfg['case']) == case and float(_cfg['G']) == G and float(_cfg['v']) == v
           and float(_cfg['dx']) == dx and float(_cfg['T']) == T and float(_cfg['L']) == L)
    if _ok:
        resume_step = int(_cfg['step'])
        _resume = True
        print(f"RESUMED from checkpoint step {resume_step} (t={resume_step * _dt_pre:.2f})", flush=True)
    else:
        print("FRESH START (checkpoint config mismatch)", flush=True)
else:
    print("FRESH START (no checkpoint)", flush=True)

def save_ckpt(Sarr, step):
    np.savez(CKPT_TMP, S=Sarr, step=np.int64(step), case=np.str_(case),
             G=np.float64(G), v=np.float64(v), dx=np.float64(dx),
             T=np.float64(T), L=np.float64(L))
    os.replace(CKPT_TMP, CKPT)

def solve_chain(Gv):
    guess = None; out = None
    chain = [Gv] if Gv <= 0.001 else [0.001, 0.002, 0.003, Gv]
    for Gi in chain:
        out = static_solution(Gi, 1.0633, guess=guess); guess = out[5]
    return out

# ---- T-B transplant (1/2): Step 8 profile build, VERBATIM from
# step8_collisions.py (original unmodified). Placed before
# solve_chain(G) so its module-level `xs` is overwritten by the
# production radial grid below; prof[w] tables are the product.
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

t_start = time.time()
xs, f, alpha_s, a_s, w_phys, _ = solve_chain(G)
fs = CubicSpline(xs, f); al = CubicSpline(xs, alpha_s); aa = CubicSpline(xs, a_s)
fsd = fs.derivative()
n = int(round(2 * L / dx)) + 1
ax = np.linspace(-L, L, n)
X, Y, Z = np.meshgrid(ax, ax, ax, indexing='ij')

CENTERS = [(-7.0, +v, False), (+7.0, -v, ANTI_B)]

def ball_profiles(z0):
    """Radial profiles of the static solution centred at (0,0,z0):
    returns f_c, al_c, a_c, and unit-vector components (arrays)."""
    Xr = X; Yr = Y; Zr = Z - z0
    Rr = np.sqrt(Xr**2 + Yr**2 + Zr**2)
    Rc = np.clip(Rr, 0, 40)
    with np.errstate(invalid='ignore', divide='ignore'):
        nx_ = np.where(Rr > 0, Xr / np.maximum(Rr, 1e-30), 0.0)
        ny_ = np.where(Rr > 0, Yr / np.maximum(Rr, 1e-30), 0.0)
        nz_ = np.where(Rr > 0, Zr / np.maximum(Rr, 1e-30), 0.0)
    return fs(Rc), al(Rc), aa(Rc), nx_, ny_, nz_

# ---- superposed metric (deviations from flat) ----
gphys = None; al_sup = None
per_ball = []
for (z0, vv, anti) in CENTERS:
    fc, alc, aac, nxc, nyc, nzc = ball_profiles(z0)
    am1 = aac**2 - 1.0
    gc = [1 + am1 * nxc**2, am1 * nxc * nyc, am1 * nxc * nzc,
          1 + am1 * nyc**2, am1 * nyc * nzc, 1 + am1 * nzc**2]
    if gphys is None:
        gphys = [gc[0], gc[1], gc[2], gc[3], gc[4], gc[5]]
        al_sup = alc.copy()
    else:
        gphys = [gphys[0] + gc[0] - 1.0, gphys[1] + gc[1], gphys[2] + gc[2],
                 gphys[3] + gc[3] - 1.0, gphys[4] + gc[4], gphys[5] + gc[5] - 1.0]
        al_sup = al_sup + alc - 1.0
    per_ball.append((z0, vv, anti, fc))
det = (gphys[0] * (gphys[3] * gphys[5] - gphys[4]**2)
       - gphys[1] * (gphys[1] * gphys[5] - gphys[4] * gphys[2])
       + gphys[2] * (gphys[1] * gphys[4] - gphys[3] * gphys[2]))
chi = det ** (-1.0 / 3.0)
gt = [chi * g for g in gphys]
dgt = [[d(gt[k], q, dx, False) for q in range(3)] for k in range(6)]
from phaseB2_bssn import inv3, PAIR_IDX
ginv, _ = inv3(gt)
Gam = []
for i in range(3):
    acc = np.zeros_like(chi)
    for ll in range(3):
        for m in range(3):
            for k in range(3):
                gik = ginv[PAIR_IDX[(min(i, k), max(i, k))]]
                dl = dgt[PAIR_IDX[(min(m, k), max(m, k))]][ll]
                dm = dgt[PAIR_IDX[(min(ll, k), max(ll, k))]][m]
                dk = dgt[PAIR_IDX[(min(ll, m), max(ll, m))]][k]
                acc = acc + ginv[PAIR_IDX[(min(ll, m), max(ll, m))]] * 0.5 * gik * (dl + dm - dk)
    Gam.append(acc)
z = np.zeros_like(chi)

# ---- T-B transplant (2/2): Step 8 boosted(), VERBATIM from
# step8_collisions.py, bound to the production grid arrays
# (X, Y, Z above). Per-ball tuples = Step 8's anti call,
# unchanged: A (0.0, -7.0, +0.2, 0.85, 0.0, False);
# B (0.0, +7.0, -0.2, 0.85, 0.0, True). ----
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

_pa = boosted(0.0, -7.0, +0.2, 0.85, 0.0, False)
_pb = boosted(0.0, +7.0, -0.2, 0.85, 0.0, True)
phi1 = _pa[0] + _pb[0]; phi2 = _pa[1] + _pb[1]
dphi1 = _pa[2] + _pb[2]; dphi2 = _pa[3] + _pb[3]
Pi1 = dphi1 / al_sup; Pi2 = dphi2 / al_sup
arr = [chi] + gt + [z.copy()] + [z.copy()] * 6 + Gam + [al_sup] + [z.copy()] * 3 + [z.copy()] * 3 + [phi1, phi2] + [Pi1, Pi2]
st0 = State(arr)
S = np.stack(arr)
nb = NB(n)
mid = n // 2
print(f"TBopt case={case} G={G} v={v} dx={dx} L={L} n={n} w_phys={w_phys:.4f} "
      f"alpha_min={float(np.min(al_sup)):.4f} build={time.time()-t_start:.0f}s", flush=True)

if _resume:
    _data = np.load(CKPT)
    S = _data['S']
    print(f"checkpoint state loaded: S shape {S.shape}, resuming at step {resume_step}", flush=True)

try:
    del xs, f, alpha_s, a_s, fs, al, aa, fsd, gphys, al_sup, det, gt, dgt, ginv, Gam, per_ball, phi1, phi2, dphi1, dphi2
except NameError:
    pass

_cutoff_seen = [False]
def diagnostics(st, t):
    Q, E, maxamp = charge_energy(st, dx)
    _chi, _gt, _K, _At, _Gam, _alpha, _beta, _B, _phi, _Pi = unpack(st)
    _rho, _Si, _Sij, _Str, _Phi, _ = matter(st, dx, False)
    _sq = _chi ** (-1.5)
    _qden = 2 * _sq * (_phi[0] * _Pi[1] - _phi[1] * _Pi[0]) * dx**3
    _eden = _sq * _rho * dx**3
    Q_L = float(np.sum(_qden[Z < 0])); Q_R = float(np.sum(_qden[Z > 0]))
    Etot = float(np.sum(_eden))
    cen_z = float(np.sum(_eden * Z) / max(Etot, 1e-30))
    amp = np.sqrt(_phi[0]**2 + _phi[1]**2)
    ampL = np.where(Z < 0, amp, -1.0); ampR = np.where(Z > 0, amp, -1.0)
    iL = np.unravel_index(np.argmax(ampL), amp.shape)
    iR = np.unravel_index(np.argmax(ampR), amp.shape)
    zL = float(Z[iL]); zR = float(Z[iR]); aL = float(amp[iL]); aR = float(amp[iR])
    sep = zR - zL
    _mask = ((X**2 + Y**2 + (Z - zL)**2) <= 36.0) | ((X**2 + Y**2 + (Z - zR)**2) <= 36.0)
    E_m = float(np.sum(_eden[_mask]))
    Q_Lm = float(np.sum(_qden[_mask & (Z < 0)])); Q_Rm = float(np.sum(_qden[_mask & (Z > 0)]))
    cut = ""
    if (abs(zL) > 10.0 or abs(zR) > 10.0) and not _cutoff_seen[0]:
        _cutoff_seen[0] = True; cut = " CUTOFF-FIRST"
    elif abs(zL) > 10.0 or abs(zR) > 10.0:
        cut = " POST-CUTOFF"
    if t == 0.0:
        print(f"  half-space self-check t=0: Q_L+Q_R={Q_L + Q_R:.4f} vs charge_energy Q={Q:.4f}; "
              f"E halves sum={Etot:.4f} vs E={E:.4f}", flush=True)
    H, M, mr, _ = constraints(st, dx, G)
    gc, _ = gamma_constraint(st, dx)
    gxx_axis = st.a[1][:, mid, mid] / st.a[0][:, mid, mid]
    inv_gxx = 1.0 / gxx_axis
    sel = (np.abs(ax) >= 0.5) & (np.abs(ax) <= 11.0)
    min_inv = float(np.min(inv_gxx[sel]))
    a0 = float(st.a[17][mid, mid, mid])
    print(f"  t={t:.1f} Q={Q:.2f} E={E:.3f} max|phi|={maxamp:.4f} Q_L={Q_L:.2f} Q_R={Q_R:.2f} "
          f"E_m={E_m:.3f} Q_Lm={Q_Lm:.2f} Q_Rm={Q_Rm:.2f} "
          f"peakL z={zL:.2f} amp={aL:.4f} peakR z={zR:.2f} amp={aR:.4f} sep={sep:.2f} cen_z={cen_z:+.3f} "
          f"alpha0={a0:.4f} min(1-2m/r)~{min_inv:.4f} H_L2={H:.3e} M_L2={M:.3e} "
          f"H/maxrho={H/max(mr,1e-30):.3e} M/maxrho={M/max(mr,1e-30):.3e} GamC={gc:.3e}{cut} "
          f"elapsed={time.time()-t_start:.0f}s", flush=True)
    return dict(Q=Q, E=E, maxamp=maxamp, Q_L=Q_L, Q_R=Q_R, E_m=E_m, Q_Lm=Q_Lm, Q_Rm=Q_Rm,
                zL=zL, zR=zR, aL=aL, aR=aR, sep=sep, H=H, M=M, mr=mr)

diag = diagnostics(st0, 0.0)
diag0 = diag
dt = 0.25 * dx
nsteps = int(round(T / dt)); diag_steps = max(1, int(round(diag_every / dt)))
failed = False
for k in range(resume_step, nsteps):
    out = nb.rk4_step(S, dx, dt, G, periodic=False, gauge='1plog', eta=1.5, freeze_shift=False)
    S = out.copy()
    st = State([S[i] for i in range(28)])
    st = apply_boundaries(st, st0, X, Y, Z, dx, dt)
    S = np.stack(st.a)
    if not np.all(np.isfinite(S)):
        print(f"t={(k+1)*dt:.2f} NaN appeared; stopping", flush=True); failed = True; break
    if (k + 1) % CKPT_EVERY == 0:
        save_ckpt(S, k + 1)
        print(f"checkpoint step {k + 1}/{nsteps} saved", flush=True)
    if (k + 1) % diag_steps == 0 or k == nsteps - 1:
        diag = diagnostics(st, (k + 1) * dt)
if not failed:
    qmag0 = abs(diag0['Q_L']) + abs(diag0['Q_R']); qmag = abs(diag['Q_L']) + abs(diag['Q_R'])
    dE = 100 * (diag['E'] - diag0['E']) / abs(diag0['E'])
    dQm = 100 * (qmag - qmag0) / qmag0
    qmagm0 = abs(diag0['Q_Lm']) + abs(diag0['Q_Rm']); qmagm = abs(diag['Q_Lm']) + abs(diag['Q_Rm'])
    dEm = 100 * (diag['E_m'] - diag0['E_m']) / abs(diag0['E_m'])
    dQmm = 100 * (qmagm - qmagm0) / qmagm0
    print(f"TB FINAL t={T} Q={diag['Q']:.2f} E={diag['E']:.3f} (dE={dE:+.3f}%) "
          f"E_m={diag['E_m']:.3f} (dE_m={dEm:+.3f}%) |Qm_L|+|Qm_R|={qmagm:.2f} (dQmag_m={dQmm:+.3f}%) "
          f"|Q_L|+|Q_R|={qmag:.2f} (t=0 {qmag0:.2f}, dQmag={dQm:+.3f}%) "
          f"max|phi|={diag['maxamp']:.4f} peakL z={diag['zL']:.2f} amp={diag['aL']:.4f} "
          f"peakR z={diag['zR']:.2f} amp={diag['aR']:.4f} sep={diag['sep']:.2f}", flush=True)
    print("TB: measurement run — NO driver verdict (classification recorded in the results/status files)", flush=True)
else:
    print("TB RUN FAILED (NaN) — classification UNCLEAR per design section 3", flush=True)
print("DONE", flush=True)
if os.path.exists(CKPT):
    os.remove(CKPT)
