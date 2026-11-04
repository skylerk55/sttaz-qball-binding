"""GR settled-vs-settled dip driver — at-rest anti pair, settle protocol.

Design: phaseB2nbopt_gr_dip_settled_design.md (written Oct 27, 2026,
BEFORE any run of this experiment; authorized by Skyler Oct 27,
2026). Verdict criteria live in the design (section 6); this driver
prints measurements only and NO verdict. The analysis re-derives
t_s and every section 5 gate from the printed rows (design
section 3.3); the driver's own summary block is a cross-check only.

Base file: phaseB2nbopt_t3dip_ckpt.py (the validated Tier 3 dip
lineage, copied Oct 28, 2026). Changes vs t3dip — exactly the
three registered in design section 2.1 (byte-diffed at build
time; recorded here):
(1) checkpoint filenames carry a t3dipsettled prefix and the
    (G, d, dx, T, L) key (d in the key, as in the parent pattern;
    cells can never resume each other's checkpoints);
(2) ONLINE SETTLE CHECK (design section 3.1) evaluated on the
    printed diagnostics rows: candidate t_s is the first print
    time with t_s >= 50 at which, over the trailing window
    W = the 11 prints ending at t_s (span <= 25 t at the 2.5
    cadence): (S1) |least-squares slope of E_m over W| <= 0.02/t;
    (S2) each peak amp within +/-2% of its W-mean at every print;
    (S3) |sep - sep(first print of W)| <= 0.6 at every print;
    (S4) H/maxrho and M/maxrho < 1e-2 at every print. When the
    rule first fires, the driver continues exactly 25 t (the
    measurement window) and stops; settle checks are evaluated
    only at prints with t <= 175 — if none fires, the run ends
    at the argv T hard stop (T=200 in production). The check is
    a stopping rule on printed diagnostics only: it changes no
    evolution, gauge, boundary, or integrand;
(3) final block prints measurements only (design sections
    2.1(3)/3.2/5): t_s (or NONE), settle-window and
    measurement-window means of E_m and whole-box E, the window
    ranges, and the section 5 gate quantities over the
    measurement window (max H/maxrho, max M/maxrho, min peak
    amps, max |cen_z|, sep excursion vs the t=0 sep, masked
    charge magnitude at window end vs t=0). To carry those
    quantities the diagnostics dict additionally returns cen_z,
    GamC, H/maxrho, M/maxrho — values the parent's diagnostics
    already computes and prints; no integrand is changed.
Everything else — the superposition build, evolution, gauge,
boundary, RK4, diagnostics set and print format, checkpoint
cadence (every 50 steps, atomic temp+rename) — is inherited
UNCHANGED from t3dip (whose own lineage record follows below).
Validated modules phaseB2nbopt_bssn.py / phaseB2_bssn.py NOT
modified.
Usage: python3 phaseB2nbopt_t3dipsettled_ckpt.py G d dx T [diag_every] [L]

---- parent (t3dip) lineage record, retained verbatim ----
Tier 3 binding-dip driver — at-rest anti pair energetics, measurements only.

Design: phaseB2nbopt_tier3_design.md section 4 (written BEFORE this
driver, approved through to execution by Skyler Oct 27, 2026).
Confirmation criteria live in the design (section 4.4); this driver
prints measurements only and NO verdict.

Base file: phaseB2nbopt_t3flip_ckpt.py (itself a recorded copy of
the validated v4lscan lineage). Changes vs t3flip (byte-diffed at
build time; recorded here):
(1) this docstring;
(2) CLI: G d dx T [diag_every] [L] — the pair is the AT-REST ANTI
    pair at separation d (centres z = -/+ d/2), the Phase 3 / Tier 1
    binding configuration; v is identically 0 (no boost, no phase
    gradient). d = 0 selects the SINGLE-BALL reference build (one
    ball at the origin, anti flag off) for the same-code threshold;
(3) checkpoint filenames carry a t3dip prefix and the (G, d, T, L)
    key;
(4) T = 0 is build-only: print the t=0 diagnostics and exit (the
    design's E0 set);
(5) REVISION Oct 27, 2026 (diagnostics only, BEFORE any production
    run; basis in phaseB2nbopt_tier3_design.md "Revision R1"):
    diagnostics additionally print peak-following masked integrals
    E_m, Q_Lm, Q_Rm (same integrands, union of two radius-6 spheres
    on the current peaks) — see the t3flip docstring for the
    whole-box drain the smokes found in this geometry. Drift and
    the design's evolution-set dip judgement use the masked
    quantities; whole-box values are still printed;
(4) BUILD replaced: two-ball superposition initial data (design
    section 2.2). Matter: the Tier 1/2 prescription
    (map_tier1_sweep.py run_anti boosted()) — Lorentz-contracted
    static profile, phase gradient Theta = -w_phys * Lg * vv * (z-z0),
    per-ball (phi, dphi/dt) built from the profile and its spline
    derivative, ANTI ball = conjugate (phi2, dphi2 sign-flipped).
    Metric (G>0): superposition of the validated single-ball build's
    deviations from flat (physical metric components and lapse),
    chi from the exact determinant, GamT rebuilt by the base build's
    own loop verbatim. Pi = (dphi/dt) / alpha_superposed pointwise
    (the base build's convention Pi2 = w f / alpha, applied locally).
    At G=0 this degenerates exactly to flat metric + matter
    superposition (the V4 route). Single-ball limit is NOT claimed;
    the t=0 gates in the design (section 2.5) are the check.
(5) DIAGNOSTICS replaced: whole-box Q/E by the unmodified
    charge_energy; half-space charges Q_L/Q_R from the SAME charge
    integrand (L-scan replication, self-checked at t=0); per-half
    |phi| peaks + z (Tier 1 peak convention); separation; energy
    centroid z; CUTOFF flag when a peak first passes |z|=10; the
    V6 constraint quantities (H_L2, M_L2, GamC, H/maxrho, M/maxrho)
    and min(1-2m/r) axis diagnostic retained from the base prints.
(6) final block prints measurements + drift percentages only.
Evolution, gauge, boundary, RK4, and all integrands are inherited
UNCHANGED. Validated modules phaseB2nbopt_bssn.py / phaseB2_bssn.py
NOT modified.
Usage: python3 phaseB2nbopt_t3flip_ckpt.py case G v dx T [diag_every] [L]
"""
import numpy as np, sys, time, os
from scipy.interpolate import CubicSpline
from phaseB2_bssn import State, constraints, gamma_constraint, apply_boundaries, charge_energy, d, matter, unpack
from phaseB2nbopt_bssn import NB

from scipy.integrate import solve_bvp, cumulative_trapezoid
src = open('/home/hatch/workspace/research/sttaz-v2/phaseB2_matter_reduction.py').read()
exec(src[src.index('def V_of'):src.index('def solve_chain')])

G = float(sys.argv[1]); dsep = float(sys.argv[2]); v = 0.0; dx = float(sys.argv[3]); T = float(sys.argv[4])
diag_every = float(sys.argv[5]) if len(sys.argv) > 5 else 2.5
L = float(sys.argv[6]) if len(sys.argv) > 6 else 15.0
ANTI_B = True

# ---- checkpoint config (cell-keyed; base pattern from v4lscan) ----
CKPT_EVERY = 50
_HERE = os.path.dirname(os.path.abspath(__file__))
_gstr = f"{int(round(G * 1000)):04d}"
_dstr = f"{dsep:g}"
_tstr = f"{int(T)}" if T == int(T) else f"{T}"
_lstr = f"{L:g}"
CKPT = os.path.join(_HERE, f"phaseB2nbopt_t3dipsettled_ckpt_G{_gstr}_d{_dstr}_L{_lstr}_T{_tstr}.npz")
CKPT_TMP = CKPT.replace('.npz', '.tmp.npz')
_dt_pre = 0.25 * dx
resume_step = 0
_resume = False
if os.path.exists(CKPT):
    _cfg = np.load(CKPT)
    _ok = (float(_cfg['G']) == G and float(_cfg['dsep']) == dsep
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
    np.savez(CKPT_TMP, S=Sarr, step=np.int64(step), dsep=np.float64(dsep),
             G=np.float64(G), v=np.float64(0.0), dx=np.float64(dx),
             T=np.float64(T), L=np.float64(L))
    os.replace(CKPT_TMP, CKPT)

def solve_chain(Gv):
    guess = None; out = None
    chain = [Gv] if Gv <= 0.001 else [0.001, 0.002, 0.003, Gv]
    for Gi in chain:
        out = static_solution(Gi, 1.0633, guess=guess); guess = out[5]
    return out

t_start = time.time()
xs, f, alpha_s, a_s, w_phys, _ = solve_chain(G)
fs = CubicSpline(xs, f); al = CubicSpline(xs, alpha_s); aa = CubicSpline(xs, a_s)
fsd = fs.derivative()
n = int(round(2 * L / dx)) + 1
ax = np.linspace(-L, L, n)
X, Y, Z = np.meshgrid(ax, ax, ax, indexing='ij')

if dsep == 0.0:
    CENTERS = [(0.0, 0.0, False)]
else:
    CENTERS = [(-dsep / 2, 0.0, False), (+dsep / 2, 0.0, ANTI_B)]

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

# ---- superposed matter (Tier 1/2 boosted prescription) ----
Lg = 1.0 / np.sqrt(1.0 - v * v) if v > 0 else 1.0
phi1 = np.zeros_like(chi); phi2 = np.zeros_like(chi)
dphi1 = np.zeros_like(chi); dphi2 = np.zeros_like(chi)
for (z0, vv, anti, fc) in per_ball:
    DZ = Z - z0
    R = np.sqrt(X**2 + Y**2 + (Lg * DZ)**2)
    Rc = np.clip(R, 0, 40)
    fb = fs(Rc); fpb = fsd(Rc)
    Theta = -w_phys * Lg * vv * DZ
    re, im = np.cos(Theta), np.sin(Theta)
    dRdt = np.where(R > 1e-9, -Lg * Lg * vv * DZ / np.maximum(R, 1e-9), 0.0)
    A = fpb * dRdt
    B = w_phys * Lg * fb
    p1 = fb * re; p2 = fb * im
    dp1 = A * re - B * im
    dp2 = A * im + B * re
    if anti:
        p2 = -p2; dp2 = -dp2
    phi1 = phi1 + p1; phi2 = phi2 + p2
    dphi1 = dphi1 + dp1; dphi2 = dphi2 + dp2
Pi1 = dphi1 / al_sup; Pi2 = dphi2 / al_sup
arr = [chi] + gt + [z.copy()] + [z.copy()] * 6 + Gam + [al_sup] + [z.copy()] * 3 + [z.copy()] * 3 + [phi1, phi2] + [Pi1, Pi2]
st0 = State(arr)
S = np.stack(arr)
nb = NB(n)
mid = n // 2
print(f"T3Dopt G={G} d={dsep} dx={dx} L={L} n={n} w_phys={w_phys:.4f} "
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
                zL=zL, zR=zR, aL=aL, aR=aR, sep=sep, H=H, M=M, mr=mr,
                cen_z=cen_z, GamC=gc, Hmr=H/max(mr, 1e-30), Mmr=M/max(mr, 1e-30))

diag = diagnostics(st0, 0.0)
diag0 = diag
if T == 0.0:
    print(f"T3D BUILD-ONLY t=0: Q={diag['Q']:.4f} E={diag['E']:.4f} Q_L={diag['Q_L']:.4f} Q_R={diag['Q_R']:.4f} "
          f"max|phi|={diag['maxamp']:.4f} H_L2={diag['H']:.3e} H/maxrho={diag['H']/max(diag['mr'],1e-30):.3e}", flush=True)
    print("DONE", flush=True)
    sys.exit(0)
dt = 0.25 * dx
nsteps = int(round(T / dt)); diag_steps = max(1, int(round(diag_every / dt)))
failed = False
# ---- settle protocol (design section 3; header changes (2)/(3)) ----
rows = [(0.0, diag0)]
settle_ts = None
stop_time = None

def settle_check(rows):
    """Design section 3.1 on the printed rows: returns the candidate
    t_s (the last row's time) if the rule fires on the trailing
    11-print window, else None."""
    if len(rows) < 11:
        return None
    W = rows[-11:]
    t_s = W[-1][0]
    if t_s < 50.0 or t_s > 175.0 + 1e-9:
        return None
    if t_s - W[0][0] > 25.0 + 1e-9:
        return None
    tt = np.array([r[0] for r in W]); em = np.array([r[1]['E_m'] for r in W])
    if abs(np.polyfit(tt, em, 1)[0]) > 0.02:
        return None
    for key in ('aL', 'aR'):
        vals = np.array([r[1][key] for r in W]); mean = vals.mean()
        if np.any(np.abs(vals - mean) > 0.02 * mean):
            return None
    sep0 = W[0][1]['sep']
    if any(abs(r[1]['sep'] - sep0) > 0.6 for r in W):
        return None
    if any(r[1]['Hmr'] >= 1e-2 or r[1]['Mmr'] >= 1e-2 for r in W):
        return None
    return t_s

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
    t_now = (k + 1) * dt
    due_diag = (k + 1) % diag_steps == 0 or k == nsteps - 1
    if stop_time is not None and t_now >= stop_time - 1e-12:
        due_diag = True
    if due_diag:
        diag = diagnostics(st, t_now)
        rows.append((t_now, diag))
        if settle_ts is None:
            fired = settle_check(rows)
            if fired is not None:
                settle_ts = fired
                stop_time = fired + 25.0
                print(f"T3DS SETTLE RULE FIRED (driver online check; analysis "
                      f"re-derives per design 3.3): t_s={settle_ts:.2f}; "
                      f"continuing to t={stop_time:.2f}", flush=True)
    if stop_time is not None and t_now >= stop_time - 1e-12:
        break
if not failed:
    t_end = rows[-1][0]
    qmagm0 = abs(diag0['Q_Lm']) + abs(diag0['Q_Rm'])
    print(f"T3DS FINAL t={t_end:.2f} settle_t_s="
          f"{'NONE' if settle_ts is None else f'{settle_ts:.2f}'} "
          f"(hard stop T={T})", flush=True)
    if settle_ts is not None:
        i_ts = next(i for i, r in enumerate(rows) if r[0] == settle_ts)
        W = rows[max(0, i_ts - 10):i_ts + 1]
        M = rows[i_ts:]
        emW = np.array([r[1]['E_m'] for r in W]); eW = np.array([r[1]['E'] for r in W])
        emM = np.array([r[1]['E_m'] for r in M]); eM = np.array([r[1]['E'] for r in M])
        print(f"T3DS settle window W=[{W[0][0]:.2f},{W[-1][0]:.2f}] ({len(W)} prints): "
              f"mean E_m={emW.mean():.4f} mean E={eW.mean():.4f} "
              f"E_m range={emW.max() - emW.min():.4f}", flush=True)
        print(f"T3DS measurement window M=[{M[0][0]:.2f},{M[-1][0]:.2f}] ({len(M)} prints): "
              f"mean E_m={emM.mean():.4f} mean E={eM.mean():.4f} "
              f"E_m range={emM.max() - emM.min():.4f} E range={eM.max() - eM.min():.4f}", flush=True)
        qmagm_end = abs(M[-1][1]['Q_Lm']) + abs(M[-1][1]['Q_Rm'])
        dQmm = 100 * (qmagm_end - qmagm0) / qmagm0
        print(f"T3DS section-5 quantities over M: max H/maxrho="
              f"{max(r[1]['Hmr'] for r in M):.3e} max M/maxrho="
              f"{max(r[1]['Mmr'] for r in M):.3e} min ampL="
              f"{min(r[1]['aL'] for r in M):.4f} min ampR="
              f"{min(r[1]['aR'] for r in M):.4f} max |cen_z|="
              f"{max(abs(r[1]['cen_z']) for r in M):.4f} max |sep - sep(t=0)|="
              f"{max(abs(r[1]['sep'] - diag0['sep']) for r in M):.4f} "
              f"|Qm_L|+|Qm_R| end of M={qmagm_end:.2f} (t=0 {qmagm0:.2f}, "
              f"dQmag_m={dQmm:+.3f}%)", flush=True)
    else:
        W = rows[-11:]
        emW = np.array([r[1]['E_m'] for r in W]); eW = np.array([r[1]['E'] for r in W])
        print(f"T3DS NO SETTLED STATE (driver summary; analysis governs): "
              f"trailing window [{W[0][0]:.2f},{W[-1][0]:.2f}] ({len(W)} prints): "
              f"mean E_m={emW.mean():.4f} mean E={eW.mean():.4f} "
              f"E_m range={emW.max() - emW.min():.4f} — trailing-window "
              f"diagnostics only, NOT a measurement window", flush=True)
    print("T3DS: measurements only — NO driver verdict (design sections 3.3/6: "
          "judged from the prints in the results file)", flush=True)
else:
    print("T3DS RUN FAILED (NaN) — recorded per design section 5 (V-i)", flush=True)
print("DONE", flush=True)
if os.path.exists(CKPT):
    os.remove(CKPT)
