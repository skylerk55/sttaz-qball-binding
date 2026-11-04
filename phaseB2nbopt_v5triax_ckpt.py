"""V5 TRIAXIAL KICK — Phase B production single, measurements only, NO verdict.

Purpose (plan + PASS criteria recorded BEFORE running in
phaseB2nbopt_status.md, "Production singles plan", Oct 27, 2026):
evolve the Step 7 / Phase 6.1 triaxial kick — scalar profile evaluated
at r_eff = sqrt((x/1.20)^2 + (y/0.90)^2 + z^2) on the SPHERICAL G=0.001
metric/lapse build (a matter perturbation of the spherical equilibrium)
— at G=0.001, dx=0.30, L=12, T=100, diagnostics every 2.5.

Base file: phaseB2nbopt_v4lscan_ckpt.py (the V4 L-scan / V5 driver,
itself a control-validated copy of the validated V4/V3 driver family).
Changes vs that base:
(1) this docstring; (2) checkpoint filenames carry a v5triax prefix;
(3) the scalar profile f3 is evaluated at the triaxial radius Reff
    (metric al3/a3, gauge, boundary, evolution code paths UNCHANGED;
    Pi2 = w_phys*f3/al3 inherits the triaxial profile, as in the base
    construction); (4) diagnostics() additionally computes and prints
    the energy-weighted moments m_i = 3*sum(eden x_i^2)/sum(eden r^2)
    and the energy centroid (eden = the same sqrt(gamma)*rho
    integrand used for E); (5) the final block prints MEASUREMENTS
    ONLY — the base's spherical V3 verdict branches are removed, so
    this driver can never grade the kick against spherical targets;
    the t=0 constraint residual (induced by the perturbation) is
    printed in the standard t=0 diagnostic and repeated in the final
    block. Judgement lives in phaseB2nbopt_gate_production_results.md /
    phaseB2nbopt_status.md.
Validated modules phaseB2nbopt_bssn.py / phaseB2_bssn.py NOT modified.
Usage: python3 phaseB2nbopt_v5triax_ckpt.py G dx T [diag_every] [L]
"""
import numpy as np, sys, time, os
from scipy.interpolate import CubicSpline
from phaseB2_bssn import State, constraints, gamma_constraint, apply_boundaries, charge_energy, d, matter, unpack
from phaseB2nbopt_bssn import NB

from scipy.integrate import solve_bvp, cumulative_trapezoid
src = open('/home/hatch/workspace/research/sttaz-v2/phaseB2_matter_reduction.py').read()
exec(src[src.index('def V_of'):src.index('def solve_chain')])

G = float(sys.argv[1]); dx = float(sys.argv[2]); T = float(sys.argv[3])
diag_every = float(sys.argv[4]) if len(sys.argv) > 4 else 10.0
L = float(sys.argv[5]) if len(sys.argv) > 5 else 12.0

# ---- checkpoint config (the only addition vs phaseB2nbopt_v3.py) ----
CKPT_EVERY = 50
_HERE = os.path.dirname(os.path.abspath(__file__))
_gstr = f"{int(round(G * 1000)):04d}"
_tstr = f"{int(T)}" if T == int(T) else f"{T}"
_lstr = f"{L:g}"
CKPT = os.path.join(_HERE, f"phaseB2nbopt_v5triax_ckpt_G{_gstr}_L{_lstr}_T{_tstr}.npz")
CKPT_TMP = os.path.join(_HERE, f"phaseB2nbopt_v5triax_ckpt_G{_gstr}_L{_lstr}_T{_tstr}.tmp.npz")
_dt_pre = 0.25 * dx
resume_step = 0
_resume = False
if os.path.exists(CKPT):
    _cfg = np.load(CKPT)
    _cG = float(_cfg['G']); _cdx = float(_cfg['dx']); _cT = float(_cfg['T']); _cL = float(_cfg['L'])
    if _cG == G and _cdx == dx and _cT == T and _cL == L:
        resume_step = int(_cfg['step'])
        _resume = True
        print(f"RESUMED from checkpoint step {resume_step} (t={resume_step * _dt_pre:.2f})", flush=True)
    else:
        print(f"FRESH START (checkpoint config mismatch: stored G={_cG} dx={_cdx} T={_cT} L={_cL}, "
              f"requested G={G} dx={dx} T={T} L={L})", flush=True)
else:
    print("FRESH START (no checkpoint)", flush=True)

def save_ckpt(Sarr, step):
    np.savez(CKPT_TMP, S=Sarr, step=np.int64(step),
             G=np.float64(G), dx=np.float64(dx), T=np.float64(T), L=np.float64(L))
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
n = int(round(2 * L / dx)) + 1
ax = np.linspace(-L, L, n)
X, Y, Z = np.meshgrid(ax, ax, ax, indexing='ij')
Rr = np.sqrt(X**2 + Y**2 + Z**2)
Rc = np.clip(Rr, 0, 40)
al3 = al(Rc); a3 = aa(Rc)
# TRIAXIAL KICK (Phase B production single, plan recorded in
# phaseB2nbopt_status.md): the scalar profile is evaluated at the
# triaxial radius r_eff = sqrt((x/1.20)^2 + (y/0.90)^2 + z^2) — the
# Step 7 / Phase 6.1 kick (1.20x, 0.90y, 1.00z) — while the metric and
# lapse builds (al3, a3 above) stay SPHERICAL: a matter perturbation
# of the spherical G=0.001 equilibrium. The t=0 constraint residual
# this induces is printed by the standard diagnostics, not hidden.
Reff = np.sqrt((X / 1.20)**2 + (Y / 0.90)**2 + Z**2)
f3 = fs(np.clip(Reff, 0, 40))
with np.errstate(invalid='ignore', divide='ignore'):
    nx_ = np.where(Rr > 0, X / np.maximum(Rr, 1e-30), 0.0)
    ny_ = np.where(Rr > 0, Y / np.maximum(Rr, 1e-30), 0.0)
    nz_ = np.where(Rr > 0, Z / np.maximum(Rr, 1e-30), 0.0)
am1 = a3**2 - 1.0
gphys = [1 + am1 * nx_**2, am1 * nx_ * ny_, am1 * nx_ * nz_,
         1 + am1 * ny_**2, am1 * ny_ * nz_, 1 + am1 * nz_**2]
chi = a3 ** (-2.0 / 3.0)
gt = [chi * g for g in gphys]
dgt = [[d(gt[k], q, dx, False) for q in range(3)] for k in range(6)]
from phaseB2_bssn import inv3, PAIR_IDX
ginv, _ = inv3(gt)
Gam = []
for i in range(3):
    acc = np.zeros_like(chi)
    for l in range(3):
        for m in range(3):
            for k in range(3):
                gik = ginv[PAIR_IDX[(min(i, k), max(i, k))]]
                dl = dgt[PAIR_IDX[(min(m, k), max(m, k))]][l]
                dm = dgt[PAIR_IDX[(min(l, k), max(l, k))]][m]
                dk = dgt[PAIR_IDX[(min(l, m), max(l, m))]][k]
                acc = acc + ginv[PAIR_IDX[(min(l, m), max(l, m))]] * 0.5 * gik * (dl + dm - dk)
    Gam.append(acc)
z = np.zeros_like(chi)
phi1 = f3; phi2 = z.copy()
Pi1 = z.copy(); Pi2 = w_phys * f3 / al3
arr = [chi] + gt + [z.copy()] + [z.copy()] * 6 + Gam + [al3] + [z.copy()] * 3 + [z.copy()] * 3 + [phi1, phi2] + [Pi1, Pi2]
st0 = State(arr)
S = np.stack(arr)
nb = NB(n)
mid = n // 2
print(f"TRIAXopt G={G} dx={dx} L={L} n={n} w_phys={w_phys:.4f} alpha0={al3[mid,mid,mid]:.4f} "
      f"a_max={a3.max():.4f} build={time.time()-t_start:.0f}s", flush=True)

if _resume:
    _data = np.load(CKPT)
    S = _data['S']
    print(f"checkpoint state loaded: S shape {S.shape}, resuming at step {resume_step}", flush=True)

# DEBUG-ONLY memory trim (no physics change): drop build temporaries that
# are never referenced again after the initial state is built (verified by
# grep: only the build print above used al3/a3). Frees ~38 full-grid arrays
# so the dx=0.20 grid fits this VM's RAM. Names held by st0/arr (phi1, Pi2,
# al3's array, gt elements) stay alive through st0 regardless.
try:
    del xs, f, alpha_s, a_s, fs, al, aa, Rc, Reff, f3, a3, nx_, ny_, nz_, am1, gphys, gt, dgt, ginv, Gam
except NameError:
    pass

def diagnostics(st, t):
    Q, E, maxamp = charge_energy(st, dx)
    # L-SCAN ADDITION (diagnostic only, no physics change): interior Q/E
    # over the sphere r <= 9 — the region inside the original L=12 sponge
    # onset — using the SAME pointwise integrands as charge_energy
    # (phaseB2_bssn.py): Q integrand 2*sqrt(gamma)*(phi1*Pi2 - phi2*Pi1),
    # E integrand sqrt(gamma)*rho, with sqrt(gamma) = chi**(-1.5) and
    # rho from matter(); the mask partitions the grid, so Qin + Qshell
    # reconstructs the whole-box Q exactly (self-checked at t=0 below).
    _chi, _gt, _K, _At, _Gam, _alpha, _beta, _B, _phi, _Pi = unpack(st)
    _rho, _Si, _Sij, _Str, _Phi, _ = matter(st, dx, False)
    _sq = _chi ** (-1.5)
    _qden = 2 * _sq * (_phi[0] * _Pi[1] - _phi[1] * _Pi[0])
    _eden = _sq * _rho
    _mask = (Rr <= 9.0)
    Qin = float(np.sum(_qden[_mask]) * dx**3)
    Ein = float(np.sum(_eden[_mask]) * dx**3)
    # TRIAX ADDITION (diagnostic only): energy-weighted moments
    # m_i = 3*sum(rho_e x_i^2)/sum(rho_e r^2) (spherical = 1/1/1) and
    # the energy centroid, with rho_e the SAME _eden integrand used
    # for E above (sqrt(gamma)*rho pointwise; the dx^3 cancels).
    _esum = float(np.sum(_eden))
    _r2 = float(np.sum(_eden * Rr**2))
    mom = tuple(3.0 * float(np.sum(_eden * C**2)) / max(_r2, 1e-30) for C in (X, Y, Z))
    cen = tuple(float(np.sum(_eden * C)) / max(_esum, 1e-30) for C in (X, Y, Z))
    if t == 0.0:
        print(f"  interior-diagnostic self-check t=0: unmasked integrand sums "
              f"Q={float(np.sum(_qden) * dx**3):.4f} E={float(np.sum(_eden) * dx**3):.4f} "
              f"vs charge_energy Q={Q:.4f} E={E:.4f}; interior Qin={Qin:.4f} Ein={Ein:.4f}", flush=True)
    H, M, mr, _ = constraints(st, dx, G)
    gc, _ = gamma_constraint(st, dx)
    gxx_axis = st.a[1][:, mid, mid] / st.a[0][:, mid, mid]
    inv_gxx = 1.0 / gxx_axis
    sel = (np.abs(ax) >= 0.5) & (np.abs(ax) <= 11.0)
    m_axis = 0.5 * np.abs(ax) * (1.0 - inv_gxx)
    m_at = {r: float(m_axis[np.argmin(np.abs(ax - r))]) for r in (8.0, 10.0, 11.0)}
    min_inv = float(np.min(inv_gxx[sel]))
    a0 = float(st.a[17][mid, mid, mid])
    print(f"  t={t:.1f} Q={Q:.2f} E={E:.3f} max|phi|={maxamp:.4f} alpha0={a0:.4f} "
          f"alpha_min={float(np.min(st.a[17])):.4f} m_axis(8,10,11)="
          f"{m_at[8.0]:.4f},{m_at[10.0]:.4f},{m_at[11.0]:.4f} min(1-2m/r)~{min_inv:.4f} "
          f"H_L2={H:.3e} M_L2={M:.3e} maxrho={mr:.3e} H/maxrho={H/max(mr,1e-30):.3e} "
          f"M/maxrho={M/max(mr,1e-30):.3e} GamC={gc:.3e} Qin(r<=9)={Qin:.2f} Ein(r<=9)={Ein:.3f} "
          f"Qshell={Q-Qin:.2f} Eshell={E-Ein:.3f} "
          f"mom=({mom[0]:.3f},{mom[1]:.3f},{mom[2]:.3f}) cen=({cen[0]:+.3f},{cen[1]:+.3f},{cen[2]:+.3f}) "
          f"elapsed={time.time()-t_start:.0f}s", flush=True)
    return dict(Q=Q, E=E, maxamp=maxamp, a0=a0, m10=m_at[10.0], min_inv=min_inv, H=H, M=M, mr=mr, Qin=Qin, Ein=Ein, mom=mom, cen=cen, GamC=gc)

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
    # MEASUREMENTS ONLY — no spherical verdict (the kick is judged
    # against the criteria recorded in phaseB2nbopt_status.md by the
    # chain, from these printed numbers).
    dQ = abs(diag['Q'] - diag0['Q']) / abs(diag0['Q'])
    dE = abs(diag['E'] - diag0['E']) / abs(diag0['E'])
    print(f"TRIAX FINAL t={T} Q={diag['Q']:.2f} (t=0 {diag0['Q']:.2f}; whole-box drift Q={100 * dQ:.4f}%) "
          f"E={diag['E']:.3f} (t=0 {diag0['E']:.3f}; drift E={100 * dE:.4f}%) "
          f"max|phi|={diag['maxamp']:.4f} alpha0={diag['a0']:.4f} min_inv={diag['min_inv']:.4f}", flush=True)
    print(f"TRIAX FINAL mom=({diag['mom'][0]:.3f},{diag['mom'][1]:.3f},{diag['mom'][2]:.3f}) "
          f"(t=0 {diag0['mom'][0]:.3f},{diag0['mom'][1]:.3f},{diag0['mom'][2]:.3f}) "
          f"cen=({diag['cen'][0]:+.3f},{diag['cen'][1]:+.3f},{diag['cen'][2]:+.3f}) "
          f"H_L2={diag['H']:.3e} M_L2={diag['M']:.3e} GamC={diag['GamC']:.3e}", flush=True)
    print(f"TRIAX t=0 constraint residual (recorded at build): H_L2={diag0['H']:.3e} M_L2={diag0['M']:.3e} GamC={diag0['GamC']:.3e}", flush=True)
    print("TRIAX: measurement run — NO driver verdict (judgement recorded in the results/status files)", flush=True)
else:
    print("TRIAX RUN FAILED (NaN) — measurements above stand; no verdict", flush=True)
print("DONE", flush=True)
if os.path.exists(CKPT):
    os.remove(CKPT)
