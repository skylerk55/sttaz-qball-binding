"""V3 with OPTIMIZED Numba BSSN, WITH CHECKPOINTS — spherical GR reproduction.

Identical physics/build/gauge/diagnostics/verdict logic to the CURRENT
(fixed) phaseB2nbopt_v3.py (one-token Gamma fix applied Oct 26, 2026).
The ONLY change is checkpointing: the state S and the next step index
are saved every 100 steps to a config-specific .npz (temp file + atomic
os.replace, so a kill during a save cannot corrupt it). On startup, if
a checkpoint exists AND its stored config (G, dx, T) matches the
requested run, the run resumes from that step; otherwise it starts
fresh and says so. A kill therefore loses at most 100 steps.
Optimized module phaseB2nbopt_bssn.py is NOT modified.
Usage: python3 phaseB2nbopt_v3_ckpt.py G dx T [diag_every]   (L fixed 12.0)
"""
import numpy as np, sys, time, os
from scipy.interpolate import CubicSpline
from phaseB2_bssn import State, constraints, gamma_constraint, apply_boundaries, charge_energy, d
from phaseB2nbopt_bssn import NB

from scipy.integrate import solve_bvp, cumulative_trapezoid
src = open('/home/hatch/workspace/research/sttaz-v2/phaseB2_matter_reduction.py').read()
exec(src[src.index('def V_of'):src.index('def solve_chain')])

G = float(sys.argv[1]); dx = float(sys.argv[2]); T = float(sys.argv[3])
diag_every = float(sys.argv[4]) if len(sys.argv) > 4 else 10.0
L = 12.0

# ---- checkpoint config (the only addition vs phaseB2nbopt_v3.py) ----
CKPT_EVERY = 100
_HERE = os.path.dirname(os.path.abspath(__file__))
_gstr = f"{int(round(G * 1000)):04d}"
_tstr = f"{int(T)}" if T == int(T) else f"{T}"
CKPT = os.path.join(_HERE, f"phaseB2nbopt_v3_ckpt_G{_gstr}_T{_tstr}.npz")
CKPT_TMP = os.path.join(_HERE, f"phaseB2nbopt_v3_ckpt_G{_gstr}_T{_tstr}.tmp.npz")
_dt_pre = 0.25 * dx
resume_step = 0
_resume = False
if os.path.exists(CKPT):
    _cfg = np.load(CKPT)
    _cG = float(_cfg['G']); _cdx = float(_cfg['dx']); _cT = float(_cfg['T'])
    if _cG == G and _cdx == dx and _cT == T:
        resume_step = int(_cfg['step'])
        _resume = True
        print(f"RESUMED from checkpoint step {resume_step} (t={resume_step * _dt_pre:.2f})", flush=True)
    else:
        print(f"FRESH START (checkpoint config mismatch: stored G={_cG} dx={_cdx} T={_cT}, "
              f"requested G={G} dx={dx} T={T})", flush=True)
else:
    print("FRESH START (no checkpoint)", flush=True)

def save_ckpt(Sarr, step):
    np.savez(CKPT_TMP, S=Sarr, step=np.int64(step),
             G=np.float64(G), dx=np.float64(dx), T=np.float64(T))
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
f3 = fs(Rc); al3 = al(Rc); a3 = aa(Rc)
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
print(f"V3opt G={G} dx={dx} L={L} n={n} w_phys={w_phys:.4f} alpha0={al3[mid,mid,mid]:.4f} "
      f"a_max={a3.max():.4f} build={time.time()-t_start:.0f}s", flush=True)

if _resume:
    _data = np.load(CKPT)
    S = _data['S']
    print(f"checkpoint state loaded: S shape {S.shape}, resuming at step {resume_step}", flush=True)

def diagnostics(st, t):
    Q, E, maxamp = charge_energy(st, dx)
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
          f"M/maxrho={M/max(mr,1e-30):.3e} GamC={gc:.3e} elapsed={time.time()-t_start:.0f}s", flush=True)
    return dict(Q=Q, E=E, maxamp=maxamp, a0=a0, m10=m_at[10.0], min_inv=min_inv, H=H, M=M, mr=mr)

diag = diagnostics(st0, 0.0)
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
    print(f"V3 FINAL t={T} Q={diag['Q']:.2f} alpha0={diag['a0']:.4f} m10={diag['m10']:.4f} min_inv={diag['min_inv']:.4f}", flush=True)
    if G == 0.001:
        ok = (abs(diag['m10'] - 0.190) / 0.190 < 0.02 and abs(abs(diag['Q']) - 202.82) / 202.82 < 0.02
              and abs(diag['a0'] - 0.906) / 0.906 < 0.01 and abs(diag['min_inv'] - 0.923) < 0.02)
    else:
        ok = (abs(diag['m10'] - 0.427) / 0.427 < 0.02 and abs(abs(diag['Q']) - 90.80) / 90.80 < 0.02
              and abs(diag['a0'] - 0.690) / 0.690 < 0.01)
    print("V3 VERDICT:", "PASS" if ok else "FAIL", flush=True)
else:
    print("V3 VERDICT: FAIL", flush=True)
print("DONE", flush=True)
if os.path.exists(CKPT):
    os.remove(CKPT)
