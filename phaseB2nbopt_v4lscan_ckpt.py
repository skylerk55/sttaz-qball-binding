"""V4 L-SCAN measurement run — bigger box, interior diagnostics, NO verdict.

Purpose (Skyler-approved Oct 26, 2026, after the V4 debug pass classified
the V4 FAIL as a bar/design mismatch): rerun the flat G=0 V4 setup at
the SAME dx=0.30 in a LARGER box (L=15: sponge onset moves r=9 -> r=12)
to split the whole-box drift into boundary-flux components, printing an
additional INTERIOR diagnostic (Q, E integrated over the sphere r <= 9
only, the region inside the original L=12 sponge onset) alongside the
standard whole-box charge_energy values at every diagnostic.

Base file: phaseB2nbopt_v4dbg2_ckpt.py (the debug pass's memory-trimmed
copy of the validated phaseB2nbopt_v4_ckpt.py; the trim was
control-validated print-for-print identical to the untrimmed driver at
dx=0.30). Changes vs that base — ALL non-physics:
(1) this docstring; (2) imports add matter, unpack (read-only use, for
the interior integrand replication); (3) L becomes CLI arg 5 (default
12.0, same as base); (4) checkpoint filenames carry a v4lscan prefix
and the L value, and L is stored in / checked from the checkpoint;
(5) build/final print labels V4Lopt/V4L; (6) diagnostics() additionally
computes and prints Qin/Ein over r <= 9 (same integrands as
charge_energy, masked) — the whole-box values are computed by the
unmodified charge_energy exactly as before; (7) the G == 0.0 final
block prints the ORIGINAL V4 bars against the whole-box values as a
REFERENCE line plus an interior measurement line, and prints NO
verdict — the re-judgement under the recorded corrected criterion
lives in phaseB2nbopt_gate_production_results.md /
phaseB2nbopt_status.md.
Physics/build/gauge/boundary/evolution logic is IDENTICAL to the base.
Validated modules phaseB2nbopt_bssn.py / phaseB2_bssn.py NOT modified.
(8) EXECUTION CHANGE during the L=15 run (Oct 27, 2026, ~01:12 UTC):
checkpoint cadence CKPT_EVERY 100 -> 50 steps. Reason: the first L=15
launch (output phaseB2nbopt_v4lscan_L15_t100_run1_killed_output.txt)
was killed after its t=5.0 diagnostic (step ~66) and BEFORE the first
step-100 checkpoint, when the launching exec session was torn down
(runtime restart; no traceback in the output, no checkpoint written).
Checkpoint cadence only — no physics, diagnostic, or print change.
Usage: python3 phaseB2nbopt_v4lscan_ckpt.py G dx T [diag_every] [L]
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
CKPT = os.path.join(_HERE, f"phaseB2nbopt_v4lscan_ckpt_G{_gstr}_L{_lstr}_T{_tstr}.npz")
CKPT_TMP = os.path.join(_HERE, f"phaseB2nbopt_v4lscan_ckpt_G{_gstr}_L{_lstr}_T{_tstr}.tmp.npz")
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
print(f"V4Lopt G={G} dx={dx} L={L} n={n} w_phys={w_phys:.4f} alpha0={al3[mid,mid,mid]:.4f} "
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
    del xs, f, alpha_s, a_s, fs, al, aa, Rc, f3, a3, nx_, ny_, nz_, am1, gphys, gt, dgt, ginv, Gam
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
          f"Qshell={Q-Qin:.2f} Eshell={E-Ein:.3f} elapsed={time.time()-t_start:.0f}s", flush=True)
    return dict(Q=Q, E=E, maxamp=maxamp, a0=a0, m10=m_at[10.0], min_inv=min_inv, H=H, M=M, mr=mr, Qin=Qin, Ein=Ein)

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
    print(f"V4L FINAL t={T} Q={diag['Q']:.2f} Qin(r<=9)={diag['Qin']:.2f} alpha0={diag['a0']:.4f} m10={diag['m10']:.4f} min_inv={diag['min_inv']:.4f}", flush=True)
    if G == 0.0:
        # REFERENCE ONLY: the ORIGINAL Phase A design V4 bars applied to
        # the whole-box values — the same scoring that produced the
        # standing V4 VERDICT: FAIL at L=12. This measurement driver
        # prints NO verdict; the re-judgement under the recorded
        # corrected criterion is in phaseB2nbopt_gate_production_results.md
        # and phaseB2nbopt_status.md.
        e_ok = abs(diag['E'] - 337.36) / 337.36 <= 0.02
        q_ok = abs(abs(diag['Q']) - 365.45) / 365.45 <= 0.02
        dQ = abs(diag['Q'] - diag0['Q']) / abs(diag0['Q'])
        dE = abs(diag['E'] - diag0['E']) / abs(diag0['E'])
        drift_ok = (dQ <= 0.001) and (dE <= 0.001)
        print(f"V4L BARS (whole-box, ORIGINAL V4 bars — reference only): E={diag['E']:.3f} (within 2% of 337.36: {'OK' if e_ok else 'FAIL'}); "
              f"Q={diag['Q']:.2f} (within 2% of 365.45: {'OK' if q_ok else 'FAIL'}); "
              f"drift Q={100 * dQ:.4f}% E={100 * dE:.4f}% (<=0.1%: {'OK' if drift_ok else 'FAIL'})", flush=True)
        dQin = abs(diag['Qin'] - diag0['Qin']) / abs(diag0['Qin'])
        dEin = abs(diag['Ein'] - diag0['Ein']) / abs(diag0['Ein'])
        print(f"V4L INTERIOR (r<=9): Qin={diag['Qin']:.2f} (t=0 {diag0['Qin']:.2f}; vs 365.45 target {100 * (abs(diag['Qin']) - 365.45) / 365.45:+.2f}%); "
              f"Ein={diag['Ein']:.3f} (t=0 {diag0['Ein']:.3f}; vs 337.36 target {100 * (diag['Ein'] - 337.36) / 337.36:+.2f}%); "
              f"interior drift Q={100 * dQin:.4f}% E={100 * dEin:.4f}%", flush=True)
        print("V4L: measurement run — NO driver verdict (re-judgement recorded in the results/status files)", flush=True)
    elif G == 0.001:
        ok = (abs(diag['m10'] - 0.190) / 0.190 < 0.02 and abs(abs(diag['Q']) - 202.82) / 202.82 < 0.02
              and abs(diag['a0'] - 0.906) / 0.906 < 0.01 and abs(diag['min_inv'] - 0.923) < 0.02)
        print("V3 VERDICT: " + ("PASS" if ok else "FAIL"), flush=True)
    else:
        ok = (abs(diag['m10'] - 0.427) / 0.427 < 0.02 and abs(abs(diag['Q']) - 90.80) / 90.80 < 0.02
              and abs(diag['a0'] - 0.690) / 0.690 < 0.01)
        print("V3 VERDICT: " + ("PASS" if ok else "FAIL"), flush=True)
else:
    print(("V4L RUN FAILED (NaN) — no verdict" if G == 0.0 else "V3 VERDICT: FAIL"), flush=True)
print("DONE", flush=True)
if os.path.exists(CKPT):
    os.remove(CKPT)
