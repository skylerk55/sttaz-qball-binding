"""Strand 3 wave-scattering solver — NEW code, built Oct 28, 2026.

Governing design: strand3-wave-scattering-design-2026-10-25.md (approved
Oct 25, 2026; question, stages, verdict categories, kill criteria K1-K6).
Execution design: design-strand3-2026-10-28.md (solver equations, method,
grids, package gates — written BEFORE this code was run).

Computes partial-wave phase shifts delta_l(k) for small waves of the
freeze's own scalar field scattering off the verified omega=0.85 lump,
via the coupled two-channel (Bogoliubov) radial system derived in the
execution design:

    U'' + (2/r)U' + [a_-(r) - l(l+1)/r^2] U - c(r) W = 0
    W'' + (2/r)W' + [a_+(r) - l(l+1)/r^2] W - c(r) U = 0
    a_pm(r) = (omega +/- Omega)^2 - V'(f^2) - f^2 V''(f^2)
    c(r)    = f^2 V''(f^2)
    V(s) = s - s^2 + 0.5 s^3  (m=1, lam=1, gam=0.5 freeze)

W is the open channel (k^2 = (omega+Omega)^2 - 1 > 0); U is the closed
channel (kappa^2 = 1 - (omega-Omega)^2 > 0 for omega<1, Omega>0) and
must be purely decaying at infinity. delta_l(k) is read from W.

Usage:
  python3 strand3_solver.py stage1   # background gate + K1 + stage-1 checks
  python3 strand3_solver.py stage2   # phase shifts + sigma(k) (refuses if
                                     # stage1 has not passed; reruns K1 first)
Writes strand3_results.md (+ strand3_stage1.json / strand3_stage2.csv)
in the current directory. Prints measurements and gate outcomes only;
the Stage 4 verdict is judged against the Oct 25 design's categories
in the results file this script writes.
"""
import json, sys, time
import numpy as np
from scipy.integrate import solve_ivp, cumulative_trapezoid
from scipy.interpolate import PchipInterpolator
from scipy.special import spherical_jn, spherical_yn

OMEGA = 0.85
PROFILE_CSV = "profile_fd.csv"  # staged alongside this script

# ---------------- background ----------------

def load_profile():
    data = np.loadtxt(PROFILE_CSV, delimiter=",", skiprows=1)
    return data[:, 0], data[:, 1]

_r, _f = load_profile()
_F = PchipInterpolator(_r, _f, extrapolate=False)

def f_of(r):
    r = np.asarray(r, dtype=float)
    out = np.where(r <= _r[-1], _F(np.clip(r, 0, _r[-1])), 0.0)
    return out

def Vp(s):  return 1.0 - 2.0 * s + 1.5 * s**2
def Vpp(s): return -2.0 + 3.0 * s
def V(s):   return s - s**2 + 0.5 * s**3

def background_EQ():
    r = np.linspace(0, _r[-1], 20001)
    f = f_of(r)
    fp = np.gradient(f, r)
    rho = OMEGA**2 * f**2 + fp**2 + V(f**2)
    E = 4 * np.pi * np.trapezoid(rho * r**2, r)
    Q = 4 * np.pi * np.trapezoid(2 * OMEGA * f**2 * r**2, r)
    return E, Q

# ---------------- channel system ----------------

def _coeffs(r, Om):
    f = float(f_of(np.array([r]))[0]) if np.ndim(r) == 0 else f_of(r)
    s = f * f
    base = Vp(s) + s * Vpp(s)
    a_m = (OMEGA - Om)**2 - base
    a_p = (OMEGA + Om)**2 - base
    c = s * Vpp(s)
    return a_m, a_p, c

def _rhs(r, y, l, Om, zero_bg):
    U, Up, W, Wp = y
    if zero_bg:
        a_m = (OMEGA - Om)**2 - 1.0
        a_p = (OMEGA + Om)**2 - 1.0
        c = 0.0
    else:
        a_m, a_p, c = _coeffs(r, Om)
    cen = l * (l + 1) / max(r, 1e-12)**2
    Upp = -2.0 / r * Up - (a_m - cen) * U + c * W
    Wpp = -2.0 / r * Wp - (a_p - cen) * W + c * U
    return [Up, Upp, Wp, Wpp]

def _start(l, which, r0):
    # series start at r0: component ~ r^l (l=0: value 1, deriv 0)
    if l == 0:
        val, der = 1.0, 0.0
    else:
        val, der = r0**l, l * r0**(l - 1)
    if which == "U":
        return [val, der, 0.0, 0.0]
    return [0.0, 0.0, val, der]

def _integrate(l, Om, which, zero_bg=False, rtol=1e-10, rmax=60.0):
    r0 = 1e-3
    sol = solve_ivp(_rhs, (r0, rmax), _start(l, which, r0),
                    args=(l, Om, zero_bg), method="DOP853",
                    rtol=rtol, atol=1e-12, dense_output=True)
    if not sol.success:
        raise RuntimeError(f"integration failed l={l} Om={Om}: {sol.message}")
    return sol

def phase_shift(l, k, zero_bg=False, rtol=1e-10, rmax=60.0,
                fit_lo=40.0, fit_hi=50.0):
    """Return (delta, diagnostics dict) for one (l, k)."""
    Om = np.sqrt(k**2 + 1.0) - OMEGA
    kap2 = 1.0 - (OMEGA - Om)**2
    if kap2 <= 0:
        raise RuntimeError("BOTH CHANNELS OPEN - 2x2 S-matrix case; stopping per design")
    kap = np.sqrt(kap2)
    solU = _integrate(l, Om, "U", zero_bg, rtol, rmax)
    solW = _integrate(l, Om, "W", zero_bg, rtol, rmax)
    # kill the growing closed-channel component: at r_asym, U ~ (A e^{kap r}
    # + B e^{-kap r}) * (polynomial in 1/r); use U and U' at r_asym to get A.
    r_a = 45.0
    def growing_amp(sol):
        U = sol.sol(r_a)[0]; Up = sol.sol(r_a)[1]
        # for pure e^{kap r}: Up/U = kap; solve A from U, Up ignoring the
        # 1/r polynomial prefactor (ratio test at r=45, per design tolerance)
        A = 0.5 * (U + Up / kap)
        B = 0.5 * (U - Up / kap)
        return A, B
    AU, BU = growing_amp(solU)
    AW, BW = growing_amp(solW)
    # combination sol = solW - (AW/AU) solU has zero growing U (if AU != 0)
    if abs(AU) < 1e-300:
        lam = 0.0
    else:
        lam = AW / AU
    rfit = np.linspace(fit_lo, fit_hi, 41)
    def combo_W(r):
        return solW.sol(r)[2] - lam * solU.sol(r)[2]
    def combo_U(r):
        return solW.sol(r)[0] - lam * solU.sol(r)[0]
    # residual growing fraction after combination
    Uc = combo_U(np.array([r_a])); 
    # estimate residual growing amp of combo
    Ua = float(combo_U(np.array([r_a]))[0])
    # fit W to alpha * jhat_l(kr) + beta * nhat_l(kr); jhat = kr * j_l etc.
    Wv = combo_W(rfit)
    jh = spherical_jn(l, k * rfit)
    nh = spherical_yn(l, k * rfit)
    A_mat = np.column_stack([jh, nh])
    coef, res, *_ = np.linalg.lstsq(A_mat, Wv, rcond=None)
    alpha, beta = coef
    delta = float(np.arctan2(-beta, alpha))
    fit_resid = float(np.sqrt(np.mean((Wv - A_mat @ coef)**2)) /
                      max(np.sqrt(np.mean(Wv**2)), 1e-300))
    diag = dict(l=l, k=k, Omega=Om, kappa=kap, lam=float(lam),
                alpha=float(alpha), beta=float(beta),
                combo_U_at_rasym=Ua, fit_resid=fit_resid)
    return delta, diag

# ---------------- stages ----------------

def stage1():
    lines = []
    lines.append("# Strand 3 — Stage 1 results (solver build, Oct 28, 2026)\n")
    E, Q = background_EQ()
    bg_ok = bool(abs(E - 337.63) / 337.63 <= 0.005 and abs(Q - 365.45) / 365.45 <= 0.005)
    lines.append(f"Background gate: E={E:.3f} (target 337.63), Q={Q:.3f} "
                 f"(target 365.45) -> {'PASS' if bg_ok else 'FAIL'}\n")
    print(lines[-1], flush=True)
    # K1
    k1 = {}
    k1_pass = True
    for l in (0, 1, 2):
        for k in (0.1, 0.3, 1.0, 2.0):
            d, dg = phase_shift(l, k, zero_bg=True)
            k1[(l, k)] = d
            ok = abs(d) <= 1e-3
            k1_pass = bool(k1_pass and ok)
            lines.append(f"K1 f=0: l={l} k={k}: delta={d:+.3e} rad "
                         f"({'ok' if ok else 'FAIL'})\n")
            print(lines[-1], flush=True)
    lines.append(f"\n**K1: {'PASS' if k1_pass else 'FAIL — METHOD DEAD'}**\n")
    out = dict(background=dict(E=E, Q=Q, pass_=bg_ok), k1=k1_pass,
               k1_values={f"l{l}_k{k}": v for (l, k), v in k1.items()})
    # extraction stability + K2 spot checks (physical background)
    stab = {}
    if k1_pass and bg_ok:
        for (l, k) in [(0, 0.1), (0, 1.0), (1, 1.0)]:
            d1, _ = phase_shift(l, k)
            d2, _ = phase_shift(l, k, fit_lo=45.0, fit_hi=55.0)
            d3, _ = phase_shift(l, k, rtol=1e-11, rmax=80.0,
                                fit_lo=50.0, fit_hi=60.0)
            stab[f"l{l}_k{k}"] = dict(base=d1, window=d2, doubled=d3)
            lines.append(f"Stage1 check l={l} k={k}: delta={d1:+.5f}, "
                         f"window-shift {d2:+.5f} (dd={abs(d2-d1):.2e}), "
                         f"doubled {d3:+.5f} (dd={abs(d3-d1):.2e})\n")
            print(lines[-1], flush=True)
    out["stability"] = stab
    out["stage1_pass"] = bool(bg_ok and k1_pass)
    with open("strand3_stage1.json", "w") as fh:
        json.dump(out, fh, indent=1)
    with open("strand3_results.md", "w") as fh:
        fh.writelines(lines)
    print("STAGE1:", "PASS" if out["stage1_pass"] else "FAIL", flush=True)
    return out

def stage2():
    s1 = stage1()
    if not s1["stage1_pass"]:
        print("STAGE 2 REFUSED — Stage 1 / K1 did not pass.", flush=True)
        with open("strand3_results.md", "a") as fh:
            fh.write("\nStage 2 NOT RUN — Stage 1 gate failed (see above).\n")
        return
    ks = np.logspace(np.log10(0.05), np.log10(2.4), 24)
    rows = []
    t0 = time.time()
    for i, k in enumerate(ks):
        ds = {}
        for l in (0, 1, 2):
            d, dg = phase_shift(l, float(k))
            ds[l] = d
        d3, _ = phase_shift(3, float(k))
        sig2 = 4 * np.pi / k**2 * sum((2 * l + 1) * np.sin(ds[l])**2 for l in (0, 1, 2))
        sig3 = sig2 + 4 * np.pi / k**2 * 7 * np.sin(d3)**2
        rows.append((float(k), ds[0], ds[1], ds[2], d3, sig2, sig3))
        print(f"[{i + 1}/24] k={k:.4f}: d0={ds[0]:+.4f} d1={ds[1]:+.4f} d2={ds[2]:+.4f} "
              f"d3={d3:+.4f} sigma(l<=2)={sig2:.3f} sigma(l<=3)={sig3:.3f} "
              f"[{time.time()-t0:.0f}s]", flush=True)
    with open("strand3_stage2.csv", "w") as fh:
        fh.write("k,delta0,delta1,delta2,delta3,sigma_l_le_2,sigma_l_le_3\n")
        for r in rows:
            fh.write(",".join(f"{x:.6f}" for x in r) + "\n")
    with open("strand3_results.md", "a") as fh:
        fh.write("\n## Stage 2/3 — phase shifts and sigma(k)\n\n")
        fh.write("See strand3_stage2.csv. K3 flag: any k where sigma(l<=3) "
                 "differs from sigma(l<=2) by >1% must be extended or not "
                 "quoted (judged in the results summary).\n")
        fh.write(f"Geometric comparison: pi*R_rms^2 = {np.pi * 3.53**2:.2f} "
                 f"(R_rms = 3.53); sigma/M with M = 337.63.\n")
    print("STAGE2 DONE", flush=True)

if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "stage2":
        stage2()
    else:
        stage1()
