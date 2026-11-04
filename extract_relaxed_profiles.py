"""Relaxed-profile extraction for the GR settled-test SUCCESSOR.

Design: design-settled-successor-2026-10-29.md section 2.3 (written
Oct 29, 2026, BEFORE any run of this experiment). Input: the final
state saved by phaseB2nbopt_t3relax_ckpt.py from a single lump
evolved in isolation at G=0.001, L=15, dx=0.30 until quiet (Stage
R). Output: a radial profile table (r, f, alpha, a, w_rel) that
phaseB2nbopt_t3dipsucc_ckpt.py loads in place of the static ODE
chain's splines, so the pair is built from individually relaxed
lumps. The superposition build downstream is byte-identical to
the settled driver's; only the profile source changes.

Method (design section 2.3): the state's fields are sampled
along 26 rays from the origin (axes, face and body diagonals)
on a 0.05 radial grid out to r=12, by trilinear interpolation,
and averaged over directions; the spread across directions is
the sphericity diagnostic. f = mean of |phi|; alpha = mean of
the lapse; a = sqrt of the mean of the radial physical metric
component n_i n_j gamma_ij (gamma = gt/chi, the phaseB2_bssn
convention). Extraction covers r <= 12 (the sponge onset);
the table spans r in [0, 40] on the same 0.05 grid, blending
linearly across [11.7, 12.3] to the static chain's values
(the vacuum tail) beyond. w_rel is the relaxed lump's
measured core phase-rotation rate in the build's Pi
convention: sum over |phi| >= 0.1 max|phi| of
(phi1*Pi2 - phi2*Pi1)*alpha*chi^(-3/2), divided by the
same-weighted sum of |phi|^2.

Validated modules are imported read-only and NOT modified.

Usage:
  python3 extract_relaxed_profiles.py <state.npz> <table.npz>
  python3 extract_relaxed_profiles.py --selftest
    (builds a synthetic single-ball state from the static chain
    with the settled driver's own build formulas and checks the
    extraction recovers the input profiles and w_phys)
"""
import numpy as np, sys, os, hashlib

_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _HERE)
from phaseB2_bssn import State, unpack, charge_energy

_src = open(os.path.join(_HERE, 'phaseB2_matter_reduction.py')).read()
from scipy.integrate import solve_bvp as _sbvp, cumulative_trapezoid as _ct
_ns = {'np': np, 'solve_bvp': _sbvp, 'cumulative_trapezoid': _ct}
exec(_src[_src.index('def V_of'):_src.index('def solve_chain')], _ns)


def _solve_chain(Gv):
    guess = None; out = None
    chain = [Gv] if Gv <= 0.001 else [0.001, 0.002, 0.003, Gv]
    for Gi in chain:
        out = _ns['static_solution'](Gi, 1.0633, guess=guess)
        guess = out[5]
    return out


def extract(S, dx, L, G):
    """S: (28, n, n, n) state array of an isolated lump at the
    origin. Returns the profile-table dict (design section 2.3)."""
    from scipy.interpolate import CubicSpline, RegularGridInterpolator
    n = S.shape[1]
    st = State([S[i] for i in range(28)])
    Q, E, maxamp = charge_energy(st, dx)
    chi, gt, _K, _At, _Gam, alpha, _beta, _B, phi, Pi = unpack(st)
    gphys = [g / chi for g in gt]
    ax = np.linspace(-L, L, n)
    amp = np.sqrt(phi[0]**2 + phi[1]**2)
    sq = chi ** (-1.5)
    core = amp >= 0.1 * amp.max()
    wnum = np.sum((phi[0] * Pi[1] - phi[1] * Pi[0]) * alpha * sq * core)
    wden = np.sum((phi[0]**2 + phi[1]**2) * sq * core)
    w_rel = float(wnum / wden)
    # ray sampling: 26 directions, r in [0, 12] step 0.05
    dirs = []
    for i in (-1, 0, 1):
        for j in (-1, 0, 1):
            for k in (-1, 0, 1):
                if (i, j, k) != (0, 0, 0):
                    v = np.array([i, j, k], dtype=float)
                    dirs.append(v / np.linalg.norm(v))
    r_ex = np.round(np.arange(0.0, 12.0 + 1e-9, 0.05), 10)
    fields = [amp, alpha] + gphys
    interps = [RegularGridInterpolator((ax, ax, ax), fld,
                                       bounds_error=False,
                                       fill_value=None)
               for fld in fields]
    samp = np.empty((len(dirs), len(r_ex), len(fields)))
    for di, v in enumerate(dirs):
        pts = r_ex[:, None] * v[None, :]
        for fi, itp in enumerate(interps):
            samp[di, :, fi] = itp(pts)
    f_ex = samp[:, :, 0].mean(axis=0)
    al_ex = samp[:, :, 1].mean(axis=0)
    f_dir_std = samp[:, :, 0].std(axis=0)
    # radial metric component along each ray (n constant per ray)
    grad = np.zeros((len(dirs), len(r_ex)))
    for di, v in enumerate(dirs):
        g = samp[di, :, 2:8]
        grad[di] = (v[0]**2 * g[:, 0] + v[1]**2 * g[:, 3]
                    + v[2]**2 * g[:, 5] + 2 * v[0] * v[1] * g[:, 1]
                    + 2 * v[0] * v[2] * g[:, 2]
                    + 2 * v[1] * v[2] * g[:, 4])
    a_ex = np.sqrt(np.maximum(grad.mean(axis=0), 1e-12))
    xs, f_s, al_s, a_s, w_static, _ = _solve_chain(G)
    fs_s = CubicSpline(xs, f_s); al_spl = CubicSpline(xs, al_s)
    aa_s = CubicSpline(xs, a_s)
    r_tab = np.round(np.arange(0.0, 40.0 + 1e-9, 0.05), 10)

    def build_profile(ex_vals, static_spl):
        ext = np.interp(r_tab, r_ex, ex_vals,
                        left=ex_vals[0], right=ex_vals[-1])
        sta = static_spl(np.clip(r_tab, 0, 40))
        w = np.clip((12.3 - r_tab) / 0.6, 0.0, 1.0)
        return w * ext + (1.0 - w) * sta

    tab = dict(r=r_tab, f=build_profile(f_ex, fs_s),
               alpha=build_profile(al_ex, al_spl),
               a=build_profile(a_ex, aa_s), w_rel=w_rel)
    diag = dict(E_state=float(E), Q_state=float(Q),
                maxamp=float(maxamp), w_static=float(w_static),
                r_ex=r_ex, f_ex=f_ex, al_ex=al_ex, a_ex=a_ex,
                f_dir_std=f_dir_std,
                splice=dict(
                    f_ext=float(np.interp(11.7, r_ex, f_ex)),
                    f_sta=float(fs_s(11.7)),
                    al_ext=float(np.interp(11.7, r_ex, al_ex)),
                    al_sta=float(al_spl(11.7)),
                    a_ext=float(np.interp(11.7, r_ex, a_ex)),
                    a_sta=float(aa_s(11.7))))
    return tab, diag


def main():
    state_path, out_path = sys.argv[1], sys.argv[2]
    dat = np.load(state_path)
    S = dat['S']; dx = float(dat['dx']); L = float(dat['L'])
    G = float(dat['G']); t_rel = float(dat['t'])
    tab, dg = extract(S, dx, L, G)
    np.savez(out_path, r=tab['r'], f=tab['f'], alpha=tab['alpha'],
             a=tab['a'], w_rel=np.float64(tab['w_rel']),
             E_state=np.float64(dg['E_state']),
             Q_state=np.float64(dg['Q_state']),
             t_relax=np.float64(t_rel), G=np.float64(G),
             dx=np.float64(dx), L=np.float64(L))
    sha = hashlib.sha256(open(out_path, 'rb').read()).hexdigest()
    rel = np.where(dg['f_ex'] > 0.01,
                   dg['f_dir_std'] / np.maximum(dg['f_ex'], 1e-30), 0.0)
    sp = dg['splice']
    print(f"EXTRACT source={os.path.basename(state_path)} t_relax={t_rel:.2f} "
          f"E_state={dg['E_state']:.4f} Q_state={dg['Q_state']:.4f} "
          f"max|phi|={dg['maxamp']:.4f}", flush=True)
    print(f"EXTRACT w_rel={tab['w_rel']:.4f} (static w_phys={dg['w_static']:.4f}); "
          f"max cross-direction rel-std of |phi| (f>0.01) = {rel.max():.4f}", flush=True)
    print(f"EXTRACT splice at r=11.7: f ext={sp['f_ext']:.6f} static={sp['f_sta']:.6f}; "
          f"alpha ext={sp['al_ext']:.6f} static={sp['al_sta']:.6f}; "
          f"a ext={sp['a_ext']:.6f} static={sp['a_sta']:.6f}", flush=True)
    print(f"EXTRACT table written: {out_path} sha256={sha}", flush=True)
    print("EXTRACT DONE", flush=True)


def _selftest():
    """Synthetic single-ball state from the static chain, built
    with the settled driver's own build formulas (one ball at the
    origin); extraction must recover f/alpha/a and w_phys."""
    from scipy.interpolate import CubicSpline
    G, dx, L = 0.001, 0.30, 15.0
    xs, f, alpha_s, a_s, w_phys, _ = _solve_chain(G)
    fs = CubicSpline(xs, f); al = CubicSpline(xs, alpha_s)
    aa = CubicSpline(xs, a_s)
    n = int(round(2 * L / dx)) + 1
    ax = np.linspace(-L, L, n)
    X, Y, Z = np.meshgrid(ax, ax, ax, indexing='ij')
    R = np.sqrt(X**2 + Y**2 + Z**2)
    Rc = np.clip(R, 0, 40)
    with np.errstate(invalid='ignore', divide='ignore'):
        nx = np.where(R > 0, X / np.maximum(R, 1e-30), 0.0)
        ny = np.where(R > 0, Y / np.maximum(R, 1e-30), 0.0)
        nz = np.where(R > 0, Z / np.maximum(R, 1e-30), 0.0)
    fc, alc, aac = fs(Rc), al(Rc), aa(Rc)
    am1 = aac**2 - 1.0
    gphys = [1 + am1 * nx**2, am1 * nx * ny, am1 * nx * nz,
             1 + am1 * ny**2, am1 * ny * nz, 1 + am1 * nz**2]
    det = (gphys[0] * (gphys[3] * gphys[5] - gphys[4]**2)
           - gphys[1] * (gphys[1] * gphys[5] - gphys[4] * gphys[2])
           + gphys[2] * (gphys[1] * gphys[4] - gphys[3] * gphys[2]))
    chi = det ** (-1.0 / 3.0)
    gt = [chi * g for g in gphys]
    z = np.zeros_like(chi)
    phi1, phi2 = fc.copy(), z.copy()
    Pi1 = z.copy(); Pi2 = w_phys * fc / alc
    arr = [chi] + gt + [z.copy()] + [z.copy()] * 6 + [z.copy()] * 3 \
        + [alc] + [z.copy()] * 3 + [z.copy()] * 3 + [phi1, phi2] + [Pi1, Pi2]
    S = np.stack(arr)
    tab, dg = extract(S, dx, L, G)
    r = tab['r']
    sel = (r <= 8.0)
    df = np.abs(tab['f'][sel] - fs(r[sel])) / np.maximum(fs(r[sel]), 1e-6)
    dal = np.abs(tab['alpha'][sel] - al(r[sel]))
    da = np.abs(tab['a'][sel] - aa(r[sel]))
    print(f"SELFTEST E_state={dg['E_state']:.4f} (frozen build 196.001) "
          f"w_rel={tab['w_rel']:.4f} (input w_phys={w_phys:.4f})", flush=True)
    print(f"SELFTEST max rel err f (r<=8) = {df.max():.5f}; "
          f"max abs err alpha = {dal.max():.5f}; a = {da.max():.5f}", flush=True)
    ok = (df.max() < 0.02 and dal.max() < 0.01 and da.max() < 0.01
          and abs(tab['w_rel'] - w_phys) < 0.005
          and abs(dg['E_state'] - 196.001) <= 0.1)
    print("SELFTEST:", "PASS" if ok else "FAIL", flush=True)
    return 0 if ok else 1


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == '--selftest':
        sys.exit(_selftest())
    main()
