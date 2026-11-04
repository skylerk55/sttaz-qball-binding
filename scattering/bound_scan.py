"""Bound-mode search for the Strand 3 coupled system (mapping work, Oct 28, 2026).

For fixed l and trial Omega in [0, 1-omega) = [0, 0.15), BOTH channels are
evanescent at infinity:
  W channel decay rate kap_p = sqrt(1-(omega+Omega)^2)
  U channel decay rate kap_m = sqrt(1-(omega-Omega)^2)
Integrate the two regular starts (strand3_solver._integrate). For each start
j and channel c, extract the growing amplitude A_c^j at r_a with the same
ratio test the solver uses: A = 0.5*(y + y'/kap). A bound mode exists iff
det [[A_U^Ustart, A_U^Wstart],[A_W^Ustart, A_W^Wstart]] = 0.
Scan Omega, bracket sign changes, bisect. Cross-check zero locations with
r_a = 38 and 52 (extraction-stability check).
"""
import sys, json
import numpy as np
sys.path.insert(0, ".")
import strand3_solver as S

OMEGA = S.OMEGA

def growing_matrix(l, Om, r_a=45.0, rmax=60.0):
    kap_p = np.sqrt(max(1.0 - (OMEGA + Om) ** 2, 0.0))
    kap_m = np.sqrt(max(1.0 - (OMEGA - Om) ** 2, 0.0))
    cols = []
    for which in ("U", "W"):
        sol = S._integrate(l, Om, which, rtol=1e-10, rmax=rmax)
        y = sol.sol(r_a)
        U, Up, W, Wp = y
        A_U = 0.5 * (U + Up / kap_m) if kap_m > 0 else np.nan
        A_W = 0.5 * (W + Wp / kap_p) if kap_p > 0 else np.nan
        cols.append((A_U, A_W))
    M = np.array([[cols[0][0], cols[1][0]],
                  [cols[0][1], cols[1][1]]])
    return np.linalg.det(M), M

def scan(l, n=160, r_a=45.0):
    Oms = np.linspace(0.0, 0.149, n)
    dets = []
    for Om in Oms:
        d, _ = growing_matrix(l, float(Om), r_a=r_a)
        dets.append(d)
    dets = np.array(dets)
    return Oms, dets

def refine(l, a, b, r_a=45.0, tol=1e-10):
    da, _ = growing_matrix(l, a, r_a=r_a)
    for _ in range(200):
        m = 0.5 * (a + b)
        dm, _ = growing_matrix(l, m, r_a=r_a)
        if da * dm <= 0:
            b = m
        else:
            a, da = m, dm
        if b - a < tol:
            break
    return 0.5 * (a + b)

if __name__ == "__main__":
    out = {}
    for l in (0, 1, 2):
        Oms, dets = scan(l)
        # normalise sign tracking: det magnitudes vary; use raw sign
        zeros = []
        for i in range(len(Oms) - 1):
            if np.isfinite(dets[i]) and np.isfinite(dets[i + 1]) and dets[i] * dets[i + 1] < 0:
                z = refine(l, float(Oms[i]), float(Oms[i + 1]))
                z38 = refine(l, float(Oms[i]), float(Oms[i + 1]), r_a=38.0)
                z52 = refine(l, float(Oms[i]), float(Oms[i + 1]), r_a=52.0)
                zeros.append(dict(Omega=z, Omega_ra38=z38, Omega_ra52=z52,
                                  bracket=[float(Oms[i]), float(Oms[i + 1])]))
        out[f"l{l}"] = dict(det_at_0=float(dets[0]),
                            det_min_abs=float(np.min(np.abs(dets))),
                            zeros=zeros,
                            scan_Omega=[float(x) for x in Oms],
                            scan_det=[float(x) for x in dets])
        print(f"l={l}: det(Omega=0)={dets[0]:+.6e}  zeros in (0,0.149): "
              f"{[round(z['Omega'], 6) for z in zeros]}", flush=True)
    with open("bound_scan.json", "w") as fh:
        json.dump(out, fh, indent=1)
    print("BOUND SCAN DONE", flush=True)
