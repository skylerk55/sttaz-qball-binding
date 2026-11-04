"""Strand 3 verdict-mapping analysis (Oct 28, 2026).

Assembles every delta_l(k) computed for the mapping (Stage-2 grid reproduced
locally + mapping extensions), and derives: sigma_L(k) partial sums and the
K3-required l_max per k; the effective-range fit; resonance parameters;
Step 10 mu_bound(k). All inputs are solver outputs (strand3_solver.py,
unmodified); provenance per number is in analysis_output.json.
"""
import json
import numpy as np
import sys
sys.path.insert(0, ".")
import strand3_solver as S

PI = np.pi
M_LUMP = 337.63
R_RMS = 3.53

# ---------- assemble delta table ----------
grid = {}   # k -> {l: delta}
rows = np.genfromtxt("strand3_stage2.csv", delimiter=",", skip_header=1)
for r in rows:
    k = round(float(r[0]), 6)
    grid[k] = {0: float(r[1]), 1: float(r[2]), 2: float(r[3]), 3: float(r[4])}
ext = json.load(open("extensions.json"))
for k, v in ext["grid_l45"].items():
    grid[round(float(k), 6)][4] = v["l4"]
    grid[round(float(k), 6)][5] = v["l5"]
le2 = json.load(open("l_ext2.json"))
for l in (6, 7, 8, 9, 10, 11, 12):
    for k, v in le2[f"l{l}"].items():
        grid[round(float(k), 6)][l] = v
for k, v in ext["lowk"].items():
    grid[round(float(k), 6)] = {l: v[f"l{l}"] for l in range(6)}
for src, dd in (("hik", ext), ("hik", le2)):
    for k, v in dd["hik"].items():
        kk = round(float(k), 6)
        grid.setdefault(kk, {})
        for lk, val in v.items():
            grid[kk][int(lk[1:])] = val
ks_sorted = sorted(grid.keys())

def sigma_upto(k, L):
    return 4 * PI / k**2 * sum((2 * l + 1) * np.sin(grid[k][l])**2
                                for l in range(L + 1) if l in grid[k])

# ---------- K3: required l_max per k ----------
k3 = {}
for k in ks_sorted:
    maxl = max(grid[k].keys())
    sigs = {L: sigma_upto(k, L) for L in range(0, maxl + 1)}
    req = None
    for L in range(0, maxl):
        if sigs[L + 1] > 0 and abs(sigs[L + 1] - sigs[L]) / sigs[L + 1] <= 0.01:
            req = L + 1
            break
    k3[k] = dict(sigs={str(L): sigs[L] for L in sigs},
                 required_lmax=req,
                 sigma_conv=(sigs[req] if req is not None else None),
                 sigma_l_le_12=sigs[maxl], max_l_available=maxl)
    print(f"K3 k={k:.6f}: maxl={maxl} required_lmax={req} "
          f"sigma(l<=2)={sigs[2]:.4f} sigma_conv={k3[k]['sigma_conv']}", flush=True)

# ---------- effective-range fit ----------
er_pts = [k for k in (0.02, 0.03, 0.05, 0.059165, 0.070011, 0.082844,
                      0.098030, 0.116000, 0.137263, 0.162425)]
def er_fit(pts):
    x = np.array([k**2 for k in pts])
    y = np.array([k / np.tan(grid[k][0]) for k in pts])
    A = np.column_stack([np.ones_like(x), x])
    coef, *_ = np.linalg.lstsq(A, y, rcond=None)
    pred = A @ coef
    ss = 1 - np.sum((y - pred)**2) / np.sum((y - y.mean())**2)
    return coef, y, pred, ss
coef_all, y_all, pred_all, r2_all = er_fit(er_pts)
coef_lo, *_ , r2_lo = er_fit([k for k in er_pts if k <= 0.098030])
a_s = -1.0 / coef_all[0]
a_s_lo = -1.0 / coef_lo[0]
print(f"ER fit (k<=0.162): intercept={coef_all[0]:+.5f} slope={coef_all[1]:+.5f} "
      f"-> a_s={a_s:.4f}, r_e={2*coef_all[1]:.4f}, R2={r2_all:.6f}")
print(f"ER fit (k<=0.098): intercept={coef_lo[0]:+.5f} -> a_s={a_s_lo:.4f}, R2={r2_lo:.6f}")
print("k*cot(delta0) data:", {k: round(float(k / np.tan(grid[k][0])), 5) for k in er_pts})
print("plateau sigma: k=0.02:", sigma_upto(0.02, 2), " k=0.03:", sigma_upto(0.03, 2),
      " k=0.05:", sigma_upto(0.05, 2), " 4 pi a_s^2 =", 4 * PI * a_s**2)

# ---------- l=2 resonance from the fine grid ----------
fine = {round(float(k), 4): v for k, v in ext["fine_l2"].items()}
fk = sorted(fine.keys())
fd2 = np.array([fine[k]["l2"] for k in fk])
def crossing(xs, ys, target):
    for i in range(len(xs) - 1):
        if (ys[i] - target) * (ys[i + 1] - target) < 0:
            t = (target - ys[i]) / (ys[i + 1] - ys[i])
            return xs[i] + t * (xs[i + 1] - xs[i])
    return None
kr2 = crossing(fk, fd2, PI / 2)
kq1 = crossing(fk, fd2, PI / 4)
kq3 = crossing(fk, fd2, 3 * PI / 4)
slope = np.interp(kr2, fk, np.gradient(fd2, fk))
imax = int(np.argmax(fd2))
sig_fine = {k: 4 * PI / k**2 * sum((2 * l + 1) * np.sin(fine[k][f"l{l}"])**2
                                   for l in range(4)) for k in fk}
k_peak = max(sig_fine, key=sig_fine.get)
print(f"l=2 resonance: k(pi/4)={kq1:.4f} k(pi/2)={kr2:.4f} k(3pi/4)={kq3:.4f} "
      f"FWHM_k={kq3-kq1:.4f} slope@pi/2={slope:.2f} Gamma_k={2/slope:.4f} "
      f"delta2max={fd2[imax]:.4f} at k={fk[imax]}")
print(f"sigma fine peak: {sig_fine[k_peak]:.2f} at k={k_peak}; sigma(0.227430, l<=3, coarse)={sigma_upto(0.22743, 3):.3f}")

# ---------- l=0 narrow feature at grid top (recompute fine points) ----------
topk = [2.34, 2.345, 2.35, 2.355, 2.36, 2.365, 2.37, 2.38, 2.39, 2.395, 2.40]
topd = []
for k in topk:
    d, _ = S.phase_shift(0, float(k))
    topd.append(float(d))
cont = []
off = 0.0
prev = None
for d in topd:
    v = d + off
    if prev is not None and v - prev < -PI / 2:
        off += PI
        v = d + off
    cont.append(v)
    prev = v
topd_cont = dict(zip(topk, cont))
kr0 = crossing(topk, cont, PI / 2)
kpi0 = crossing(topk, cont, PI)
kq1_0 = crossing(topk, cont, PI / 4)
kq3_0 = crossing(topk, cont, 3 * PI / 4)
slope0 = np.interp(kr0, topk, np.gradient(cont, topk))
print(f"l=0 narrow: raw={dict(zip(topk, [round(x,4) for x in topd]))}")
print(f"l=0 narrow: continuous={ {k: round(v,4) for k,v in topd_cont.items()} }")
print(f"l=0 narrow: k(pi/4)={kq1_0:.4f} k(pi/2)={kr0:.4f} k(3pi/4)={kq3_0:.4f} "
      f"k(pi)={kpi0:.4f} FWHM_k={kq3_0-kq1_0:.4f} Gamma_k={2/slope0:.4f}")

# ---------- mu_bound(k) ----------
HBARC = 1.973e-5      # eV cm
EV_G = 1.783e-33      # g per eV/c^2
FAC = HBARC**2 / (M_LUMP * EV_G)   # mu^3 = sigma_dim * FAC  (eV^3), lambda=1
def mu_mev(sig):
    return (sig * FAC) ** (1 / 3) / 1e6
print(f"mu factor check: sigma=156.6 -> {mu_mev(156.6):.2f} MeV (Step 10: 46.6); "
      f"sigma=39.15 -> {mu_mev(39.15):.2f} MeV (Step 10: 29)")
band = {}
for k in ks_sorted:
    if k3[k]["sigma_conv"] is not None:
        band[k] = mu_mev(k3[k]["sigma_conv"])
print("mu_bound(k) [MeV] at selected k:",
      {k: round(band[k], 2) for k in (0.05, 0.22743, 0.624355, 1.034485, 2.4) if k in band})
print(f"mu plateau (4 pi a_s^2 = {4*PI*a_s**2:.2f}): {mu_mev(4*PI*a_s**2):.2f} MeV; "
      f"mu sigma(0.05)={mu_mev(sigma_upto(0.05,2)):.2f} MeV")
print(f"mu at l=2 peak (fine sigma {sig_fine[k_peak]:.1f}): {mu_mev(sig_fine[k_peak]):.2f} MeV")
print(f"sigma_conv range over grid: min {min(v for v in [k3[k]['sigma_conv'] for k in ks_sorted] if v is not None):.3f} "
      f"max {max(v for v in [k3[k]['sigma_conv'] for k in ks_sorted] if v is not None):.3f}")
print(f"mu band over grid: [{min(band.values()):.2f}, {max(band.values()):.2f}] MeV")
notconv = [k for k in ks_sorted if k3[k]["required_lmax"] is None]
print("k points NOT converged by l=12:", notconv)

json_out = dict(k3={str(k): v for k, v in k3.items()},
                er=dict(intercept=float(coef_all[0]), slope=float(coef_all[1]),
                        a_s=float(a_s), r_e=float(2 * coef_all[1]), R2=float(r2_all),
                        a_s_lowk=float(a_s_lo),
                        data={str(k): float(k / np.tan(grid[k][0])) for k in er_pts}),
                l2_res=dict(k_pi4=kq1, k_pi2=kr2, k_3pi4=kq3, fwhm_k=kq3 - kq1,
                            gamma_k=float(2 / slope), delta2_max=float(fd2[imax]),
                            k_delta2_max=float(fk[imax]),
                            sigma_peak=float(sig_fine[k_peak]), k_sigma_peak=float(k_peak)),
                l0_narrow=dict(raw={str(k): v for k, v in zip(topk, topd)},
                               continuous={str(k): v for k, v in topd_cont.items()},
                               k_pi4=kq1_0, k_pi2=kr0, k_3pi4=kq3_0, k_pi=kpi0,
                               fwhm_k=kq3_0 - kq1_0, gamma_k=float(2 / slope0)),
                mu=dict(plateau=mu_mev(4 * PI * a_s**2), band=band,
                        factor=FAC))
with open("analysis_output.json", "w") as fh:
    json.dump(json_out, fh, indent=1)
print("ANALYSIS DONE")
