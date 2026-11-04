#!/usr/bin/env python3
"""Mercury precession by inertial coupling — DESIGN-mercury-
precession.md. RK4 integrator at REAL constants; the coupling is
applied exactly as registered (design SS2): inertia dressed by
n(r) = 1 + beta*GM/(c^2 r) in the kinetic term only,

    a = ([-GM/r^2 + 1/2 n'(r) v^2] / n(r)) rhat - (n'(r)/n(r)) rdot v

No 1/r^3 or GR term is inserted anywhere. Modes:
  run      the full registered protocol -> RESULTS-mercury.md
  --smoke  mechanics only: Newton Mercury, 3 orbits, energy drift
           + perihelion-angle stability. No science read.
"""
import json, math, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
GM = 4.0 * math.pi**2                      # AU^3/yr^2 (Gaussian)
C_AU_YR = 299792458.0 * 31557600.0 / 149597870700.0
PLANETS = {  # a [AU], e, literature anomalous precession ["/cy]
    "Mercury": (0.387098, 0.205630, 42.98),
    "Venus":   (0.723336, 0.006772, 8.62),
    "Earth":   (1.000003, 0.016708, 3.84),
    "Mars":    (1.523710, 0.093394, 1.35),
}
SCAN_BETA = [0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 6.0]
STEPS_PER_ORBIT = 20000
ORBITS = 24
ARCSEC_PER_RAD = 180.0 / math.pi * 3600.0


def accel(x, y, vx, vy, beta):
    r = math.hypot(x, y)
    v2 = vx * vx + vy * vy
    gm_r2 = GM / (r * r)
    if beta == 0.0:
        s = -gm_r2 / r
        return s * x, s * y
    n = 1.0 + beta * GM / (C_AU_YR**2 * r)
    np_ = -beta * GM / (C_AU_YR**2 * r * r)
    rdot = (x * vx + y * vy) / r
    rad = (-gm_r2 + 0.5 * np_ * v2) / n
    s = rad / r
    drag = -(np_ / n) * rdot
    return s * x + drag * vx, s * y + drag * vy


def rk4(state, dt, beta):
    x, y, vx, vy = state
    ax1, ay1 = accel(x, y, vx, vy, beta)
    ax2, ay2 = accel(x + 0.5 * dt * vx, y + 0.5 * dt * vy,
                     vx + 0.5 * dt * ax1, vy + 0.5 * dt * ay1, beta)
    ax3, ay3 = accel(x + 0.5 * dt * (vx + 0.5 * dt * ax1),
                     y + 0.5 * dt * (vy + 0.5 * dt * ay1),
                     vx + 0.5 * dt * ax2, vy + 0.5 * dt * ay2, beta)
    ax4, ay4 = accel(x + dt * (vx + 0.5 * dt * ax2),
                     y + dt * (vy + 0.5 * dt * ay2),
                     vx + dt * ax3, vy + dt * ay3, beta)
    # standard RK4 on the first-order system (position uses velocity
    # stages consistently)
    k1x, k1y = vx, vy
    k2x, k2y = vx + 0.5 * dt * ax1, vy + 0.5 * dt * ay1
    k3x, k3y = vx + 0.5 * dt * ax2, vy + 0.5 * dt * ay2
    k4x, k4y = vx + dt * ax3, vy + dt * ay3
    nx = x + dt / 6 * (k1x + 2 * k2x + 2 * k3x + k4x)
    ny = y + dt / 6 * (k1y + 2 * k2y + 2 * k3y + k4y)
    nvx = vx + dt / 6 * (ax1 + 2 * ax2 + 2 * ax3 + ax4)
    nvy = vy + dt / 6 * (ay1 + 2 * ay2 + 2 * ay3 + ay4)
    return (nx, ny, nvx, nvy)


def energy(state, beta):
    x, y, vx, vy = state
    r = math.hypot(x, y)
    n = 1.0 + beta * GM / (C_AU_YR**2 * r)
    return 0.5 * n * (vx * vx + vy * vy) - GM / r


def lrl_angle(state):
    x, y, vx, vy = state
    r = math.hypot(x, y)
    hz = x * vy - y * vx
    ex = (vy * hz) / GM - x / r
    ey = (-vx * hz) / GM - y / r
    return math.atan2(ey, ex)


def run_planet(a, e, beta, dt_factor=1.0, orbits=ORBITS):
    T = 2 * math.pi * math.sqrt(a**3 / GM)
    dt = T / STEPS_PER_ORBIT * dt_factor
    rp = a * (1 - e)
    vp = math.sqrt(GM * (1 + e) / rp)
    state = (rp, 0.0, 0.0, vp)
    e0 = energy(state, beta)
    steps = int(orbits * STEPS_PER_ORBIT / dt_factor)
    passages = []          # (t_years, unwrapped LRL angle)
    prev_rdot = None
    prev_state, prev_t = state, 0.0
    last_ang = None
    for k in range(1, steps + 1):
        state = rk4(state, dt, beta)
        t = k * dt
        x, y, vx, vy = state
        r = math.hypot(x, y)
        rdot = (x * vx + y * vy) / r
        if prev_rdot is not None and prev_rdot < 0 <= rdot:
            # perihelion between prev and current step: linear
            # interpolation of rdot's zero crossing
            frac = prev_rdot / (prev_rdot - rdot)
            st_i = tuple(prev_state[i] + frac * (state[i]
                                                 - prev_state[i])
                         for i in range(4))
            ang = lrl_angle(st_i)
            if last_ang is not None:
                while ang - last_ang > math.pi:
                    ang -= 2 * math.pi
                while ang - last_ang < -math.pi:
                    ang += 2 * math.pi
            last_ang = ang
            passages.append((prev_t + frac * dt, ang))
        prev_rdot, prev_state, prev_t = rdot, state, t
    drift = (energy(state, beta) - e0) / abs(e0)
    use = passages[3:]
    if len(use) < 5:
        return {"rate": float("nan"), "drift": drift,
                "n_passages": len(passages)}
    n = len(use)
    mt = sum(p[0] for p in use) / n
    ma = sum(p[1] for p in use) / n
    sxy = sum((p[0] - mt) * (p[1] - ma) for p in use)
    sxx = sum((p[0] - mt) ** 2 for p in use)
    slope = sxy / sxx                       # rad/yr
    return {"rate": slope * ARCSEC_PER_RAD * 100.0,
            "drift": drift, "n_passages": len(passages),
            "passages_used": n}


def smoke():
    r = run_planet(*PLANETS["Mercury"][:2], 0.0, orbits=3)
    print(f"SMOKE (mechanics only): Newton Mercury 3 orbits — "
          f"energy drift {r['drift']:+.2e}, passages "
          f"{r['n_passages']}, raw rate {r['rate']:+.4f} \"/cy "
          f"(unjudged)")
    return 0 if abs(r["drift"]) < 1e-6 else 1


def run():
    L = ["# RESULTS — Mercury precession by inertial coupling "
         "(DESIGN-mercury-precession.md)", "",
         f"c = {C_AU_YR:.1f} AU/yr (from SI constants). "
         f"GM = 4pi^2 AU^3/yr^2.", ""]
    res = {"c_au_yr": C_AU_YR}
    # controls + convergence on Mercury
    newt = run_planet(*PLANETS["Mercury"][:2], 0.0)
    newt2 = run_planet(*PLANETS["Mercury"][:2], 0.0, dt_factor=0.5)
    sig_newt = abs(newt["rate"] - newt2["rate"])
    drift_tol = max(10 * abs(newt["drift"]), 1e-8)
    res["newton"] = {"rate": newt["rate"], "drift": newt["drift"],
                     "sigma": sig_newt, "drift_tol": drift_tol}
    c1_ok = abs(newt["rate"]) <= max(5 * sig_newt, 0.5)
    L.append(f"C1 Newton control: rate {newt['rate']:+.3f} \"/cy "
             f"(sigma_num {sig_newt:.3f}), drift "
             f"{newt['drift']:+.2e}; drift_tol = {drift_tol:.2e}; "
             f"C1 {'PASS' if c1_ok else 'FAIL'}.")
    if not c1_ok:
        L += ["", "**VERDICT: UNCLEAR (CONTROL FAIL)**"]
        return _finish(L, res)
    if abs(newt2["drift"]) > drift_tol:
        L += ["", "**VERDICT: UNCLEAR (ENERGY FAIL — Newton dt/2)**"]
        return _finish(L, res)

    def checked(name, a, e, beta, **kw):
        r = run_planet(a, e, beta, **kw)
        if abs(r["drift"]) > drift_tol:
            raise RuntimeError(f"ENERGY FAIL {name} beta={beta}: "
                               f"drift {r['drift']:+.2e}")
        return r

    try:
        w = checked("Mercury", *PLANETS["Mercury"][:2], 2.0)
        w2 = run_planet(*PLANETS["Mercury"][:2], 2.0, dt_factor=0.5)
        sig_w = abs(w["rate"] - w2["rate"])
        res["mercury_beta2"] = {"rate": w["rate"], "sigma": sig_w,
                                "drift": w["drift"]}
        merc_win = max(0.20 * 42.98, 5 * sig_w)
        L.append(f"Mercury beta=2 (written): rate {w['rate']:+.2f} "
                 f"\"/cy (sigma_num {sig_w:.3f}, window "
                 f"+/-{merc_win:.2f} around 42.98) -> "
                 f"{'IN' if abs(w['rate'] - 42.98) <= merc_win else 'OUT'}.")
        scan = {}
        for b in SCAN_BETA:
            scan[b] = checked("Mercury", *PLANETS["Mercury"][:2],
                              b)["rate"]
        res["scan"] = scan
        rates = [scan[b] for b in SCAN_BETA]
        monotone = all(rates[i + 1] - rates[i] >= -sig_w
                       for i in range(len(rates) - 1))
        bracket = min(rates) <= 42.98 <= max(rates)
        L.append("Scan rate(beta): " + ", ".join(
            f"{b}: {scan[b]:+.2f}" for b in SCAN_BETA)
            + f"; monotone {monotone}, brackets 42.98: {bracket}.")
        if not (monotone and bracket):
            L += ["", "**VERDICT: NOT RECOVERED** — the family "
                  "cannot reach 42.98 \"/cy on Mercury "
                  "(scan fails to bracket or is non-monotone)."]
            return _finish(L, res)
        # linear fit rate(beta) -> beta_hat at 42.98
        nb_ = len(SCAN_BETA)
        mb = sum(SCAN_BETA) / nb_
        mr_ = sum(rates) / nb_
        sxy = sum((SCAN_BETA[i] - mb) * (rates[i] - mr_)
                  for i in range(nb_))
        sxx = sum((b - mb) ** 2 for b in SCAN_BETA)
        slope = sxy / sxx
        beta_hat = mb + (42.98 - mr_) / slope
        resid = [rates[i] - (mr_ + slope * (SCAN_BETA[i] - mb))
                 for i in range(nb_)]
        sig_fit = (sum(x * x for x in resid) / max(1, nb_ - 2)) ** 0.5
        sig_beta = ((sig_fit ** 2 + sig_w ** 2) ** 0.5) / abs(slope)
        res["beta_hat"] = beta_hat
        res["beta_hat_sigma"] = sig_beta
        contains2 = abs(beta_hat - 2.0) <= 1.96 * sig_beta
        L.append(f"beta_hat = {beta_hat:.3f} +/- {sig_beta:.3f}; "
                 f"written constant 2 "
                 f"{'CONFIRMED' if contains2 else 'NOT confirmed'} "
                 f"(95% interval).")
        # planet legs at beta=2 and beta_hat
        verdicts = {}
        for tag, beta in (("beta2", 2.0), ("beta_hat", beta_hat)):
            rows, n_in = [], 0
            for pname in ("Venus", "Earth", "Mars"):
                a, e, lit = PLANETS[pname]
                rp_ = checked(pname, a, e, beta)
                rp2 = run_planet(a, e, beta, dt_factor=0.5)
                sig_p = abs(rp_["rate"] - rp2["rate"])
                win = max(0.35 * lit, 5 * sig_p)
                inside = abs(rp_["rate"] - lit) <= win
                n_in += inside
                rows.append(f"  {pname}: {rp_['rate']:+.2f} vs "
                            f"{lit} +/- {win:.2f} (sigma {sig_p:.3f})"
                            f" -> {'IN' if inside else 'OUT'}")
            verdicts[tag] = n_in
            L.append(f"Planets at {tag} (beta={beta:.3f}): "
                     f"{n_in}/3 in window.")
            L += rows
        w_verdict = "EMERGES" if verdicts["beta2"] >= 2 else \
            "NOT RECOVERED"
        L.append(f"WRITTEN-FORMULA (beta=2): {w_verdict} "
                 f"(co-primary line, design SS5).")
        final = "PRECESSION EMERGES" if verdicts["beta_hat"] >= 2 \
            else "NOT RECOVERED"
        L += ["", f"**VERDICT: {final}**", "",
              "Scope (design SS7): the one-parameter inertial-"
              "coupling family of SS2 only, two-body, classical. "
              "Not a derivation of GR; nothing is imported into "
              "the STTAZ v2 freeze."]
        res["verdict"] = final
        return _finish(L, res)
    except RuntimeError as ex:
        L += ["", f"**VERDICT: UNCLEAR (ENERGY FAIL)** — {ex}"]
        res["verdict"] = "UNCLEAR (ENERGY FAIL)"
        return _finish(L, res)


def _finish(L, res):
    open(os.path.join(HERE, "RESULTS-mercury.md"), "w").write(
        "\n".join(L) + "\n")
    json.dump(res, open(os.path.join(HERE, "mercury_results.json"),
                        "w"), indent=1, default=str)
    print("\n".join(L))
    return 0


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "--smoke":
        sys.exit(smoke())
    sys.exit(run())
