# M-2S runner: Mercury-line precision beta, floor-priced convergence rung.
# Runs AROUND runs/mercury.py (imported, never modified).
# Implements specs/DESIGN-m2s-mercury-precision-beta-successor.md:
#   section 4.0 (Newton-ladder noise floor, priced and printed BEFORE any
#   beta != 0 integration; separability stop), section 5 (convergence rung
#   branches A/B), and M-2 sections 4 (rest), 5, 6 carried over verbatim.
# Helper functions slope_of / passages_of / wls are copied verbatim from
# runs/m2_runner.py (the window re-read duplicates the driver's passage
# loop because run_planet returns only the W0 slope; its W0 slope is
# cross-checked against run_planet before any window number is used).
import hashlib
import math
import os
import subprocess
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mercury
PLANETS = mercury.PLANETS
SIG_LIT = {"Mercury": 0.10, "Venus": 4.80, "Earth": 0.10, "Mars": 0.05}
ORDER = ["Mercury", "Venus", "Earth", "Mars"]
RUNG = ["Mercury", "Mars"]
SEP_FRAC = 0.10


def fp(x):
    # full precision print (repr: shortest round-trip, >= 10 sig digits)
    return repr(float(x))


def slope_of(use):
    n = len(use)
    mt = sum(p[0] for p in use) / n
    ma = sum(p[1] for p in use) / n
    sxy = sum((p[0] - mt) * (p[1] - ma) for p in use)
    sxx = sum((p[0] - mt) ** 2 for p in use)
    return (sxy / sxx) * mercury.ARCSEC_PER_RAD * 100.0


def passages_of(a, e, beta, dt_factor):
    T = 2.0 * math.pi * math.sqrt(a ** 3 / mercury.GM)
    dt = T / mercury.STEPS_PER_ORBIT * dt_factor
    rp = a * (1.0 - e)
    vp = math.sqrt(mercury.GM * (1.0 + e) / rp)
    state = (rp, 0.0, 0.0, vp)
    e0 = mercury.energy(state, beta)
    steps = int(mercury.ORBITS * mercury.STEPS_PER_ORBIT / dt_factor)
    passages = []
    prev_rdot = None
    prev_state, prev_t = state, 0.0
    last_ang = None
    for k in range(1, steps + 1):
        state = mercury.rk4(state, dt, beta)
        t = k * dt
        x, y, vx, vy = state
        r = math.hypot(x, y)
        rdot = (x * vx + y * vy) / r
        if prev_rdot is not None and prev_rdot < 0 <= rdot:
            frac = prev_rdot / (prev_rdot - rdot)
            st_i = tuple(prev_state[i] + frac * (state[i] - prev_state[i]) for i in range(4))
            ang = mercury.lrl_angle(st_i)
            if last_ang is not None:
                while ang - last_ang > math.pi:
                    ang -= 2.0 * math.pi
                while ang - last_ang < -math.pi:
                    ang += 2.0 * math.pi
            last_ang = ang
            passages.append((prev_t + frac * dt, ang))
        prev_rdot, prev_state, prev_t = rdot, state, t
    drift = (mercury.energy(state, beta) - e0) / abs(e0)
    return passages, drift


def wls(ks, ys, sigs):
    num = sum(k * y / (s ** 2) for k, y, s in zip(ks, ys, sigs))
    den = sum((k ** 2) / (s ** 2) for k, s in zip(ks, sigs))
    beta = num / den
    sig = den ** (-0.5)
    chi2 = sum(((y - k * beta) / s) ** 2 for k, y, s in zip(ks, ys, sigs))
    return beta, sig, chi2


def driver_check():
    here = os.path.dirname(os.path.abspath(__file__))
    path = os.path.join(here, "mercury.py")
    digest = hashlib.sha256(open(path, "rb").read()).hexdigest()
    print(f"driver runs/mercury.py sha256 {digest}", flush=True)
    repo = os.path.dirname(here)
    try:
        st = subprocess.run(["git", "-C", repo, "status", "--porcelain",
                             "--", "runs/mercury.py"],
                            capture_output=True, text=True, timeout=30)
        df = subprocess.run(["git", "-C", repo, "diff", "--",
                             "runs/mercury.py"],
                            capture_output=True, text=True, timeout=30)
        clean = (st.stdout.strip() == "" and df.stdout.strip() == "")
        print(f"driver git status/diff for runs/mercury.py empty: {clean}",
              flush=True)
    except Exception as ex:
        print(f"driver git check unavailable: {ex}", flush=True)


def main():
    print("M-2S: production dt = T_orb/20000, 24 orbits, W0 = passages 4 onward", flush=True)
    driver_check()
    drifts = []

    # ---- section 4.0: Newton-ladder floor pre-pricing (runs FIRST) ----
    print("FLOOR BLOCK (M-2S section 4.0): per-planet beta=0 Newton ladders, "
          "printed before any judged (beta != 0) rate", flush=True)
    floors = {}
    ladder = {}
    for name in RUNG:
        a, e, _lit = PLANETS[name]
        ns = {}
        for h in (1.0, 0.5, 0.25):
            r = mercury.run_planet(a, e, 0.0, dt_factor=h)
            ns[h] = r["rate"]
            drifts.append((f"{name} beta=0 dt_factor={h}", r["drift"]))
            print(f"FLOOR {name}: N(h={h}) = {fp(r['rate'])} "
                  f"drift {fp(r['drift'])} n_passages {r['n_passages']}",
                  flush=True)
        d1 = abs(ns[1.0] - ns[0.5])
        d2 = abs(ns[0.5] - ns[0.25])
        f_p = max(abs(ns[1.0]), abs(ns[0.5]), abs(ns[0.25]), d1, d2)
        phi = 5.0 * f_p
        if d2 != 0.0:
            rho_txt = fp(d1 / d2)
        else:
            rho_txt = "undefined -- zero denominator"
        cap = SEP_FRAC * SIG_LIT[name]
        sep_ok = phi <= cap
        floors[name] = phi
        ladder[name] = ns
        print(f"FLOOR {name}: |N(1)| {fp(abs(ns[1.0]))}, |N(1/2)| "
              f"{fp(abs(ns[0.5]))}, |N(1/4)| {fp(abs(ns[0.25]))}, "
              f"|N(1)-N(1/2)| {fp(d1)}, |N(1/2)-N(1/4)| {fp(d2)}",
              flush=True)
        print(f"FLOOR {name}: F = {fp(f_p)}, Phi = 5*F = {fp(phi)}, "
              f"rho_N = {rho_txt}", flush=True)
        print(f"SEPARABILITY {name}: Phi {fp(phi)} <= 0.10*sig_lit "
              f"{fp(cap)}: {sep_ok}", flush=True)
    newt_rate = ladder["Mercury"][1.0]
    newt_drift = drifts[0][1]
    sig_newt = abs(ladder["Mercury"][1.0] - ladder["Mercury"][0.5])
    drift_tol = max(10.0 * abs(newt_drift), 1e-8)
    print(f"Newton Mercury ladder supplies C1/drift_tol inputs: "
          f"N(1) {fp(newt_rate)}, sig_newt |N(1)-N(1/2)| {fp(sig_newt)}, "
          f"drift_tol {fp(drift_tol)}", flush=True)
    if any(floors[name] > SEP_FRAC * SIG_LIT[name] for name in RUNG):
        print("VERDICT: UNCLEAR (FLOOR NOT SEPARABLE)", flush=True)
        return

    # ---- rest of M-2 section 4 pricing (verbatim) ----
    data = {}
    for name in ORDER:
        a, e, lit = PLANETS[name]
        r3 = mercury.run_planet(a, e, 3.0)
        r3h = mercury.run_planet(a, e, 3.0, dt_factor=0.5)
        r1 = mercury.run_planet(a, e, 1.0)
        r1h = mercury.run_planet(a, e, 1.0, dt_factor=0.5)
        rate3 = r3["rate"]
        rate3h = r3h["rate"]
        rate1 = r1["rate"]
        rate1h = r1h["rate"]
        drifts.append((name + " beta=3 dt", r3["drift"]))
        drifts.append((name + " beta=3 dt/2", r3h["drift"]))
        drifts.append((name + " beta=1 dt", r1["drift"]))
        drifts.append((name + " beta=1 dt/2", r1h["drift"]))
        rate3q = None
        if name in ("Mercury", "Mars"):
            r3q = mercury.run_planet(a, e, 3.0, dt_factor=0.25)
            rate3q = r3q["rate"]
            drifts.append((name + " beta=3 dt/4", r3q["drift"]))
        passages, wdrift = passages_of(a, e, 3.0, 1.0)
        drifts.append((name + " window rerun beta=3 dt", wdrift))
        n_pass = len(passages)
        rate_w0 = slope_of(passages[3:])
        rate_w1 = slope_of(passages[3:18])
        rate_w2 = slope_of(passages[8:])
        w0diff = abs(rate_w0 - rate3)
        print(f"{name}: n_passages {n_pass}, rate3 {fp(rate3)}, rate3h {fp(rate3h)}, rate1 {fp(rate1)}, rate1h {fp(rate1h)}", flush=True)
        print(f"  window rerun: W0 {fp(rate_w0)}, diff vs run_planet {fp(w0diff)}, W1 {fp(rate_w1)}, W2 {fp(rate_w2)}", flush=True)
        if rate3q is not None:
            print(f"  rate3q {fp(rate3q)}", flush=True)
        if w0diff > 1e-9:
            raise RuntimeError("window rerun W0 mismatch for " + name)
        data[name] = {"lit": lit, "rate3": rate3, "rate3h": rate3h, "rate1": rate1, "rate1h": rate1h, "rate3q": rate3q, "rate_w0": rate_w0, "rate_w1": rate_w1, "rate_w2": rate_w2, "n_pass": n_pass}
    print("pricing complete", flush=True)

    # ---- stop-order evaluation: linearity -> convergence -> window ----
    lin_fail = False
    conv_fail = False
    for name in ORDER:
        d = data[name]
        d["k"] = d["rate3"] / 3.0
        d["sig_num"] = abs(d["rate3"] - d["rate3h"])
        lin_lhs = abs(d["rate3"] / 3.0 - d["rate1"])
        lin_rhs = max(3.0 * d["sig_num"], 0.01 * d["rate3"])
        lin_ok = lin_lhs <= lin_rhs
        if not lin_ok:
            lin_fail = True
        d["sig_win"] = max(abs(d["rate_w1"] - d["rate_w0"]), abs(d["rate_w2"] - d["rate_w0"]))
        d["sig_tot"] = (SIG_LIT[name] ** 2 + d["sig_num"] ** 2 + d["sig_win"] ** 2) ** 0.5
        kk = d["k"]
        snum = d["sig_num"]
        swin = d["sig_win"]
        stot = d["sig_tot"]
        print(f"{name}: k {fp(kk)}, sig_num {fp(snum)}, sig_win {fp(swin)}, sig_tot {fp(stot)}", flush=True)
        print(f"  linearity |rate3/3 - rate1| {fp(lin_lhs)} <= {fp(lin_rhs)}: {lin_ok}", flush=True)
        if d["rate3q"] is not None:
            d1 = abs(d["rate3"] - d["rate3h"])
            d2 = abs(d["rate3h"] - d["rate3q"])
            phi = floors[name]
            branch_a = d2 <= d1
            branch_b = max(d1, d2) <= phi
            conv_ok = branch_a or branch_b
            if branch_a and branch_b:
                branch = "A+B"
            elif branch_a:
                branch = "A"
            elif branch_b:
                branch = "B"
            else:
                branch = "FAIL"
            if not conv_ok:
                conv_fail = True
            print(f"  convergence (M-2S section 5) {name}: Delta1 {fp(d1)}, Delta2 {fp(d2)}, Phi {fp(phi)}, branch A (Delta2 <= Delta1): {branch_a}, branch B (max(Delta1, Delta2) <= Phi): {branch_b}, PASS via branch {branch}: {conv_ok}", flush=True)
    sig_win_merc = data["Mercury"]["sig_win"]
    win_fail = sig_win_merc > SIG_LIT["Mercury"]
    print(f"Mercury window check: sig_win {fp(sig_win_merc)} vs sig_lit {fp(SIG_LIT['Mercury'])}, window-dominated = {win_fail}", flush=True)

    # ---- C1 (M-2 section 4 verbatim; inputs from the section 4.0 ladder) ----
    sig_num_merc = data["Mercury"]["sig_num"]
    c1_lhs = abs(newt_rate)
    c1_rhs = max(5.0 * sig_num_merc, 0.5)
    c1_ok = c1_lhs <= c1_rhs
    merc_form = max(5.0 * sig_newt, 0.5)
    print(f"C1: |newt rate| {fp(c1_lhs)} <= max(5*sig_num_Mercury, 0.5) = {fp(c1_rhs)}: {c1_ok}", flush=True)
    print(f"C1 cross-check MERC form: max(5*sig_newt, 0.5) = {fp(merc_form)}", flush=True)

    # ---- energy bar on every production integration ----
    energy_bad = []
    for label, drift in drifts:
        print(f"drift {label}: {fp(drift)} (tol {fp(drift_tol)})", flush=True)
        if abs(drift) > drift_tol:
            energy_bad.append(label)

    if lin_fail:
        print("VERDICT: UNCLEAR (NONLINEAR)", flush=True)
        return
    if conv_fail:
        print("VERDICT: UNCLEAR (CONVERGENCE NOT ESTABLISHED)", flush=True)
        return
    if win_fail:
        print("VERDICT: UNCLEAR (WINDOW-DOMINATED)", flush=True)
        return
    if not c1_ok:
        print("VERDICT: UNCLEAR (CONTROL FAIL)", flush=True)
        return
    if energy_bad:
        print("VERDICT: UNCLEAR (ENERGY FAIL)", flush=True)
        return

    # ---- build gate (verbatim) ----
    k_merc = data["Mercury"]["k"]
    lit_merc = data["Mercury"]["lit"]
    beta_merc = lit_merc / k_merc
    gate_tol = max(3.0 * sig_num_merc / k_merc, 0.01)
    gate_diff = abs(beta_merc - 2.9998)
    print(f"build gate: beta_Mercury-only {fp(beta_merc)}, diff vs 2.9998 = {fp(gate_diff)}, tol {fp(gate_tol)}", flush=True)
    if gate_diff > gate_tol:
        print("VERDICT: VOID (BUILD DRIFT)", flush=True)
        return

    # ---- section 5 fit (verbatim estimator) ----
    ks = []
    ys = []
    sigs = []
    for name in ORDER:
        ks.append(data[name]["k"])
        ys.append(data[name]["lit"])
        sigs.append(data[name]["sig_tot"])
    beta_hat, sig_beta, chi2 = wls(ks, ys, sigs)
    print(f"joint fit: beta_hat {fp(beta_hat)}, sigma_beta {fp(sig_beta)}, chi2 {fp(chi2)} (dof 3)", flush=True)
    for name, k, y, s in zip(ORDER, ks, ys, sigs):
        pull = (y - k * beta_hat) / s
        inv = y / k
        inv_sig = s / k
        print(f"  {name}: pull {fp(pull)}, inversion {fp(inv)} +/- {fp(inv_sig)}", flush=True)
    for omit in ORDER:
        ks2 = []
        ys2 = []
        s2 = []
        for name in ORDER:
            if name == omit:
                continue
            ks2.append(data[name]["k"])
            ys2.append(data[name]["lit"])
            s2.append(data[name]["sig_tot"])
        b2, s2b, _c2 = wls(ks2, ys2, s2)
        print(f"  leave-one-out without {omit}: beta {fp(b2)} +/- {fp(s2b)}", flush=True)
    if chi2 <= 7.81 and sig_beta <= 0.05:
        print("VERDICT: JOINT β ESTABLISHED", flush=True)
    elif chi2 > 7.81:
        print("VERDICT: FAMILY INCONSISTENT AT PRECISION", flush=True)
    else:
        print("VERDICT: NOT PRICED", flush=True)
    print(f"beta_hat {fp(beta_hat)} sigma_beta {fp(sig_beta)} chi2 {fp(chi2)}", flush=True)


if __name__ == "__main__":
    main()
