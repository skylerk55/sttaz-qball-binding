# Strand 3 — Stage 1 results (solver build, Oct 28, 2026)
Background gate: E=337.532 (target 337.63), Q=365.325 (target 365.45) -> PASS
K1 f=0: l=0 k=0.1: delta=+2.676e-11 rad (ok)
K1 f=0: l=0 k=0.3: delta=-6.397e-11 rad (ok)
K1 f=0: l=0 k=1.0: delta=-8.215e-10 rad (ok)
K1 f=0: l=0 k=2.0: delta=-3.888e-09 rad (ok)
K1 f=0: l=1 k=0.1: delta=-1.573e-11 rad (ok)
K1 f=0: l=1 k=0.3: delta=-6.476e-11 rad (ok)
K1 f=0: l=1 k=1.0: delta=-4.436e-10 rad (ok)
K1 f=0: l=1 k=2.0: delta=-1.144e-09 rad (ok)
K1 f=0: l=2 k=0.1: delta=-1.843e-11 rad (ok)
K1 f=0: l=2 k=0.3: delta=-7.806e-11 rad (ok)
K1 f=0: l=2 k=1.0: delta=-4.204e-10 rad (ok)
K1 f=0: l=2 k=2.0: delta=-1.011e-09 rad (ok)

**K1: PASS**
Stage1 check l=0 k=0.1: delta=+2.70017, window-shift +2.70017 (dd=5.11e-14), doubled +2.70017 (dd=6.09e-08)
Stage1 check l=0 k=1.0: delta=+0.66334, window-shift +0.66334 (dd=4.60e-10), doubled +0.66334 (dd=7.79e-07)
Stage1 check l=1 k=1.0: delta=+0.77241, window-shift +0.77241 (dd=8.87e-11), doubled +0.77241 (dd=4.78e-07)

## Stage 2/3 — phase shifts and sigma(k)

See strand3_stage2.csv. K3 flag: any k where sigma(l<=3) differs from sigma(l<=2) by >1% must be extended or not quoted (judged in the results summary).
Geometric comparison: pi*R_rms^2 = 39.15 (R_rms = 3.53); sigma/M with M = 337.63.
