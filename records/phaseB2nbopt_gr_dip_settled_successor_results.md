# GR dip settled-test SUCCESSOR (pre-relaxed initial data) — RESULTS

Design: `design-settled-successor-2026-10-29.md` (pre-registered bars
§3/§6). Package: `kaggle-gr-settled2/`. Original settled test's
UNCLEAR stands unaltered; this is a separate experiment.

## VERDICT: NOT SETTLED — the settled line CLOSES permanently

Per design §6: a core leg reaching the T=200 hard stop with
settle_t_s=NONE under the pre-relaxed construction is a NOT SETTLED
leg, and remaining legs after a NOT SETTLED leg need not run.
GR pair binding is recorded as UNMEASURED. No third settled attempt
is registered, designed, or launched.

## Leg R1 (d=7) — COMPLETE, NO SETTLED STATE

Kernel `settled2-d7-kaggle`. History: V1 gate-failed in 25 s
(packaging bug, hard-coded home-VM path; fixed, recorded in the
package GATE.md). V2 (scriptVersionId 363636191) CANCELED at the
Kaggle 12 h cap (43212.4 s, exit 137) at pair t=151.0/200,
checkpoint step 2000/2667 saved — INCOMPLETE, no verdict. V4
(scriptVersionId 363891263) resumed from that checkpoint under the
recorded resume amendment and completed the leg.

V4 own-log harvest (Oct 30, 2026, reads 11:06–11:14 AM CDT,
version-matched log, line-numbered):
- Header: "Successfully ran in 8211.4s", exit 0.
- GATE: PASS (G1 E reproduction PASS; G2 single E = 196.001 PASS).
- RESUME G4 rebuild check: PASS (Hmr 0.0001363); "RESUMED from
  checkpoint step 2000 (t=150.00)".
- Final data t=200.0: E=349.711, E_m=317.526, sep=6.60,
  max|phi|=0.6826, peaks symmetric (z=∓3.30, amp 0.6826).
- "T3RS FINAL t=200.03 settle_t_s=NONE (hard stop T=200.0)"
- "T3RS NO SETTLED STATE … trailing window [175.72,200.03]
  (11 prints): mean E_m=318.5049 mean E=355.2190 E_m range=56.2053
  — trailing-window diagnostics only, NOT a measurement window"
- No E_settled line exists in the log. No §6 UNCLEAR cause fired
  (no NaN, constraints valid, relax gate passed, G4 passed).

Leg judgement: the §3 settle criterion never fired in [50,175];
the trailing E_m range (56.2053) is ~28× the S1 window-range bar
(≤2.0). Leg R1 = NOT SETTLED. Legs R2 (d=7.5) and R3 (d=14) are
NOT launched — the early-stop rule ends the test.

## Meaning

Inside the model: pre-relaxing the single lumps first (the relax
stage passed with a flat lump — trailing slope_E_m −0.00233/t at
extraction) did not produce a settled pair state at d=7 either.
The non-settling lives in the pair dynamics, not in unrelaxed
initial transients. Tested twice (superposed builds; pre-relaxed
builds), no settled GR pair state was obtained either time.
The flat-space dip remains CONFIRMED in flat space; its GR settled
analogue is UNMEASURED. Nothing here re-judges any prior verdict.
