# STTAZ — Q-ball binding-well production code

**Author:** Skyler Krieger (single author)

This repository contains the production code, validation drivers,
pre-registered design/predictions/results records, and quoted run
outputs for the paper:

> **A finite-separation binding well in a frozen sextic Q-ball model:
> independent-code confirmation in flat space, first full-GR
> evolution, and a boundary-drainage triage** — S. Krieger (draft,
> 2026).

The model is a complex scalar field with a frozen sextic potential
(m = 1, λ = 1, γ = 0.5 in code units) whose reference soliton
(ω = 0.85) has E/Q = 0.9239 < m. The paper reports a finite-separation
binding well ("the dip") between two oppositely charged solitons,
confirmed in flat space by two independent codes, a bounded pair
evolved in full general relativity, and a triage of the
map-vs-production classification split that identifies the open
boundary as an actor in the outcome.

## Layout

All Python files sit at the repository root, exactly as in the
working tree the runs were made from — the Tier 3 drivers import the
core modules by bare name (`from phaseB2_bssn import ...`), so run
everything from the root.

### Core modules (imported by every production driver)

| file | role |
|---|---|
| `phaseB2_bssn.py` | BSSN state, constraints, matter terms, boundary application, charge/energy integrals |
| `phaseB2nbopt_bssn.py` | numba-optimised kernels (`NB`) used by the production lineage |

### Validation chain (paper §3.2)

| file | role |
|---|---|
| `phaseB2nbopt_v3_ckpt.py` | checkpointed single-soliton GR reproduction: t = 100 at G = 0.001 and G = 0.005, flat-space reproduction test |
| `phaseB2nbopt_v4lscan_ckpt.py` | larger-box scan driver; base file of the Tier 3 flip driver; corrected masked accounting + three-resolution convergence legs were run from this lineage |
| `phaseB2nbopt_v5triax_ckpt.py` | triaxially perturbed soliton, full GR, G = 0.001, t = 100 |

The validation verdicts are recorded in
`records/phaseB2nbopt_gate_production_results.md`.

### Tier 3 drivers (paper Appendix A)

Every driver is a checkpointed copy of the validated lineage; the
validated modules were never modified, and each driver's diff
against its parent is recorded in its own docstring. Drivers print
measurements only — all verdict criteria live in the design files
under `records/`, which were written and registered **before** the
runs.

| file | runs it produces |
|---|---|
| `phaseB2nbopt_t3dip_ckpt.py` | E0 static set (d = 0…14, G = 0), GR E0 builds (G = 0.001), dip evolutions #5 (d = 7.5), #8 (d = 6), #9 (d = 14), #10 (d = 7.5, full GR), T-C Arm 2 (L = 18) |
| `phaseB2nbopt_t3flip_ckpt.py` | flip control #3 (anti pair, v = 0.2, G = 0); the held flip cells #4/#6/#7 |
| `phaseB2nbopt_tB_ckpt.py` | Triage T-B: production code with map-style (Step 8) initial data |
| `phaseB2nbopt_t3dipsettled_ckpt.py` | GR settled-vs-settled dip set |
| `phaseB2nbopt_t3relax_ckpt.py` | settled-successor Stage R: single-lump relaxation |
| `phaseB2nbopt_t3dipsucc_ckpt.py` | settled-successor pair legs from pre-relaxed lumps |
| `extract_relaxed_profiles.py` | extracts relaxed radial profile tables (`.npz`) from a Stage R final state for the successor driver |

### Map code (the independent second code family, paper §3.1)

| file | role |
|---|---|
| `step8_collisions.py` | Step 8 flat-space Klein–Gordon leapfrog collision code (original) |
| `step8_triageA_ckpt.py` | Triage T-A: verbatim copy of the Step 8 anti cell with production-grade diagnostic cadence |
| `map_tier1_sweep.py` | Tier 1/2 collision map; source of the two-ball build prescription used by the Tier 3 drivers |

### `records/`

The pre-registered design, predictions and results files the paper
cites:

- `phaseB2nbopt_tier3_design.md` — Tier 3 design incl. §3
  classification criteria, §4.4 dip-confirmation criteria, revisions
  R1/R2, and the Triage T-A / T-B / T-C registrations
- `phaseB2nbopt_tier3_predictions.md` — predictions registered
  before the Tier 3 runs
- `phaseB2nbopt_tier3_results.md` — full Tier 3 results record
- `phaseB2nbopt_gate_production_results.md` — production-code
  validation record (§3.2)
- `phaseB2nbopt_gr_dip_settled_design.md` /
  `phaseB2nbopt_gr_dip_settled_results.md` — settled-vs-settled test
- `design-settled-successor-2026-10-29.md` /
  `phaseB2nbopt_gr_dip_settled_successor_results.md` — successor test

### `run_outputs/`

The printed diagnostic logs quoted in the paper (E0 builds, the
R1/R2 masked-integral probes, runs #3/#5/#8/#9/#10, T-B, T-C Arm 2,
and the settled set's t = 0 builds). Checkpoint binaries (`.npz`)
are **not** included.

### `mercury/`

Code and records for the companion Mercury note (joint four-planet
perihelion fit of the coupling β):

- `mercury.py` — inertial-coupling integrator imported by the runner
  (never modified)
- `m2s_runner.py` — the M-2S driver; implements the successor design
- `DESIGN-m2s-mercury-precision-beta-successor.md` — registered design
- `RESULTS-m2s-2026-11-01.md` — verdict record: JOINT β ESTABLISHED,
  β̂ = 2.9997829368146105 ± 0.0069
- `m2s_2026-11-01.log` — the run log the verdict quotes

### `scattering/`

Code and records for the companion scattering paper (partial-wave
phase shifts off the ω = 0.85 lump):

- `strand3_solver.py` — the phase-shift solver
- `bound_scan.py` — direct bound-mode search (no internal bound modes)
- `analysis.py` / `analysis_output.json` — phase-shift analysis;
  Levinson counts (1, 1, 0), symmetry modes only, Ramsauer–Townsend
  transparency at k = 2.3975
- `profile_fd.csv` — lump profile input; `strand3_stage2.csv` —
  stage-2 phase shifts
- `strand3_results.md` — stage results
- `strand3-verdict-mapping-2026-10-28.md` — the judged verdict record

## Run inventory (paper Appendix A)

| run | cell | code | verdict / status |
|---|---|---|---|
| E0 set | dip statics, d = 6…14, G = 0 | production | criteria (a), (b), (d) PASS |
| GR E0 | dip builds d = 7.5, 14, G = 0.001 | production | shape NOT CONFIRMED (+0.24) |
| #3 | anti v = 0.2, G = 0 (control) | production | UNCLEAR (bound); prediction not matched |
| #5 | dip evolve d = 7.5, G = 0 | production | bounded; E_m = 563.943 |
| #8 | dip evolve d = 6, G = 0 | production | bounded; E_m = 571.395 |
| #9 | dip evolve d = 14, G = 0 | production | bounded; E_m = 592.166 |
| T-A | anti v = 0.2, G = 0, fine cadence | map (verbatim) | MAP PASS-THROUGH CONFIRMED |
| T-B | anti v = 0.2, G = 0, map ID | production | UNCLEAR (bound); ID exonerated |
| #10 | dip evolve d = 7.5, G = 0.001 | production | bounded in full GR; E = 387.411 |
| #4/#6/#7 | flip test / merge control / v = 0.1 | production | HELD (§3.2 gate) |
| T-C Arm 2 | anti v = 0.2, G = 0, L = 18 | production | UNCLEAR (ESCAPE-TRENDING) |
| settled set | GR dip, settled-vs-settled | production | COMPLETE — UNCLEAR (no settled state at d = 7, 7.5, 14; d = 6 not run) |

## Environment

Python 3 with:

- numba 0.68.0
- numpy 1.26.4
- scipy (CubicSpline, solve_bvp, cumulative_trapezoid)

All Tier 3 runs use dx = 0.30, a cubic box of half-width L = 15
(n = 101, sponge onset r = 12), dt = 0.075, diagnostics every 2.5
time units, and checkpoints every 50 steps (atomic temp-file +
rename; a run killed mid-write resumes from the last good
checkpoint). One heavy run at a time: the n = 101 workspace is
several GB, and no finer GR grid fits in the ~8 GB working memory
the runs were made under — every Tier 3 number is a
single-resolution (dx = 0.30) spot check, and no convergence claim
is made for collision outcomes.

## Validation case (runs in seconds)

The E0 build-only mode of the dip driver prints the t = 0
diagnostics and exits — the cheapest end-to-end check that the code
builds the registered initial data:

```bash
# single-ball reference build (d = 0), G = 0
python phaseB2nbopt_t3dip_ckpt.py 0 0 0.30 0

# dip build at the well minimum, d = 7.5, G = 0
python phaseB2nbopt_t3dip_ckpt.py 0 7.5 0.30 0
```

Expected output (compare `run_outputs/phaseB2nbopt_t3_e0_G0_d7.5_output.txt`):

```text
T3D BUILD-ONLY t=0: Q=0.0000 E=652.5218 Q_L=342.0841 Q_R=-342.0841 max|phi|=1.1677 H_L2=0.000e+00 H/maxrho=0.000e+00
```

The same-code two-soliton threshold used by the §4.4 criteria is
2E = 673.581 (the d = 0 build at L = 15), and the static curve's
minimum is at d = 7 (E0 criteria (a), (b), (d) PASS — see
`records/phaseB2nbopt_tier3_results.md`). A full evolution leg
reproduces run #5:

```bash
python phaseB2nbopt_t3dip_ckpt.py 0 7.5 0.30 100   # run #5: bounded, E_m = 563.943 at t = 100
```

## Honesty notes

- FAILED and UNCLEAR verdicts are recorded in `records/` unaltered,
  including the corrected-criterion re-judgement of the flat-space
  reproduction test (§3.2) and the R2 expectations the masked probe
  missed.
- Drivers never print verdicts; classification is done against the
  pre-registered criteria in the design files.

## Papers and DOIs (index added Dec 3, 2026)

The code in this repository produced the four papers published on
Zenodo on November 4, 2026:

| Paper | DOI | Code in this repo |
|---|---|---|
| A finite-separation binding well in a frozen sextic Q-ball model: independent-code confirmation in flat space, first full-GR evolution, and a boundary-drainage triage | [10.5281/zenodo.23940828](https://doi.org/10.5281/zenodo.23940828) | repository root (Tier 3 drivers, core modules, `records/`) |
| Soliton Collisions in a Sextic Q-Ball Model: Pair Dynamics at Finite Separation and a Withdrawn Capture Claim | [10.5281/zenodo.23940887](https://doi.org/10.5281/zenodo.23940887) | `step8_collisions.py`, `step8_triageA_ckpt.py`, root drivers |
| Anomalous Perihelion Precession in a Refractive-Inertia Model: A Joint Four-Planet Determination of the Coupling β | [10.5281/zenodo.23940851](https://doi.org/10.5281/zenodo.23940851) | `mercury/` |
| Partial-Wave Scattering Phase Shifts and the Levinson Theorem for a Sextic Q-Ball: Symmetry Modes Only and a Ramsauer–Townsend Transparency Point | [10.5281/zenodo.23940865](https://doi.org/10.5281/zenodo.23940865) | `scattering/` |

Companion repositories: `sttaz-nov21-notes` (the November 21, 2026
notes) and `sttaz-einstein-house` (the Einstein-house papers).
