# ASPECT invariant research

Independent research repository (not a fork). Upstream: https://github.com/geodynamics/aspect at `540a201c460759e160968bfc03323db8e7b76367`. Initial research repository contains test harnesses, not a complete upstream mirror. Harnesses retrieve pinned upstream files, including the Pyrolite table, and compile selected arithmetic using minimal stand-ins for ASPECT/deal.II data structures. ASPECT source is GPL-2.0-or-later; upstream attribution and license apply.

| Candidate | Invariant | Check |
|---|---|---|
| AS-04 | Depth and translation independence | Extraction reaction arithmetic, original vs candidate correction |
| AS-05 | Phase transition index consistency | Density interpolation, original vs candidate correction |
| AS-06 | Local water mass-fraction conservation | Zero solubility reaction, original vs candidate correction |
| AS-07 | Lookup domain and derivative consistency | Actual upstream table, baseline counterexamples only |
| AS-08 | Tian 2019 equilibrium free-water mass basis | Baseline vs candidate target, mass balance, and finite-step reaction checks |

Run `python3 research/check_as04_as07.py` or specify a candidate (e.g. AS-04), and run `python3 research/check_as08_tian.py` for AS-08. Formula-level CI success means the expected counterexamples and controls were observed. AS-08 is not a substitute for full-model tests. The native workflow compiles the reviewed ASPECT PR #7485 head `2ef9d260363bbc2e31d2ee1f889059eeb5fa55a7`, applies the candidate patch in a disposable CI checkout, and runs the Tian regressions. On 2026-12-20, the native run passed 8/8 Tian-matching tests and a 14-case actual-ASPECT matrix covering all four lithologies, mixed lithologies, initial porosity 0–0.30, solid/fluid density pairs from 2500/800 to 3600/1600 kg/m^3, pressure points around each configured cutoff and 0–55 GPa, and 350–1800 K. All cases conserved total water within 2.51e-10 absolute mass fraction. The old reference files differed from candidate outputs; regenerated references existed only in the disposable CI checkout. [Native matrix CI](https://github.com/Johnny-Kao/aspect-invariant-research/actions/runs/50681893667). AS-05 overlaps open upstream PR #7331; AS-06 is zero-solubility only; AS-07 derivative policy and endpoint correction require additional design. No AS-08 change has been submitted upstream.
