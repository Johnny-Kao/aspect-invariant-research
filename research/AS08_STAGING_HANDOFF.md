# AS-08 Research Handoff for Staging

Status: Research sign-off complete for the selected mass-basis correction. This document authorizes no Research → Staging or Staging → Production transfer.

## Target and current state

- Upstream: `geodynamics/aspect`.
- Latest upstream `main` observed at handoff preparation: `be6940f86f54dac073658c8ed9b07e51eda83a9b`.
- Contributor fork: `Johnny-Kao/aspect`; its `main` is stale at `540a201c460759e160968bfc03323db8e7b76367`.
- Existing upstream PR #7485 is the separate zero-solubility fix. Its reviewer text suggestion is present on that branch. Do not add the Tian change to #7485.
- Proposed Staging branch: `fix/tian2019-water-mass-basis`, reconstructed from the exact current upstream `main` SHA, not from Research history or the old fork `main`.
- Upstream PR #6556 is an open feature for tracking water by lithology. It is not the same correction, but touches the surrounding reactive-fluid transport path; recheck its state/base immediately before Staging.

## Selected production code delta

In `source/material_model/reaction_model/tian2019_solubility.cc`, replace the direct sum/subtraction of solid-relative bound-water fractions and bulk-relative free-water fraction with a consistent bulk-water balance.

Let (b) be current water mass fraction relative to the solid, (f) current free-water mass fraction relative to the bulk, and (x) equilibrium bound-water fraction relative to the solid:

`W = b(1-f) + f`

`f_eq = max((W-x)/(1-x), 0)`

Use the existing lithology-weighted equilibrium (x). Do not change Tian polynomial coefficients, pressure cutoffs, averaging policy, reaction update, or other schemes.

## Selected production regression delta

Use the existing `tests/tian_water_mass_conservation.prm`, which currently runs repeated reaction substeps and can reach the expected endpoint despite a wrong one-step equilibrium target.

Change it to one full reaction step by setting:
- reaction time step = 100;
- fluid reaction time scale = 100;
- keep end time and maximum time step at 100.

This makes reaction fraction 1 and distinguishes the incorrect old target from the corrected target. Regenerate its reference outputs with the official ASPECT CTest reference-generation mechanism on the exact Staging HEAD. Add one concise changelog entry under `doc/modules/changes/` per project convention.

## Root cause and locked invariants

- Bound fluid and each Tian equilibrium saturation are mass fractions of the solid.
- Porosity is a volume fraction; its free-water mass fraction is computed from fluid density and bulk density before entering Tian.
- Total water mass fraction must remain invariant through reaction.
- At a full reaction step with available water, the new bound-fluid value must reach the lithology-weighted equilibrium value.
- Free-fluid output must be nonnegative, finite, and no greater than one for tested physical inputs.

## Evidence and reproducibility

Research branch: `research/as08-tian-mass-basis`, current handoff commit recorded in repository history.

Native Research CI:
- [Run 50681893667](https://github.com/Johnny-Kao/aspect-invariant-research/actions/runs/50681893667) completed successfully.
- Candidate patch applied to the reviewed ASPECT code in a disposable checkout; Debug build passed.
- 8/8 Tian-matching regressions passed with candidate references generated only in disposable CI.
- 14 additional actual-ASPECT cases passed: all four single lithologies, mixed lithologies, initial porosity 0–0.30, solid/fluid density pairs 2500/800 through 3600/1600 kg/m^3, pressure points around configured cutoffs and 0–55 GPa, and 350–1800 K.
- Maximum independently calculated absolute total-water mass-fraction error: 2.51e-10.
- Existing upstream references differed as expected; no upstream reference files were changed.

Staging reproduction should use the official Debug test container and CTest. Run targeted Tian regressions including the single-step mass-conservation test, then formatter checks. Re-read exact Staging HEAD and CI results before any further step.

## Claim boundary

The evidence supports the selected correction for the tested Tian configurations. It does not validate the Tian 2019 polynomial fit against the paper, make a global geodynamic-model accuracy claim, or establish correctness for untested physics/options. The wider Research matrix is evidence; do not copy its harness or workflow into the upstream delta by default.

## Rejected alternatives

- Keep the current formula and rely on repeated substeps: rejected because the endpoint test can converge despite an inconsistent one-step equilibrium target.
- Change reaction integration, water clipping, lithology weighting, or polynomial parameterization: rejected because Research evidence identifies the mass-basis mismatch in the equilibrium free-fluid target only.
- Fold the Tian fix into PR #7485: rejected because #7485 addresses zero-solubility and the maintainer explicitly described Tian as a similar follow-up.
