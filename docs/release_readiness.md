# Frozen v2 release readiness

Owner accepts milestones00–10. Feature freeze remains in effect. Status:
**WAITING_FOR_OWNER_RUN / INCOMPLETE**, followed by explicit owner release approval.
This report does not authorize a merge, tag, upload or publication.

## Release-blocking evidence and defects

- Missing full-resolution v2 Oxford case results and cached-reference comparisons
  must be completed/reviewed. The continuation schedules only missing candidate
  cases, never fresh historical replays or completed registrations.
- Each candidate must produce accepted deformable stages and satisfy the existing
  per-label Dice/NCC/folding limits. A rigid fallback, missing artifacts, a failed
  inversion/topology claim or an actual quality regression blocks release until
  addressed or explicitly deferred by the owner. No such missing candidate
  result is assumed to pass or labeled an established v2 regression.
- Candidate provenance and configuration identities must match. The Dixon mismatch
  is reconciled using a byte-verified copy of the originally executed plan plus
  an audit copy of the owner's later edit. Original evidence/manifest are retained.
  Do not resume the old batch using its edited config; use the new isolated plan.
- Owner review/approval remains required after completed results. No version/tag
  or registry publication is performed by preparation scripts.

## Resolved release mechanics

Project MIT attribution is filled from contributor metadata and repository
history. Pyable adds project attribution while retaining its existing PPA notice.
[Third-party inventory](../THIRD_PARTY_NOTICES.md) preserves ITK5/legacy NGF,
Nanobind, JSON, Boost and native runtime notices. Source, Python wheel and native
installation notice locations are documented. No third-party relicensing occurs.

Native installation, separate CMake consumer, CLI/JSON/Nanobind parity and installed
Pyable backend were verified previously: CTest23/23, harness50/50 and Pyable13/13.
Those suites are reused; no mathematical code changed and no exhaustive rerun is
performed here. New continuation orchestration gets focused dummy unit tests.
Packaging-only changes are checked through local wheel/source archive inspection,
isolated installation/import and unchanged extension/binary hashes.

[Installation and Pyable use](installation.md) provide actual source/local-wheel
commands. The candidate stays `2.0.0.dev0`; Pyable's local candidate remains3.1.2.
Python distributions exclude historical image datasets. Local Linux x86-64 CPU
artifacts are validated; portable manylinux/macOS/Windows packages are not claimed.

## Findings and investigations outside a required passing replay

The fresh historical replay failed deformable acceptance, with rejected
compression/folding and a rigid fallback. It is documented separately as a
reference-replay/protocol limitation, not a demonstrated v2 regression and not a
requirement to repeat the old registration. Cached historical transforms remain
the owner's chosen quality reference. They have no trustworthy runtime or RSS;
failed replay costs must not become a speed/memory comparison against v2.

The completed Dixon example improves ROI alignment but shows strong compression
and capped B-spline optimization. Its saved linear stage already scales anatomy;
no clinical or biological interpretation is made. One optional bone-prior trial
reuses that completed linear stage and applies the existing total-deformation
bending/finite-strain rigidity penalty via explicit `initializer: approximate`.
It preserves image settings, grid and completed-run budget. Femur/acetabulum
labels were confirmed by the owner. Its results are an investigation, not a new
default, tuning cycle or prerequisite for the unregularized compatibility scope.
Label overlap in that trial is informed by the prior, not independent ground truth.

Detailed patient-derived numbers, logs, hashes and private commands remain under
the ignored benchmark `runs/` tree, not in release packages. Public documentation
contains no original image paths, transforms or patient identifiers.

## Declared limitations and deferred validation

- Forward-only compatibility/Dixon jobs have no inverse-consistency measurement.
  A missing reverse map is unavailable, never an assumed zero. No landmarks or
  known patient mapping provide geometric error in mm; displacement is not error.
- Budget exhaustion is not convergence. Single observations do not establish
  speed/repeatability. Background-inclusive fixed-node Jacobians and deterministic
  Oxford samples do not prove global injectivity or topology preservation.
- CUDA accelerates seeded label-distance transforms only. Optimization, all
  metrics and transforms are not fully on GPU. SVF rejects CUDA. Device/VRAM
  validation and certified GPU/container distribution remain deferred.
- SVF supports one final residual stage; symmetric plans have one deformable
  stage per direction. Dense original-resolution integration and generic metric
  Jacobians can be costly. MSE has the validated sparse path. Finite support,
  spatial/time discretization and approximate negative-flow inversion remain.
- B-spline tissue regularization supports the documented composition limits;
  absorb scaled/nonrigid upstream maps explicitly. Penalties are not calibrated
  material laws, do not immobilize bones, and are not a topology barrier or FEM.
- Patient-level validation of advanced tissue/symmetric/SVF configurations remains
  **deferred/experimental**. Accepted bounded mathematical/synthetic milestones
  do not substitute for it. No new patient matrix or algorithm is introduced.
- Historical ITK4 containers/CI publication recipe are not certified v2 artifacts;
  broader binary redistribution needs a platform-specific linkage review.

Scope-limited limitations above can be documented for future versions. Missing
required candidate quality evidence, actual regressions and broken provenance
cannot be silently converted into limitations to declare the gate complete.

The historical Docker publication job now skips `v2.*`/`2.*` release tags.
It remains available for historical releases; no uncertified v2 container is
automatically published by that recipe. No hosted workflow was run here.
