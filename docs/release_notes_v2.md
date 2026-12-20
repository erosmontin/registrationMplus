# v2.0 candidate release notes

Feature freeze accepted 2026-12-20. Milestones 09 and 10 are owner-accepted.
This is an unpublished `2.0.0.dev0` candidate, not an approved release.
Historical ITK4/1.3 remains a separate immutable reference.

## Included

- ITK 5.4.8 C++17 shared core, installed CMake package, retained `3DReg*`
  utilities, simplified `mplus` CLI, version-1 JSON, optional Nanobind and Pyable.
- Existing combined metrics, independent derivative weights, ROI, NGF, label
  distance guidance, multistage/pyramid plans and external initializers.
- Explicit historical/exact knot geometry with physical grid/mesh reporting.
  Existing configurations retain historical geometry and zero regularization.
- Optional fixed-space scalar/tissue bending and finite-strain rigidity. Rigid
  translation/rotation remain possible; stiffness does not pin bones in place.
- Independent reverse registration, analytic/numerical inversion, composition,
  displacement export, physical Jacobian maps and round-trip errors in mm.
- Optional joint inverse-consistent B-splines and CPU stationary velocity fields,
  integrated positive/negative flows and derivatives of discrete integration.

## Compatibility and numerical limits

Independent unidirectional registration remains the default. Existing Pyable
calls retain their two-tuple; `return_result=True` exposes native reports and
paired artifacts. Transform direction is **fixed physical points → moving
physical points**, including when warping moving intensities onto the fixed grid.
Arrays are z,y,x; vector components are physical x,y,z. Use HDF5 for composites.

An independently optimized backward map is distinct from the forward map's
numerical inverse or integrated negative-velocity inverse. Finite support,
interpolation and integration resolution limit inverse accuracy. Invalid
round-trip map samples are NaN. Failed topology/inversion is reported explicitly.

Symmetric plans support one deformable stage per direction. Independent SVF
supports one final residual SVF stage after a frozen initializer. Its dense
integration lattice remains at original image resolution through pyramid levels;
trace/basis memory can be substantial on full volumes. MSE has the validated
sparse field-Jacobian path. Other metrics retain generic dense Jacobians and
can be prohibitively expensive. Exact objective derivatives require consistent
metric implementations and matching value/derivative weights; independently
specified historical weights remain supported, not automatically reconciled.

Topology checks sample the stated reference cells and inverse domain. Positive
samples are **not global injectivity or topology preservation proofs**. Smooth
velocities can produce folded discrete maps; checks reject detected failures.
The synthetic evidence has spatial interpolation error floors and iteration
budget exhaustion, not proven optimizer convergence or clinical validation.
Tissue strengths are engineering penalty weights, not calibrated material laws.

CUDA covers the seeded label-distance transform kernel only. No full GPU
registration claim is made. SVF is CPU-only and rejects CUDA. This gate does not
validate device builds, CUDA patient performance, or global topology preservation.
See [SVF details](diffeomorphic_registration.md) and [milestone evidence](milestone10.md).

## Release mechanics and remaining approval gates

Local Linux CPU source installation, CMake consumer and local wheels are the
supported candidate artifacts. Pyable packaging now correctly declares Trove
classifiers as project metadata and restricts wheels to the `pyable` package;
its optional Mplus dependency and existing defaults are retained.
Source packages exclude historical image datasets; those files remain untouched
in the owner's source checkout. Installed CMake
exports request OpenMP only when used by the producing build. CLI and Python
candidate version strings now agree. There are no registration-algorithm changes
in this release preparation.

The owner-run two-case full-resolution comparison remains pending. Historical
cached transforms provide quality evidence, not runtime/memory; fresh binary
replays measure those. One observation per case is not a speed or reproducibility
claim. Forward-only compatibility jobs cannot report inverse consistency.

Distribution remains gated on completed candidate Oxford quality comparisons and
explicit owner approval. Project MIT attribution and inherited third-party
notices are now packaged; see [inventory](../THIRD_PARTY_NOTICES.md).
The edited Dixon plan has a byte-verified executed-plan audit, rather than
relabeling old results with a new optimizer budget. Fresh historical replay
failures are separate diagnostics; cached transforms are the quality reference.
An optional single bone-prior Dixon investigation reuses the saved linear stage;
it is neither a new default nor a completed validation claim.

Advanced tissue/symmetric/SVF patient validation is deferred and experimental;
accepted bounded tests establish only their documented mathematical/synthetic
scope. Existing ITK4 containers and Docker publication workflow are not validated
v2 artifacts. No publication is authorized here. No additional algorithms,
tuning cycle, patient matrix, pathology/FEM/learned-feature or uncertainty work is
included. See [release readiness](release_readiness.md) for blockers versus limits.

The historical Docker publication job now skips `v2.*`/`2.*` release tags.
It remains available for historical releases; no uncertified v2 container is
automatically published by that recipe. No hosted workflow was run here.
