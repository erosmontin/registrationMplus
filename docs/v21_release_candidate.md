# v2.1 framework candidate: audit and owner validation

Latest continuation: [offline history and measured efficiency](v21_continuation_review.md)
postdate the full-suite/wheel evidence below. Targeted native, CLI, Nanobind/Pyable
and installed-renderer checks cover the changed components. Reuse the two frozen
corrective/RC-O owner protocols; the [new computational protocol](computational_owner_validation.md)
is separate. Changed sampling/stopping recovery, GPU integration and final packaging
remain owner gates. No release approval, merge, tag or publication is implied.


Corrective follow-up: confirmed GD minimization sign and ignored physical overlap
inset are fixed; short numerical/rollback checks pass. Corrected registrations
remain owner-run. See [final corrective iteration](v21_corrective_iteration.md).

Status (owner review2026-12-22): full CPU/GPU builds, CTest and installed wheel
PASS; framework PARTIAL PASS.33/34 original processes succeeded; corrected failed
rollback fixture passed its short targeted check. GD deformation quality and
new-metric optimization recovery remain unacceptable/unvalidated. See the
[completed owner review](v21_owner_validation_review.md) for release disposition.
The original preparation record below is historical where it says pending. Version2.1.0.dev0
is unpublished. Frozen v2.0 (`v2-integration`,58a998be1d7bfb02e74af469c0c4e5b0cf42e963)
is preserved. No merge/tag/publication without owner approval.

## Implemented sequence

1. Compact SVF basis/prior caches preserve integration and transpose derivatives.
   CPU remains the supported SVF path; dense adjoint tape is retained.
2. Tissue ROI Dice, HD95/ASSD, volume, shape, strain and Jacobian acceptance with
   explicit last-passing rollback; joint pairs checked atomically. Missing acceptable
   checkpoints fail. Optional mapped-domain coverage prevents empty-image escape.
3. Accepted-event adaptive physical snapshots, warped labels/intensity, displacement,
   Jacobians, deformed grids and GIF generation; output failures disable visualization.
4. Huber/Charbonnier, full-patch LNCC, native six-neighbor MIND and physical landmarks.
5. Shared-transform independent-geometry image channels, including multimodal metric
   combinations, per-channel masks/scalars and new-term spatial contributions.
6. Bounded resource-aware calibration, rejection-first quality ranking, low-resolution
   screening/refinement, reusable JSON, immutable provenance and resumable workers.

See [installation/Pyable](installation_v21.md), [metrics](physical_metrics.md),
[channels](image_channels.md), [calibration](calibration.md), [QC](deformation_quality.md),
[debug](adaptive_debug.md) and [release notes](release_notes_v21.md).

## Dedicated audit

| Area | Review / evidence and limit |
|---|---|
| Objectives and derivatives | New costs minimize a fixed normalized objective; matching value/derivative weights in consistent mode. Independent derivative weights remain explicitly approximate. Directional finite differences use three step sizes, including all new terms with actual integrated SVF, spatial priors and two-domain IC. |
| Combined scaling | Channel scalar weights multiply value and gradient equally. Each metric retains its own normalization/intensity units. Raw/effective diagnostic norms corrected; no automatic gradient renormalization or parameter tuning. Inherited MI/NMI central differences remain approximate despite CPU/GPU parity. |
| Composition / physical coordinates | New image terms now use original moving sources through total U(T(x)) and upstream spatial chain rule; native MIND descriptors are not rebuilt on prewarped sources. Landmarks include the same chain. Identity spatial Jacobians and typed joint-channel routing corrected. Historical legacy prewarping preserved. |
| Interpolation / sampling | Trilinear physical derivatives and symmetric knot slopes; explicit outside constant/zero derivative, moving-mask transitions and fixed-mass normalization. New deterministic striding is documented separately from unchanged legacy samplers. LNCC differentiates every patch point. |
| Multiresolution / domains | Per-channel physical smoothing/pyramids; retained B-spline refinement and compact ITK-order support checks. Primary transform domain is not automatically expanded to the channel union; SVF coverage/padding must be sufficient. |
| CUDA / memory | Existing validated kernels retained; actual mixed CPU/CUDA placement and child allocation aggregation corrected. Hardware/free memory reported, conservative auto selection, finite/nonnegative weight validation. Owned allocations/per-context limits are not aggregate peak RAM/VRAM. |
| Symmetric / SVF | Actual integrated objective adjoints, two-domain IC, upstream chain and rigid-motion-free priors checked. Guard rejects smooth velocities with negative discrete Jacobians. Dense tape remains; no global topology or real-image success claim. |
| QC / rollback | Initialization and completed checkpoints, explicit failed work/last accepted maps, no silently unacceptable fallback. Quiet CLI and Pyable warnings retain fallback visibility. Joint rollback atomic; tissue membership/coverage rules documented. |
| Calibration | Native bounded plan, stricter supplied thresholds preserved, reject before rank, skip CUDA probes for unacceptable CPU references, paired map/speed evidence before auto GPU, hard worker deadline/RSS checks. Completed workers recovered, orphan maps never re-registered; actual staged paths in selected JSON. Quality/performance of real calibration remains owner validation. |
| APIs / packaging | C++, JSON/CLI, Nanobind and current Pyable use common math. Typed channel setter, optional Pyable tests, diagnostics scopes and exported Python helpers corrected. C++ file-based calibration reuses Python coordinator on POSIX. CPU/CUDA native and Python targeted builds/install staging checked; full wheel/CTest gate prepared. |

## Numerical evidence

These are short correctness checks, not full performance or clinical validation.
Logs are retained under `build-v21-validation`; component JSON is under
`docs/validation`. Repeated accepted patient registrations were not run.

- New image/landmark costs through scaled/rotated upstream transformation: finest
  directional FD absolute error Huber2.44e-11, Charbonnier5.12e-10, LNCC1.25e-11,
  MIND2.74e-11, landmark5.40e-12. Piecewise boundary transitions are excluded.
- New terms + weighted priors + two-domain inverse consistency through actual SVF
  integration: absolute error4.46e-10/4.74e-12/1.13e-12 at h1e-3/1e-4/1e-5.
- Independent oblique channel geometry/masks/spatial weights: FD3.87e-11.
- Actual M1200 CPU Huber + CUDA MSE channel sum: value error3.55e-15, maximum
  gradient error1.20e-14, owned GPU1,962,520bytes. No speed claim from this test.
- Compact cache fixture: velocity29,024B versus old logical912,384B; prior6,400B
  versus247,000B. These are cache comparisons, not full-process memory reductions.
- Debug snapshots preserve accepted parameters and evaluation counts; frame/artifact
  caps and termination tested. QC rejects a translated out-of-image rigid map even
  though its determinant is1 and strain0.
- Calibration tests mock expensive registrations and exercise actual subprocess
  deadline/RSS rejection. They validate orchestration, not selected registration quality.

The latest owner Dixon2.5mm batch completed18 configurations. Reuse its existing
reports and the frozen NGF/spatial review. It demonstrates workload-specific CUDA
acceleration but does not accept folding/compression or NGF trajectory parity.
Both labels are bone:1 acetabulum,2 femur. No patient configurations were rerun.

## Final owner commands — completed, retained for provenance

Both owner batches completed. Preserve their results; do not rerun completed jobs.
The original commands are retained for provenance:

```sh
/data/PROJECTS/mplus-regression/runs/handoffs/v21-regression-rc-01/run.sh
/data/PROJECTS/mplus-regression/runs/handoffs/v21-framework-rc-01/run.sh
```

The regression handoff records clean source/Pyable commits and CMake-cache hashes,
then builds all CPU/GPU targets serially, runs CTest once per build (failed tests
only on resume), and builds/installs/imports an isolated wheel. The framework
handoff freezes binaries, modules, runtime libraries, phantom inputs, configurations
and runner hashes. It contains34 small cases/workflows when CUDA is included:
all supported metric families, transform families, paired/symmetric/inverse paths,
channels, priors, QC, debug and calibration. This is bounded coverage, not a metric
by transform Cartesian matrix or tuning campaign. All scientific accuracy cases
share the same24³ physical evaluation region; workflow tests are reported separately.

Structured per-job JSON, native reports, optimizer termination, quality, mapping
error, Jacobians, round trips where available, elapsed time, RSS, owned GPU memory
and sampled process VRAM are retained in these directories. Sampling is a peak
lower bound and missing NVML measurements are explicit. This tiny common fixture
has deforming labels; it is not a rigid-bone clinical model. Guards/QC may legitimately
reject cases, and such outcomes are reported rather than forced into a pass.
Private frozen runtime libraries are not a redistributable release package.

## Release decisions

Release-blocking checks still pending: owner CTest/build/wheel gate and review of
framework results, especially default compatibility and new joint/channel paths.
Any confirmed derivative, transform, rollback, packaging or silent-placement defect
from that gate blocks release until fixed. No failed known check is relabeled passed.
A full install attempted from the earlier partial CPU build correctly failed on
an unbuilt legacy executable; modern CLI/core and Python staging succeeded. The
owner all-target build verifies the full legacy installation/consumer tests.

Declared limitations rather than blockers to the opt-in framework release:
experimental CUDA NGF trajectories; partial GPU coverage; inherited approximate
MI/NMI derivatives; increased host memory in some CUDA runs; per-context caps;
CPU/dense SVF tape and guarded trajectory rejection; sampled rather than global
topology; no spatially weighted legacy estimators; primary finite transform domain;
Linux calibration orchestration and heuristic screening criteria; deferred patient
and cross-modality validation of advanced features. These cannot be marketed as
validated anatomy, complete GPU acceleration or global topology preservation.

The owner must approve final scope/results before any merge, tag or publication.
