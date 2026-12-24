# Changelog

## 2.1.0.dev0 — framework candidate, unpublished

- Audit fixes: NGF no longer crops the moving image to the fixed extent; sparse label
  sampling no longer aliases with image rows; the legacy 3DReg* programs build again;
  calibration ranks on quality only and its defaults survive a JSON round trip.
  NGF and sparse-label results change. NC/NGF/GD warn that `sampling` is ignored.
- Bending without rigidity uses an exact precomputed matrix. Jacobian maps and QC use
  analytic B-spline/linear derivatives; maps and the prior's sample loop are threaded.
- Opt-in `metric.minimum_samples` (MI/NMI samples per level) and
  `deformation_quality.roi_quality_tolerance` (allowed loss per label).

- Final corrective gate: negate GD maximization similarity/derivative in the shared
  minimization adapter; honor already-configured physical overlap margins for new
  terms. Defaults, optimizer scales and QC thresholds unchanged. Expensive GD
  central differences retained; affected-only owner validation pending.

- Complete optional Huber/Charbonnier, full-patch LNCC, native MIND and physical
  landmark metrics with sparse physical derivatives and composed-map chain rules.
- Shared-transform multi-image/multimodal channels, independent geometry, masks,
  matching value/gradient channel weights and physical-term spatial contributions.
- Tissue-aware acceptance/last-passing rollback, explicit fallback reports/warnings,
  adaptive debug artifacts/animation and bounded resumable resource-aware calibration.
- Compact SVF/prior caches; integrated derivative/topology safeguards retained.
- Final targeted audit corrections and owner-only full regression/framework handoffs;
  see [v2.1 release notes](docs/release_notes_v21.md). No publication authorized.


- Opt-in soft Dice of paired labels (`metric.dice`) and one-sided folding penalty
  (`regularization.folding`), CPU only; see [guide](docs/soft_dice_and_folding.md).
- Per-metric CUDA device/stream context, bounded resident allocations, explicit
  initialization fallback for `auto`, and operation/device/transfer reports.
- GPU cubic B-spline evaluation, linear interpolation and deterministic sparse
  transpose accumulation, connected to the existing MSE objective. No dense
  sample-by-parameter Jacobians or application buffer allocations during evaluation.
- Retain validated label-distance kernels and original entry point, using the
  shared context for device selection, memory limits and cleanup.
- Preserve CPU defaults and fixed-to-moving physical geometry; JSON/CLI/Nanobind
  and existing Pyable configuration/results expose optional execution selection.
- Correct metric microbenchmark grid selection. Numerical and bounded performance
  evidence: [CUDA B-spline gate](docs/cuda_bspline.md). Accepted separately from
  the failed absolute recovery and increased RAM for its MSE configuration.
- GPU legacy MI/NMI histograms, entropies and sparse derivatives reuse the
  resident B-spline pipeline. Avoid NMI's dense PDF/parameter tensor on CUDA;
  retain the original sampler and physical central-difference gradient convention.
  See [MI/NMI CUDA gate](docs/cuda_mattes.md) for numerical/performance evidence
  and inherited derivative approximation. This gate fails speed/RAM goals on
  the small M1200 case (6.6% slower, 12.7% more RAM); it is experimental.
  Later NGF/hybrid/spatial components have separate parity evidence and limitations;
  NGF trajectory parity remains experimental. No GPU release publication.

## 2.0.0.dev0 — frozen, unpublished candidate

- ITK 5.4.8 shared C++ registration core; simplified CLI/versioned JSON and
  optional Nanobind/Pyable interfaces, preserving historical registration paths.
- Physical knot-spacing option and mesh reporting; optional tissue-dependent
  bending/rigidity, direct/backward/inverse tools and symmetric inverse consistency.
- CPU stationary velocity integration, discrete objective derivatives and
  numerical topology/coverage checks with explicit limitations.
- Six readable configurations, original-resolution Pyable Dixon example,
  source/local-wheel installation instructions and owner-run release handoff.
- Release packaging: correct Pyable classifiers/package selection, conditional
  OpenMP CMake dependency, consistent development version display, and source
  distributions excluding historical image datasets.

See [release notes](docs/release_notes_v2.md) for limitations and pending approval.
No released 2.0 tag exists as part of this preparation; ITK4/1.3 is retained.

- Release completion preparation: guarded missing-v2-only Oxford continuation,
  cached historical quality comparison and separate replay diagnostics; audited
  executed/edited Dixon plans; optional bone-prior trial without repeating the
  completed linear stage. No registration algorithm/default changes.
- Complete maintainer attribution, retain inherited notices, and include native
  dependency license texts in source archives, installed packages and wheels.
- Document deferred patient-level validation of advanced transformations and
  separate release-blocking missing evidence from scope-limited limitations.
