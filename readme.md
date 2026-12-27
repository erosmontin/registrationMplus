# Image Registration Based on mPlus (v2.1 development candidate)
![GitHub last commit](https://img.shields.io/github/last-commit/erosmontin/registrationMplus)
![GitHub issues](https://img.shields.io/github/issues/erosmontin/registrationMplus)

![GitHub forks](https://img.shields.io/github/forks/erosmontin/registrationMplus)
![GitHub stars](https://img.shields.io/github/stars/erosmontin/registrationMplus)

# registrationMplus

For the bounded two-image/optional-ROI entry point, see
[automatic calibration](docs/calibration.md), the
[small JSON example](examples/config/anatomical_auto.json) and
[current integration/owner-validation status](docs/anatomical_workflow_integration.md).
Existing explicit registration defaults remain unchanged.


[![Zenodo](https://zenodo.org/badge/github/erosmontin/registrationMplus.svg)](https://zenodo.org/badge/latestdoi/github/erosmontin/registrationMplus)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.19003914.svg)](https://doi.org/10.5281/zenodo.19003914)
This project implements a multi-metric registration strategy that combines Mutual Information (MI), Normalized Gradient Field (NGF), Mean Squared Error (MSE), and Normalized Correlation (NC) techniques. Developed using the Insight Segmentation and Registration Toolkit (ITK), this method is specifically designed for applications in pediatric oncology.

Pediatric oncology presents a particularly challenging scenario for image registration. Children's brains undergo significant anatomical changes as they grow, and these changes are further complicated by treatment-induced deformations—such as those caused by hydrocephalus or surgical interventions—which can result in nonuniform and unpredictable alterations in tissue structure. Traditional registration methods often struggle to accurately align images acquired across extended periods, as they may not adequately account for these rapid and heterogeneous changes. To address these challenges, our multi-metric registration strategy leverages ITK's powerful and flexible framework to integrate MI for robust intensity-based alignment, NGF to capture spatial gradients and edge information, MSE for direct intensity matching, and NC for correlation-based alignment. This complementary approach is specifically designed for pediatric oncology, where precise image registration is essential for tracking treatment outcomes and correlating radiotherapy dose with neurocognitive effects over long-term follow-up.


For a detailed description of the method, please refer to our article:  
[A multi-metric registration strategy for the alignment of longitudinal brain images in pediatric oncology](https://link.springer.com/article/10.1007/s11517-019-02109-4)

[Publication list](https://biodimensional.com/)


![Bsplines registration example](img/registration.gif)
## v2.1 framework candidate

The approved feature sequence is implemented; final owner validation is pending.
Start with [installation and Pyable usage](docs/installation_v21.md),
[release notes](docs/release_notes_v21.md) and the
[audit / resumable owner commands](docs/v21_release_candidate.md).
Optional physical metrics, shared multimodal channels, anatomical rollback,
adaptive visualization and calibration preserve existing defaults. Partial CUDA
coverage and unresolved patient-quality limitations are documented explicitly.

Current continuation: [offline native history / mplus-debug](docs/offline_debug.md),
[measured sparse/shared evaluation](docs/computational_profile.md),
[optional sampling](docs/anatomical_sampling.md), [convergence monitoring](docs/convergence_monitoring.md)
and the [affected computational owner protocol](docs/computational_owner_validation.md).
Legacy `3DReg* --snapshotdir` documentation below describes its historical interface;
modern `mplus`/Pyable history is rendered separately after registration.

## v2 integration documentation

The ITK 5.4.8 integration branch preserves the historical B-spline defaults and
adds optional [spatial bending and rigidity](docs/spatial_regularization.md),
[direct/inverse and symmetric registration](docs/milestone10.md), and
[stationary velocity fields](docs/diffeomorphic_registration.md). Numerical
validation and supported-combination limitations are documented with each gate.
[Release candidate preparation](docs/v2_release_candidate.md) records the
remaining owner-approved release checks; this branch is not a tagged v2 release.

## Features

- **Multi-metric registration:** Combines MI, NGF, MSE, NC, GD, and NMI to optimise registration accuracy.
- **Composite cost function:** `V = α·MI + λ·NGF + ν·MSE + ζ·NC + ρ·GD + σ·NMI + κ·LabelDist`.
- **Non-rigid 3D registration:** B-spline transform efficiently handles deformations in brain images.
- **Metric calibration utility:** `3DRegCalibrate` sweeps similarity-transform perturbations and reports unit-weight value ranges, absolute ranges, derivative norms, and relative weight ratios.
- **Rigid & affine transforms:** Similarity (7-DOF) and affine (12-DOF) transforms for global alignment.
- **Multi-resolution affine:** `3DRegAffineMultiLevel` applies a coarse-to-fine multi-resolution pyramid to the affine registration.
- **Three derivative-merging modes:**
  - *Mode 0 (raw weighted sum)* — mathematical consistency requires matching value/derivative weights and exact component derivatives. **(default)**
  - *Mode 1 (normalised)* — normalise each metric gradient to unit length before merging; suitable only for gradient-descent optimisers.
  - *Mode 2 (main-metric adaptive)* — automatically scale all gradients to match one designated "main" metric's magnitude, then merge; safe for LBFGS-B and frees the user from manual weight tuning.
- **Modality presets:** `--modality multimodal` (MI+NGF) or `--modality singlemodal` (MSE+NC) apply sensible default weights; any weight explicitly supplied on the command line overrides the preset.
- **Iteration snapshot observer:** Save mid-axial PNG (fixed | resampled | checkerboard) or full 3D NIfTI volumes at configurable iteration intervals.
- **Label map / ROI support:** Optionally provide integer label maps (segmentations) for both fixed and moving images to:
  - **Monitor registration quality:** Per-label Sørensen–Dice coefficient is printed at every N iterations, giving real-time feedback on how well structural regions are aligning.
  - **Guide the optimiser:** A signed-distance-transform term (κ) can be added to the composite metric and its analytical derivative, so label boundary information directly influences the optimisation.
- **Multithreading support:** Accelerates computation for large 3D datasets.
- **Version flag:** Registration executables accept `--version` to print the version string and exit.
- **Open source:** Freely available for research and development.

## Installation

### Prerequisites

Make sure your system has the following dependencies installed. You can install them using the commands below:

```bash
sudo apt-get update
sudo apt-get install -y cmake build-essential
sudo apt-get install -y libpng-dev libjpeg-dev libtiff-dev libdcmtk-dev libfltk1.3-dev libeigen3-dev
sudo apt-get install -y libboost-all-dev
```

Build or install ITK **5.4.8** separately; ITK4 belongs to the historical 1.3
reference. Follow the [v2 installation and local wheel instructions](docs/installation.md)
and [six configuration examples](examples/config/release/README.md).
The container recipes below are historical and are not certified v2 artifacts.

## Building
```bash
git clone https://github.com/erosmontin/registrationMplus.git
cd registrationMplus
mkdir build && cd build
cmake ../src -DITK_DIR=/path/to/ITK-5.4.8-build -DCMAKE_BUILD_TYPE=Release
make -j4
```

The registration executables and calibration utility are placed in `build/bin/`:
- `3DRegCalibrate` - Metric calibration and weight-suggestion utility
- `3DRegSimilarity` — Similarity (7-DOF) registration
- `3DRegAffine` — Affine (12-DOF) registration
- `3DRegAffineMultiLevel` — Multi-resolution affine (12-DOF) registration
- `3DRegBsplines` — Non-rigid B-spline registration

### Native numerical regression tests

The `v2.1-dev` branch requires ITK 5.4.8 and C++17 (branch `1.3` keeps ITK 4.13).
Build ITK 5.4.8 with `-DModule_ITKReview=ON` and use a separate build tree to preserve historical executables:

```bash
cmake -S src -B build-sampling-tests -DBUILD_TESTING=ON -DITK_DIR=/path/to/ITK-5.4.8-build
cmake --build build-sampling-tests --parallel 2
ctest --test-dir build-sampling-tests --output-on-failure
```

Main-metric sampling must be finite and in `[0, 1]`. Zero sampling is allowed
only when **both** the value and derivative weights of that metric are zero.
An active value-only or derivative-only term requires positive sampling.
The tests cover sampling validation, zero-sample disabled terms, reproducible
metric sampling, central finite differences for all five NGF kernels, and Mplus
MSE derivatives for translation, similarity, affine and B-spline transforms on
anisotropic, oblique geometry. The linear-interpolator MSE regression also
checks translation derivatives on axis-aligned and oblique images with one and
two threads. At voxel knots, the MSE metric averages the two one-sided
interpolation slopes for each transform-parameter direction; the value still
uses ITK's original linear-interpolation MSE objective. This resolves the
previous translation mismatch (analytic `-0.004131` vs finite-difference
`-0.002550` at `1e-4`) in the native regression. Registration-level benchmark
validation has not yet been rerun for this derivative change.

The NGF derivative path converts spatial derivatives from voxel-index to
physical coordinates and refreshes the moving-image and gradient-filter
pipelines after transform changes. In warp-then-gradient mode, it differentiates
the discrete warp-then-gradient objective using the adjoint of the physical
gradient stencil, including the transform-dependent effective eta
(`noise × mean gradient magnitude`). Linear interpolation derivatives use
parameter-specific symmetric slopes at voxel knots (a coordinate stored as
`n-ε` is anchored at knot `n`); cubic B-spline transforms use local coefficient
support in both derivative modes. Precompute-gradient mode differentiates its
implemented native-vector-field interpolation and transform mapping. Its forward
objective still preserves the existing approximation of resampling NGF vector
components without transforming those components. Built-in NGF kernels provide
analytic derivatives with respect to the moving NGF vector; custom kernels remain
compatible through a centered finite-difference default.

Native finite-difference tests (best of steps `1e-1`…`1e-5`, unchanged 12%
threshold; cache round trips at 5%) cover all five kernels, translation on
axis-aligned and oblique geometry at 1 mm and 2 mm NGF spacing, a high-noise
case (noise coefficient 1.0), and similarity, affine and B-spline transforms at
identity and nonidentity settings with precompute enabled and disabled, plus a
cubic-interpolator path. Measured best-step relative errors before (1.3 HEAD) and
after the adjoint: oblique translation 19.1%/40.2% -> 0.07%/0.02% (1/2 mm NGF),
high noise 65.4% -> 0.74%, B-spline coefficient 129 at identity 52.8% -> 0.09%,
nonidentity 56.4% -> 0.006% (warp-then-gradient) and 170.8% -> 0.001%
(precompute). The metric value is unchanged (HEAD and current finite differences
are identical).

The NGF objective is only piecewise smooth: Mplus resamples the moving image to
the fixed NGF grid size with default value 0, so grid points crossing the
linear-interpolator buffer edge cause value jumps, and in warp-then-gradient
mode the global effective eta propagates such jumps to every vector. The
nonidentity similarity/affine test perturbations therefore keep a positive
buffer margin (about 0.24/0.34 NGF voxels), and precompute checks use
`SetOverlapPaddingMM(3)`; Mplus ignores `SetFixedImageRegion` crops for its
sub-metrics. Boundary derivatives are not claimed. Known pre-existing
geometry follow-ups: the moving NGF grid uses the fixed grid size, rounding up
the NGF grid size zero-fills its last rows, and the effective eta averages over
out-of-buffer pixels.

Single-thread NGF cost for a 48³ B-spline problem (1536 parameters, median per
`GetValueAndDerivative`): warp-then-gradient 1.27-1.35 s (HEAD) vs 0.52 s;
precompute 1.26-1.30 s (HEAD) vs 0.90-0.92 s.

Smoke profile (FT1025, 2 mm, grid16, seed 42, warp-then-gradient; precompute
is not exercised), three interleaved repeats each against the original 1.3
executables: final guide Dice 0.66111/0.75641 vs 0.66098/0.75639, NCC 0.54104 vs
0.54107, sampled folding 0 in both, Jacobian min/p01/median/p99
0.1406/0.3158/0.9840/1.9074 vs 0.1407/0.3158/0.9840/1.9076; all comparisons
pass. B-spline cost per objective evaluation is 0.508-0.509 s vs 1.024-1.025 s
(earlier single pre-adjoint run 0.550 s); peak RSS 2.155 vs 2.153 GB. The
optimizer now stops at iteration 18 (105 evaluations) with an L-BFGS-B
line-search `Failure` instead of the function-tolerance stop at iteration 19
(138 evaluations), so wall time (58.9 s vs 146.8 s) is not a like-for-like
speed comparison. Both trajectories need repeated line-search restarts from
iteration 16, where the sampled MI term (about 97% of the gradient norm) is
unchanged; the benchmark accepts the stage from quality QC and does not yet
record the optimizer stop reason. These results do not replace regression or
full-resolution validation, and do not establish optimizer convergence or
registration-quality acceptance. In particular, a successful quality-QC
comparison is not evidence that a registration completed successfully when its
optimizer reports a line-search failure.

The NMI derivative aggregation now precomputes joint-entropy weights and
traverses the parameter-contiguous joint-PDF derivative buffer while preserving
the accumulation order for each parameter. A focused NMI finite-difference test
passes. In one instrumented 2 mm/grid16 profile, `gprof` attributed 10.49 s
(56.6% of sampled CPU time) to NMI value-and-derivative evaluation before the
change and 1.34 s (13.8%) after; these single instrumented runs are diagnostic,
not a speed claim. A seed-42 128-iteration FT1025 grid16 comparison passed with
identical reported quality and transform/image outputs. Its single-run wall
times differed (148 s vs 82 s) while peak RSS stayed about 2.15 GB, so controlled
repeats are still required before claiming a registration speedup.

All registration and calibration executables accept `--sampling-seed` (default
`42`). Mplus derives per-metric deterministic seeds from it. Profile runs record
and forward the seed, and comparisons reject runs with different seeds.

### C++ registration core (`Mplus::core`)

The build exports header-only CMake targets `Mplus::metrics` (Mplus/NGF metrics) and
`Mplus::core` (reusable registration API, `src/core/include/mplus/`). After `cmake --install`,
consume them with:

```cmake
find_package(Mplus 2.0 REQUIRED)
target_link_libraries(myapp PRIVATE Mplus::core)
```

```cpp
#include <mplus/Registration.h>
mplus::Stage sim;                      // similarity, RSGD, MI by default
sim.kind = mplus::TransformKind::Similarity;
sim.levels = {{4, 2.0}, {2, 1.0}, {1, 0.0}};   // shrink factor, smoothing sigma (mm)
mplus::Stage bs;                       // B-spline (L-BFGS-B) refining the linear result
bs.kind = mplus::TransformKind::BSpline;
bs.bspline.gridSpacingMM = 25.0;
mplus::Registration<> reg;
reg.SetFixedImage(fixed); reg.SetMovingImage(moving);   // optional SetFixedLabels/SetMovingLabels
reg.AddStage(sim); reg.AddStage(bs);
auto result = reg.Run();   // result.transform: fixed->moving CompositeTransform [linear, B-splines]
```

Stages run in order. Linear stages refine one linear transform, and each B-spline stage is
composed on top (`x_m = L(B1(B2(x_f)))`). Metric settings (`mplus::MetricSettings`) mirror
the CLI options and defaults. With identical settings, `registration_core_cli_parity` shows
bit-identical results to `3DRegSimilarity` and `3DRegBsplines -W`.

`mplus/Outputs.h` provides `WarpImage`, `WarpLabels` (nearest neighbour), `DisplacementField`
and `ReadTransform`/`WriteTransform` (`.h5` / `.tfm`, composite-aware).

### Simplified CLI (`mplus`) and JSON configuration

```bash
mplus register fixed.nii.gz moving.nii.gz -o registered.nii.gz          # similarity+bspline preset
mplus register fixed.nii.gz moving.nii.gz -o reg.nii.gz -p affine --threads 8
mplus register -c examples/config/multistage_labels.json                # full JSON plan
mplus register -c plan.json --dry-run                                   # validate and print the plan
mplus apply moving_labels.nii.gz -r fixed.nii.gz -t reg_transform.h5 -o labels.nii.gz --labels
mplus config -p affine+bspline > plan.json                              # editable resolved plan
mplus presets
```

Precedence is defaults < preset < config file < command-line flags. The transform output
defaults to `<output stem>_transform.h5`. Configs follow schema `mplus.config` version 1
(`src/core/include/mplus/Config.h`); unknown keys are errors. Omitted values take the
defaults printed by `mplus config`. A term's `derivative` weight defaults to its `weight`.
Keys reserved for later milestones (`channels`, `fixed_mask`, `moving_mask`,
`spatial_weight`, `regularization`) are rejected with the planned milestone. Examples are in
[examples/config](examples/config). The legacy `3DReg*` executables remain available.

Performance options (milestone 07). All are optional, and the defaults reproduce earlier results:

| Key | Values (default first) | Effect |
|---|---|---|
| `metric.sampler` | `random`, `stratified`, `gradient` | Fixed MI/NMI sample selection; `gradient` uses `sampler_gradient_fraction` (0.5) of samples weighted by the fixed-image gradient magnitude |
| `metric.dice`, `regularization.folding` | off | Soft Dice of paired labels and folding penalty; see [guide](docs/soft_dice_and_folding.md) |
| `metric.mi_implementation` | `legacy`, `v4` | Opt-in ITK5 Mattes v4, with a sign adapter for existing optimizers; see limitations below |
| `metric.ngf_eta_estimator` | `legacy`, `foreground` | First capped foreground voxels, or deterministic samples spanning all foreground ranks |
| `metric.ngf_bspline_cache` | `true`, `false` | Cache B-spline weights per grid point for NGF warping |
| `metric.ngf_reference_adjoint` | `false`, `true` | Use the slower reference NGF adjoint (validation only) |
| linear `optimizer.type` | `rsgd`, `lbfgs` | `lbfgs` requires `scales: physical_shift`; options `line_search_accuracy` (0.9) and `default_step_length` (1.0) |
| linear `optimizer.scales` | `legacy`, `physical_shift` | Parameter scales from the maximum physical voxel shift |
| `backend` | `cpu`, `cuda`, `hybrid`, `auto` | v2.1: eligible CUDA components report actual placement; coverage remains partial. NGF is experimental, and SVF integration/consistency remain CPU. See [hybrid execution](docs/hybrid_execution.md). CUDA requires `-DMPLUS_ENABLE_CUDA=ON`. |
| `gpu` | `{"device": 0, "memory_limit_mb": 0}` | CUDA ordinal and per-context owned-buffer budget in MiB; zero means no application cap. CPU remains the default. |

See [CUDA B-spline execution](docs/cuda_bspline.md) for supported combinations,
actual-device reports, numerical evidence, end-to-end timing and memory limitations.
MI/NMI and NGF acceleration are subsequent gates; this is not full GPU registration.

Per-level reports include `evaluations` (metric evaluations), which separates the cost per
evaluation from convergence. The `mplus_bench` tool measures the cost per evaluation of each
term. In milestone 07 tests, `stratified`/`gradient` sampling, `physical_shift` scales, `lbfgs`
and `cuda` showed no robust accuracy or speed gain over the defaults. They are kept for
experiments.

#### ITK5 Mattes migration gate

The build and installed package require ITK 5.4.8 or newer. Obsolete ITK4 transform-I/O
branches are removed; historical ITK4 stays on branch `1.3`. Legacy metric algorithms,
NMI, NGF, label distances and optimizers remain available. Boost is still needed only
for the optional legacy CLIs.

`mi_implementation: "v4"` selects maintained
`itk::MattesMutualInformationImageToImageMetricv4`. The adapter preserves the existing
sampler/seed and hard/soft ROI policy, negates v4's descent direction to obtain `dE/dp`,
and leaves independent Mplus value/derivative weights, scales and composition unchanged.
It currently requires linear image interpolation. Existing CLI/JSON/Python interfaces
share this native implementation; NMI is unaffected.

This is **not an exact-objective replacement**: ITK v4 determines the fixed histogram
range from sampled points, whereas legacy Mattes uses the buffered image (or hard mask).
Its sparse point coordinates are float, including on oblique grids. Both paths use
central-difference image gradients rather than exact linear-cell derivatives for arbitrary
images. Finite-difference checks on a multilinear fixture verify sign and scaling without
that interpolation approximation; no general claim of exact derivative equivalence is made.
`explicit_pdf_derivatives` and B-spline weight caching still control the legacy path;
native v4 manages its own derivatives and does not use the legacy weight cache.

On one 32³ known-deformation phantom (seed 42, 4 threads, identical budgets; 3 repeats):

| Measurement | Legacy | v4 |
|---|---:|---:|
| Similarity stage median | 0.213 s / 13 evaluations | 0.147 s / 12 evaluations |
| B-spline stage median | 1.798 s / 71 evaluations | 10.870 s / 71 evaluations |
| Whole registration median (range) | 2.029 s (1.935–2.083) | 11.081 s (11.037–11.270) |
| Mean mapping error, similarity / final | 0.224 / 0.707 mm | 0.228 / 0.209 mm |
| Peak RSS | 16–17 MiB | 629 MiB |

Both B-spline runs reached the evaluation budget, **not convergence**. The legacy B-spline
step worsened mapping error despite improving its objective. Neither result establishes
a general accuracy advantage. Warm value+derivative measurements (3 calls, 4 threads) were
13.56 / 11.67 ms for similarity and 30.40 / 244.26 ms for B-spline (legacy / v4).
At 1 thread they were 12.23 / 14.53 ms and 32.79 / 218.78 ms: no useful B-spline scaling.
V4 eliminates repeated Jacobians per histogram bin but still uses dense
parameters × bins² storage and dense parameter loops for B-splines.
**Keep legacy as default**, especially for deformable registration.

The modern `RegularStepGradientDescentOptimizerv4` and `ImageRegistrationMethodv4`
offer native scales estimators, physical-unit pyramids and transform adaptors. Replacing
the current driver would require bridging every Mplus component's derivative convention
and reproducing the existing residual prewarp/composition. That unvalidated migration is
deferred; no optimizer, multiresolution schedule or convergence criterion changes here.

#### Automatic NGF noise coefficient versus effective eta

`fixed_eta` / `moving_eta` are historical names for the **noise coefficient** `c`.
A negative value requests estimation for that image; explicit values are no longer
overwritten merely because the other image requests estimation. Initialization no longer
mutates these settings, so a reused metric re-estimates correctly at a new level.
The explicit C++ `SetAutoEstimateEta(true)` override still forces estimation of both
coefficients for legacy callers; the JSON API uses the per-image negative-value requests.

Both images are resampled to the existing NGF working grid and independently min/max
normalized to [0,1]. Foreground means intensity strictly above 5% of the normalized
range, not an anatomical mask. The legacy median uses the first
`max(20000, floor(0.05 * total_voxels))` foreground voxels, capped by availability.
Thus the former `fg voxels: 20000/20000` meant sampled / budget, **not foreground / image**.
The optional `foreground` estimator spreads the same sample budget across foreground ranks,
removing the leading-raster bias without randomness. C++ `GetFixedNoiseEstimate()` and
`GetMovingNoiseEstimate()` expose actual sampled, foreground and total counts. Routine
estimator messages are removed; degenerate-image warnings remain explicit.

The objective uses `eta_effective = c * mean(norm(gradient))` over the **full NGF field**.
The coefficient is estimated once per `Initialize()`/level, not per optimizer evaluation.
Fixed NGF/eta are cached; warp-then-gradient moving eta is recomputed only when parameters
change. Its existing dynamic-eta chain rule is unchanged. Precomputed NGF retains its
accepted approximation and fixed native moving-field eta.

In the focused padding/reflection test, legacy coefficients were 0.001487 / 0.038866
after reversing voxel order; `foreground` returned 0.016860 in both orders and with added
background. Here the effective eta was 0.000774, not 0.016860. This does **not** make the
objective invariant to FOV, cropping or resolution: background dilutes the full-field
mean, cropping changes tissue/range, and spacing/resampling changes gradients.
Known moving-grid/FOV limitations remain documented in the roadmap, not silently fixed.

Focused native checks are `mattes_v4_regression` and `ngf_eta_regression`.
The short recovery comparison can be reproduced with
`build-itk5/tests/mattes_v4_regression registration legacy 4` and the same command
with `v4`; each reports JSON with timings, memory, recovery and optimizer stop reasons.
For owner-run Dixon profiling, `mplus_bench` accepts
`--mi-implementation legacy|v4` in addition to the existing config/image/stage options.
The profiler's similarity perturbation now targets translation parameters 3/4, not
parameter 6 (scale); old similarity microbench timings are not a like-for-like baseline.

### Initial transforms and B-spline initialisation

All transforms map fixed to moving points. The initial transform is set once per run, in one of three ways:
- `inputs.initial_transform` in JSON, or `--initial-transform` on the CLI. This accepts a linear, B-spline or composite ITK transform file (`.tfm`, `.txt`, `.h5`, `.mat`). Any other image file is read as a dense displacement field, `u(x) = T(x) - x`.
- `inputs.initial_landmarks`, a CSV or whitespace-separated file with one `fx fy fz mx my mz` row per landmark (physical mm). It cannot be combined with `initial_transform`. A linear first stage starts from the ITK `LandmarkBasedTransformInitializer`, which needs at least 3 landmarks, or at least 4 for affine. A B-spline first stage instead fits the landmark displacements.

Each B-spline stage has an `"initializer"` that sets how the transforms upstream of it are used:

| `initializer` | Behaviour |
|---|---|
| `residual` (default) | Upstream transforms are kept and composed. The new B-spline starts at zero and optimises a residual, `x_m = U(B(x_f))`. |
| `refine` | Upstream B-splines and displacement fields are least-squares fitted onto the new grid and then removed. The linear transform is kept. Use this for coarse-to-fine grids. |
| `approximate` | Every upstream transform, linear included, is fitted into the new B-spline and then removed. |

Absorbed transforms are removed from the result, so they are never applied twice. Coefficients are fitted by least squares, not sampled at the control points:
- **Global sources** (linear, B-spline or a composition of them): an exact separable solve over the B-spline domain.
- **Displacement fields**: a regularised fit restricted to the fixed image, because the field is undefined outside it.

The fit error is reported as `initialisation fit` on the CLI and as `Result.fits` in Python. Measured on independent points (`bspline_init_regression`):
- Affine fit and nested-grid refinement are exact (≤1e-14 mm).
- Non-nested refinement: ≤0.03 mm.
- Dense float field: ≤0.004 mm.

```python
res32 = mplus.register(fixed, moving, "affine_bspline32.json")
refine = {"stages": [{"transform": "bspline", "initializer": "refine", "grid": {"spacing_mm": 16}}]}
res16 = mplus.register(fixed, moving, refine, initial=res32.transform)
print(res16.fits)   # [{'stage': 'bspline', 'rms_mm': ..., 'max_mm': ...}]
field = mplus.displacement_transform(u_zyx3, fixed)          # dense field -> initial transform
res = mplus.register(fixed, moving, cfg, landmarks=(fixed_pts, moving_pts))  # (N, 3) mm arrays
```

See `examples/config/bspline_refine.json`. Pyable forwards `initial=` and `landmarks=` from
`Imaginable.registerTo(...)`.

### Python API (`mplus`, nanobind)

Build and install the native module into the active environment (needs nanobind and
scikit-build-core; `ITK_DIR` points to the ITK 5.4 build):

```bash
ITK_DIR=/path/to/ITK-5.4.8-build pip install --no-build-isolation .
```

```python
import SimpleITK as sitk, mplus
fixed, moving = sitk.ReadImage("fixed.nii.gz"), sitk.ReadImage("moving.nii.gz")
res = mplus.register(fixed, moving, "config.json", seed=1)  # or preset="affine"; same schema as the CLI
warped = mplus.warp(moving, res.transform, fixed).to_sitk()
T = mplus.to_sitk_transform(res.transform)   # fixed -> moving, the sitk.Resample convention
```

Arrays are `[z, y, x]` with xyz spacing, origin and direction (`mplus.Image`); SimpleITK images
are accepted directly. Pyable exposes the same API through
`moving.registerTo(fixed, method="affine", backend="mplus")` (Pyable `mplus-integration`
branch). With CMake, `-DMPLUS_BUILD_PYTHON=ON` builds the module and the `python_api` test. The
older `python/mplus` subprocess wrapper (v1.2) is separate and not installed.

---

## Registration Executables

All four programmes share the same `itkMplus` composite metric and most CLI options. They differ in the **transform model** and **optimiser**.

| Executable | Transform | DOF | Optimiser | Typical use |
|---|---|---|---|---|
| `3DRegSimilarity` | `Similarity3DTransform` | 7 (3 rotation + 3 translation + 1 uniform scale) | Regular-Step Gradient Descent (RSGD) | Quick global alignment with isotropic scaling |
| `3DRegAffine` | `AffineTransform` | 12 (9 matrix + 3 translation) | RSGD | Full linear alignment (rotation, translation, scaling, shearing) |
| `3DRegAffineMultiLevel` | `AffineTransform` | 12 | Multi-resolution RSGD | Coarse-to-fine affine; better convergence basin |
| `3DRegBsplines` | `BSplineTransform` (cubic) | Grid-dependent | LBFGS-B (quasi-Newton) | Non-rigid local deformation recovery |

`3DRegCalibrate` is a companion utility, not a registration stage. It evaluates
the shared Mplus metric under controlled rotation, translation, and scale
perturbations so you can choose balanced starting weights. See
[3DRegCalibrate_GUIDE.md](./3DRegCalibrate_GUIDE.md) for the full guide.

A typical workflow registers images in order of increasing flexibility:  
1. `3DRegSimilarity` for coarse alignment  
2. `3DRegAffine` (or `3DRegAffineMultiLevel`) for full affine correction, warm-started with `-W` from the similarity transform  
3. `3DRegBsplines` initialised from the affine transform for non-rigid refinement

> **Cross-transform warm-start:** The `-W` flag on `3DRegAffine` / `3DRegAffineMultiLevel` automatically converts any linear transform (e.g. `Similarity3DTransform` written by `3DRegSimilarity`) to an `AffineTransform` by extracting the matrix, offset, and centre via the common `MatrixOffsetTransformBase` interface.

---

## Common Options (registration executables)

### Image I/O

| Short | Long | Default | Description |
|-------|------|---------|-------------|
| `-f` | `--fixedimage` | **required** | Fixed image filename |
| `-m` | `--movingimage` | **required** | Moving image filename |
| `-o` | `--outputimage` | **required** | Output registered image filename |
| `-v` | `--vfout` | `N` | Deformation field output filename (`N` = skip) |
| `-T` | `--transformout` | `N` | Write output transform to file (`N` = skip) |
| `-W` | `--transformin` | `N` | Initialise from existing transform file (`N` = identity). Accepts any linear ITK transform (e.g. `Similarity3DTransform`, `AffineTransform`); auto-converts when the type differs from the target executable's native transform. |

### Metric Weights

| Short | Long | Default (Aff/Sim) | Default (Bsp) | Description |
|-------|------|-------------------|---------------|-------------|
| `-a` | `--alpha` | `1.0` | `1.0` | MI metric weight (α) |
| `-A` | `--alphaderivative` | `1.0` | `1.0` | MI derivative weight |
| `-l` | `--lambda` | `1.0` | `0` | NGF metric weight (λ) |
| `-L` | `--lambdaderivative` | `0` | `0` | NGF derivative weight |
| `-n` | `--nu` | `1.0` | `0` | MSE metric weight (ν) |
| `-N` | `--nuderivative` | `1.0` | `0` | MSE derivative weight |
| `-y` | `--yota` | `0` | `0` | NC metric weight (ζ) |
| `-Y` | `--yotaderivative` | `0` | `0` | NC derivative weight |
| | `--rho` | `0` | `0` | GD metric weight (ρ) — Gradient Difference |
| | `--rhoderivative` | `0` | `0` | GD derivative weight |
| | `--sigma` | `0` | `0` | NMI metric weight (σ) — Normalized Mutual Information |
| | `--sigmaderivative` | `0` | `0` | NMI derivative weight |

> **Note:** `3DRegBsplines` defaults to MI-only (`λ=ν=ζ=ρ=σ=0`). Set derivative weights > 0 to include a metric in the gradient.

### Metric Sampling

| Long | Default | Description |
|------|---------|-------------|
| `--mattespercentage` (`-p`) | `0.1` | Fraction of voxels for Mattes MI |
| `--mattesnumberofbins` (`-b`) | `64` | Histogram bins for Mattes MI |
| `--explicitPDFderivatives` | `false` | Use explicit PDF derivatives for MI |
| `--ngfpercentage` | `0.1` | Fraction of voxels for NGF |
| `--msepercentage` | `0.1` | Fraction of voxels for MSE |
| `--ncpercentage` | `0.1` | Fraction of voxels for NC |
| `--nmibins` | `64` | Number of histogram bins for NMI |

### Metric "h" Parameters and Weight Scalers

Two related parameter classes control how individual metrics behave:

- Histogram / noise parameters (the "h" parameters): affect histogram-based metrics or gradient noise tolerance.
  - **MI (Mattes):** `--mattesnumberofbins` / `BinNumbers` (default `64`) — joint-histogram bins for Mattes MI. Larger → finer but noisier estimates.
  - **NMI:** `--nmibins` / `NMIBinNumbers` (default `64`) — joint-histogram bins for Normalized MI.
  - **NGF:** `--etavaluefixed` / `fixed_eta` and `--etavaluemoving` / `moving_eta` (default `-1` = auto; effective typical ≈ `5.0`) — Haber/NGF noise parameters that regularise gradient magnitudes. Larger values tolerate more gradient noise.

- Weight scalers: user-facing weights that scale each metric's contribution in the composite cost and (optionally) its derivative.
  - **MI:** `--alpha` (`α`) and `--alphaderivative` (`α'`) — default `1.0`.
  - **NGF:** `--lambda` (`λ`) and `--lambdaderivative` (`λ'`) — default `1.0` (value) / `0` (derivative).
  - **MSE:** `--nu` (`ν`) and `--nuderivative` (`ν'`) — default `1.0`.
  - **NC:** `--yota` (`ζ`) and `--yotaderivative` (`ζ'`) — default `0.0`.
  - **GD:** `--rho` (`ρ`) and `--rhoderivative` (`ρ'`) — default `0.0`.
  - **NMI:** `--sigma` (`σ`) and `--sigmaderivative` (`σ'`) — default `0.0`.
  - **Label / Kappa:** `--labelkappa` / `LabelKappa` and `--labelkappaderiv` — default `0.0`.

Usage notes:
- Set a metric weight to `0.0` to disable it.
- Use derivative weights to include a metric only in the value or also in the gradient.
- Typical tuning: primary metric ≈ `1.0`, complementary metrics ≈ `0.3–0.7`. Prefer optional fixed bounded JSON balancing; legacy reference scaling remains experimental.

### NGF Settings

| Short | Long | Default | Description |
|-------|------|---------|-------------|
| `-r` | `--etavaluefixed` | `-1` | NGF noise estimate for fixed image (−1 = auto) |
| `-s` | `--etavaluemoving` | `-1` | NGF noise estimate for moving image (−1 = auto) |
| | `--NGFevaluator` | `0` | NGF kernel: 0=scalar, 1=cross, 2=scdelta, 3=delta, 4=delta2 |
| | `--ngfspacing` | `4,4,4` | NGF finite-difference spacing per axis in mm (comma-separated) |

### Derivative Merging Modes

| Long | Default | Description |
|------|---------|-------------|
| `--derivativemode` | `weighted_sum` | `weighted_sum`, `normalized_direction` (RSGD-only nonconservative direction), `legacy_reference_balance` (fixed per-level ratios). Numeric 0/1/2 aliases remain accepted. |
| `--mainmetric` | `0` | Main metric index for mode 2: `0`=MI, `1`=NGF, `2`=MSE, `3`=NC, `4`=Label, `5`=GD, `6`=NMI |

**`weighted_sum` (legacy 0):** Each metric gradient is multiplied by its user-supplied weight and summed directly. With matching value/derivative weights this composes the term derivatives consistently; inherited approximate derivatives remain approximate. See the final audit for line-search limitations.

**`normalized_direction` (legacy 1):** Each metric gradient is normalised to unit length before merging, so user weights control *direction ratios* only. The merged gradient is then rescaled to the weighted average of the original norms. This prevents any single metric from dominating by magnitude but breaks value/derivative consistency—use only with RSGD. **Blocked for `3DRegBsplines`.**

**`legacy_reference_balance` (legacy 2):** A designated "main" metric (set by `--mainmetric`) serves as the reference scale. At level initialization each other gradient is multiplied by `mainNorm / itsNorm`; these ratios remain fixed throughout that level. The same scale factors are cached and applied to `GetValue()`, preserving scalar composition when weights match. Ratios are unbounded and term approximations remain; prefer the optional bounded balancing profile.

### Iteration Snapshots

| Long | Default | Description |
|------|---------|-------------|
| `--snapshotdir` | `N` | Directory for iteration snapshots (`N` = off) |
| `--snapshotevery` | `1` | Save a snapshot every N iterations |
| `--snapshotstack` | `false` | `false`=mid-axial 2D PNG; `true`=full 3D `.nii.gz` |
| `--snapshotgrid` | `true` | When enabled, snapshots include a deformation-grid overlay panel. For B-splines, enabling this switches from the real knot mesh to a regular warped pixel grid. |
| `--snapshotgridspacing` | `20` | Grid line spacing in voxels for the deformation overlay (`--snapshotgridspacing 10` → denser lines). Only applies when overlay is a regular deformation grid. |
| `--snapshotlinewidth` | `0` | Overlay line width in pixels. `0` enables adaptive sizing for cleaner, less jagged grid/mesh lines. |

Snapshots (PNG mode) now use a 2×2 layout with the following order:

- (1,1) Fixed (target) image
- (1,2) Registered moving image (resampled with current transform)
- (2,1) Checkerboard (fixed | registered)
- (2,2) Registered moving image with overlay (visualises deformation)

**Overlay behaviour:**
- For **affine/similarity** transforms: bright green warped-grid overlay showing deformation field
- For **B-splines** with `--snapshotgrid=false` (default in the current implementation): renders the actual cubic B-spline control-point mesh (knot lattice) as green lines. The mesh extends beyond the image domain to show all physical control points; a **dim yellow border** marks the original fixed image extent. The first snapshot prints a diagnostic message showing the B-spline mesh bounding box and padding amounts.

All four panels are padded to contain the full B-spline mesh when visible, allowing inspection of out-of-domain control points.

### General

| Short | Long | Default | Description |
|-------|------|---------|-------------|
| | `--numberofthreads` | `2` | Number of CPU threads |
| | `--workingresolution` | `0,0,0` | Internal registration spacing in mm as `x,y,z`. When set to non-zero values, fixed/moving images and label maps are resampled to that working grid before optimisation; final output is still written on the original fixed-image grid. |
| `-t` | `--fixedimagethreshold` | `−99999999` | Only sample fixed voxels above this intensity |
| | `--dfltpixelvalue` | `0` | Fill value for out-of-bounds voxels |
| `-V` | `--verbose` | `false` | Print all parsed options at startup |
| | `--metricoverlap` | `true` | Compute and report image overlap |
| | `--overlappadding` | `20` (Aff/Sim), `3` (Bsp) | **For B-splines:** number of control points to place outside the image domain per side (--overlappadding). Default: `3`. **For other transforms:** voxel padding in metric overlap. Note: ITK's internal B-spline border handling (for basis evaluation) is separate and automatic. |
| | `--metricpadding` | `20` | Overlap padding in voxels for metric evaluation (--metricpadding). Padding around the computed overlap region where metrics are evaluated. |
| | `--version` | | Print version string (`v5.0`) and exit |

### Modality Presets

| Long | Default | Description |
|------|---------|-------------|
| `--modality` | `custom` | Preset: `multimodal` (MI α=1 + NGF λ=0.5), `singlemodal` (MSE ν=1 + NC ζ=0.5), `custom` (manual). GD (ρ) and NMI (σ) default to 0 in all presets. |

When `--modality` is set to `multimodal` or `singlemodal`, sensible default weights are applied automatically. Any weight explicitly supplied on the command line overrides the preset value.

---

## Label Map / ROI Options (registration executables)

| Long | Default | Description |
|------|---------|-------------|
| `--fixedlabelmap` | `N` | Fixed-image label map (signed-short NIfTI; `N` = disabled) |
| `--movinglabelmap` | `N` | Moving-image label map (signed-short NIfTI; `N` = disabled) |
| `--labelkappa` | `0.0` | Global weight for the label signed-distance metric value (0 = off) |
| `--labelkappaderiv` | `0.0` | Global weight for the label signed-distance derivative (0 = off) |
| `--labelkappavec` | `""` | Per-label metric weights: `"L1:w1,L2:w2,..."` |
| `--labelkappaderivvec` | `""` | Per-label derivative weights: `"L1:w1,L2:w2,..."` |
| `--labelsamples` | `0.1` | Label metric voxel samples per label. **Accepts both forms**: a fraction in `(0, 1]` (e.g. `0.1` = 10% of voxels) **or** an absolute count `> 1` (e.g. `20000` = 20 000 samples). Larger images should prefer an absolute count to keep evaluation cost bounded. |
| `--labeldistmax` | `20.0` | Clamp signed distances to ±this value (mm) before label loss evaluation |
| `--labelnarrowband` | `false` | Restrict label loss to voxels close to either label boundary |
| `--labelbandwidth` | `5.0` | Narrow-band half-width (mm) used when `--labelnarrowband=true` |
| `--labelhuber` | `false` | Use robust Huber loss on normalized label residuals |
| `--labelhuberdelta` | `0.25` | Huber transition threshold in normalized residual units |
| `--labelreport` | `1` | Print per-label Dice coefficients every N iterations (0 = off) |

When both label maps are provided and all kappa weights are `0.0` (the default), the label term acts as a **monitoring-only** observer — it prints Dice coefficients at each iteration without affecting the optimisation.

The label residual is now normalized and bounded before loss evaluation: both fixed and moving signed distances are clamped to `[-labeldistmax, +labeldistmax]`, then their difference is divided by `labeldistmax`. This keeps the raw label metric numerically stable (avoids exploding values when labels are far apart) and makes `--labelkappa` easier to tune across datasets.

Performance note: if `--labelkappaderiv 0`, moving distance-map gradients are skipped, which significantly reduces label-metric initialization cost.

---

## Executable-Specific Options

### 1. `3DRegSimilarity` — Similarity (7-DOF) Registration

Uses `Similarity3DTransform` (3 rotations, 3 translations, 1 uniform scale) with the `RegularStepGradientDescentOptimizer`.

| Short | Long | Default | Description |
|-------|------|---------|-------------|
| `-I` | `--maxnumberofiterations` | `1000` | Maximum optimiser iterations |
| `-S` | `--minimumsteplength` | `0.1` | Optimiser minimum step length |
| `-X` | `--maximumsteplength` | `1.0` | Optimiser maximum step length |
| `-R` | `--relaxationfactor` | `0.5` | Step-length relaxation factor |
| `-G` | `--gradientmagnitudetolerance` | `1e-4` | Gradient magnitude stopping criterion |

**Example — MI + NGF similarity registration:**
```bash
3DRegSimilarity \
  -f fixed.nii.gz -m moving.nii.gz -o registered.nii.gz \
  -v deformation.nii.gz --numberofthreads 4 \
  -a 1.0 -A 1.0 -l 1.0 -L 1.0 \
  -I 500 -S 0.01 -X 1.0 --derivativemode 0
```

**Example — GD-only similarity registration (singlemodal structural):**
```bash
3DRegSimilarity \
  -f fixed.nii.gz -m moving.nii.gz -o registered.nii.gz \
  --numberofthreads 4 \
  --rho 1.0 --rhoderivative 1.0 \
  -I 500 -S 0.01 -X 1.0
```

**Example — NMI + MI multimodal similarity registration:**
```bash
3DRegSimilarity \
  -f fixed.nii.gz -m moving.nii.gz -o registered.nii.gz \
  --numberofthreads 4 \
  -a 1.0 -A 1.0 --sigma 0.5 --sigmaderivative 0.5 --nmibins 64 \
  -I 500 -S 0.01 -X 1.0
```

---

### 2. `3DRegAffine` — Affine (12-DOF) Registration

Uses `AffineTransform` (9 matrix elements + 3 translations) with the `RegularStepGradientDescentOptimizer`. Supports selecting a transform sub-type to freeze certain degrees of freedom.

| Short | Long | Default | Description |
|-------|------|---------|-------------|
| | `--subtype` | `affine` | Transform sub-type: `translation`, `rotation`, `scaling`, `affine` |
| `-I` | `--maxnumberofiterations` | `1000` | Maximum optimiser iterations |
| `-S` | `--minimumsteplength` | `0.1` | Optimiser minimum step length |
| `-X` | `--maximumsteplength` | `1.0` | Optimiser maximum step length |
| `-R` | `--relaxationfactor` | `0.5` | Step-length relaxation factor |
| `-G` | `--gradientmagnitudetolerance` | `1e-4` | Gradient magnitude stopping criterion |

**Example — full affine MI + MSE registration:**
```bash
3DRegAffine \
  -f fixed.nii.gz -m moving.nii.gz -o registered.nii.gz \
  -T affine_transform.txt --numberofthreads 4 \
  -a 1.0 -A 1.0 -n 1.0 -N 1.0 \
  -I 500 -S 0.01 -X 1.0 --subtype affine
```

**Example — affine MI + NMI multimodal registration:**
```bash
3DRegAffine \
  -f fixed.nii.gz -m moving.nii.gz -o registered.nii.gz \
  -T affine_transform.txt --numberofthreads 4 \
  -a 0.5 -A 0.5 --sigma 1.0 --sigmaderivative 1.0 --nmibins 128 \
  -I 500 -S 0.01 -X 1.0 --subtype affine
```

**Example — affine warm-started from a similarity transform:**
```bash
# Step 1: Run similarity registration
3DRegSimilarity \
  -f fixed.nii.gz -m moving.nii.gz -o sim_registered.nii.gz \
  -T similarity_transform.tfm -I 500

# Step 2: Refine with full affine, initialised from the similarity result
3DRegAffine \
  -f fixed.nii.gz -m moving.nii.gz -o affine_registered.nii.gz \
  -W similarity_transform.tfm -T affine_transform.tfm \
  --numberofthreads 4 -I 500 -S 0.001 -X 1.0
```

---

### 3. `3DRegAffineMultiLevel` — Multi-resolution Affine Registration

Uses `AffineTransform` with the `RegularStepGradientDescentOptimizer` inside a multi-resolution image pyramid. At each pyramid level the images are progressively refined; the optimiser step length is adapted automatically between levels for better convergence.

| Short | Long | Default | Description |
|-------|------|---------|-------------|
| `-U` | `--numberoflevels` | `2` | Number of multi-resolution pyramid levels |
| `-I` | `--maxnumberofiterations` | `1000` | Maximum optimiser iterations (per level) |
| `-S` | `--minimumsteplength` | `0.1` | Optimiser minimum step length |
| `-X` | `--maximumsteplength` | `1.0` | Optimiser maximum step length |
| `-R` | `--relaxationfactor` | `0.5` | Step-length relaxation factor |
| `-G` | `--gradientmagnitudetolerance` | `1e-4` | Gradient magnitude stopping criterion |

**Example — multi-resolution affine MI registration:**
```bash
3DRegAffineMultiLevel \
  -f fixed.nii.gz -m moving.nii.gz -o registered.nii.gz \
  -T affine_transform.txt --numberofthreads 4 \
  -a 1.0 -A 1.0 \
  -U 3 -I 500 -S 0.01 -X 1.0
```

---

### 4. `3DRegBsplines` — Non-rigid B-spline Registration

Uses a cubic `BSplineTransform` with the `LBFGSBOptimizer` (quasi-Newton). The number of DOF depends on the control-point grid resolution.

> **Important:** Derivative mode 1 (normalised) is **not compatible** with the LBFGS-B optimiser and will be rejected with an error. Use mode 0 or mode 2.

> **B-spline mesh visualization:** When snapshots are enabled (`--snapshotdir`), the overlay panel displays the actual cubic B-spline control-point mesh. The mesh is positioned correctly relative to the anatomy regardless of image direction (e.g. negative direction diagonals in LPS-oriented images are handled automatically). The mesh extends beyond the image domain by `--overlappadding` control points per side; a dim yellow border in the snapshot shows where the original image domain ends. All snapshot panels pad equally to contain the full mesh for inspection.

| Short | Long | Default | Description |
|-------|------|---------|-------------|
| `-g` | `--gridresolution` | `50` | B-spline control-point grid spacing (mm) |
| `-B` | `--bsplinecaching` | `true` | Cache B-spline basis weights for speed |
| | `--meshmarginsize` | `0.0` | Extra margin (mm) added around the image domain for the mesh |
| | `--overlappadding` | `3` | B-spline control points per side outside image domain (--overlappadding). ITK's internal padding for basis evaluation is automatic and separate. |
| | `--metricpadding` | `20` | Overlap padding in voxels for metric evaluation (--metricpadding). |
| `-G` | `--gridposition` | `N` | Read control-point grid positions from file (`N` = auto) |
| `-I` | `--maxnumberofiterations` | `1000` | Maximum optimiser iterations |
| `-F` | `--costfunctionconvergencefactor` | `1e12` | LBFGSB convergence factor (lower = more precise) |
| `-P` | `--projectedgradienttolerance` | `1e-5` | LBFGSB projected-gradient stopping criterion |
| `-E` | `--numberofevaluations` | `500` | Maximum function evaluations |
| `-C` | `--numberofcorrections` | `5` | LBFGSB memory size (L-BFGS correction pairs) |
| | `--bound` | `0` | Bound type per parameter: 0=none, 1=lower, 2=both, 3=upper |
| | `--lbound` | `0` | Lower bound value |
| | `--ubound` | `0` | Upper bound value |

**Default metric weights:** `--lambda 0`, `--nu 0`, `--nuderivative 0`, `--yota 0` (pure MI by default).

**Example — B-spline MI-only registration:**
```bash
3DRegBsplines \
  -f fixed.nii.gz -m moving.nii.gz -o registered.nii.gz \
  -v deformation.nii.gz --gridresolution 50 --numberofthreads 4 \
  -a 1.0 -A 1.0 -p 0.1 -b 64 \
  -F 1e7 -E 500 -C 5
```

**Example — B-spline MI + NGF using main-metric adaptive scaling:**
```bash
3DRegBsplines \
  -f fixed.nii.gz -m moving.nii.gz -o registered.nii.gz \
  --gridresolution 40 --numberofthreads 4 \
  -a 1.0 -A 1.0 -l 1.0 -L 1.0 \
  --derivativemode 2 --mainmetric 0 \
  -F 1e7 -E 500 -C 5
```

**Example — B-spline with GD for singlemodal structural alignment:**
```bash
3DRegBsplines \
  -f fixed.nii.gz -m moving.nii.gz -o registered.nii.gz \
  --gridresolution 40 --numberofthreads 4 \
  --rho 1.0 --rhoderivative 1.0 \
  --derivativemode 2 --mainmetric 5 \
  -F 1e7 -E 500 -C 5
```

**Example — B-spline with label map guidance:**
```bash
3DRegBsplines \
  -f fixed.nii.gz -m moving.nii.gz -o registered.nii.gz \
  --gridresolution 40 --numberofthreads 4 \
  -a 1.0 -A 1.0 \
  --fixedlabelmap fixedLabels.nii.gz --movinglabelmap movingLabels.nii.gz \
  --labelkappa 0.1 --labelkappaderiv 0.1 \
  --labelkappavec "1:1.0,2:0.5,3:0.5" \
  --labelkappaderivvec "1:1.0,2:0.5,3:0.5" \
  --labelsamples 0.1 --labelreport 10
```

**Example — robust, bounded label guidance (recommended when label term dominates):**
```bash
3DRegBsplines \
  -f fixed.nii.gz -m moving.nii.gz -o registered.nii.gz \
  --gridresolution 40 --numberofthreads 4 \
  -a 1.0 -A 1.0 \
  --fixedlabelmap fixedLabels.nii.gz --movinglabelmap movingLabels.nii.gz \
  --labelkappa 0.2 --labelkappaderiv 0.2 \
  --labeldistmax 20 --labelnarrowband true --labelbandwidth 5 \
  --labelhuber true --labelhuberdelta 0.25 \
  --labelsamples 0.1 --labelreport 10
```

---

### 5. `3DRegCalibrate` - Metric Calibration Utility

`3DRegCalibrate` uses the same `itkMplus` metric as the registration programs,
but it does not optimize a transform or write a registered image. It sweeps an
identity-centered `Similarity3DTransform` across rotation, translation, and
isotropic scale perturbations, then reports unit-weight metric value scales,
absolute-value ranges, per-metric derivative norms, and relative value and
derivative weights.

Use it before a registration run when you want data-specific starting weights
for `--alpha`, `--lambda`, `--nu`, `--rho`, `--yota`, `--sigma`, and their
corresponding derivative flags.

| Short | Long | Default | Description |
|-------|------|---------|-------------|
| `-f` | `--fixedimage` | required | Fixed image filename |
| `-m` | `--movingimage` | required | Moving image filename |
| | `--metrics` | empty | Selector mask `MI,NGF,MSE,GD,NC,NMI[,Label]`; non-zero means calibrate |
| | `--metric-derivatives` | empty | Optional derivative selector mask |
| | `--metric-sampling` | empty | Sampling fractions `MI,NGF,MSE,GD,NC,NMI[,Label]` |
| | `--sampling-seed` | `42` | Deterministic metric sampling seed |
| | `--output-csv` | empty | Optional CSV with one row per sweep sample |
| | `--rot-max` | `20.0` | Rotation sweep limit in degrees |
| | `--rot-steps` | `9` | Rotation samples per axis |
| | `--trans-max` | `10.0` | Translation sweep limit in mm |
| | `--trans-steps` | `9` | Translation samples per axis |
| | `--scale-max` | `0.1` | Isotropic scale deviation around `1.0` |
| | `--scale-steps` | `5` | Scale samples; set `0` to skip |
| | `--compute-derivative` | `false` | Also evaluate derivative norms; pass `true` explicitly |
| | `--workingresolution` | `0,0,0` | Optional internal spacing in mm |
| | `--metric-overlap` | `true` | Restrict metrics to fixed/moving overlap |
| | `--ngfprecompute` | `false` | Registration-compatible NGF precompute option |
| | `--labelhuber` / `--labelhuberdelta` | `false` / `0.25` | Registration-compatible robust label loss options |
| | `--labelnarrowband` / `--labelbandwidth` | `false` / `5.0` | Registration-compatible label boundary-band options |

**Example - calibrate MI + NGF:**
```bash
3DRegCalibrate \
  -f fixed.nii.gz \
  -m moving.nii.gz \
  --metrics "1,1,0,0,0,0" \
  --output-csv calibrate_mi_ngf.csv
```

**Example - derivative-aware calibration:**
```bash
3DRegCalibrate \
  -f fixed.nii.gz \
  -m moving.nii.gz \
  --metrics "1,1,0,0,0,0" \
  --compute-derivative true \
  --output-csv calibrate_derivatives.csv
```

In this tool, `--metrics` is a selector, not a final weight array. The summary's
`RelValueW` and `RelDerivW` columns are the weights to bring back to the
registration command. Treat them as starting points and validate the final
registration visually and, when labels are available, with label/Dice reports.

Run any executable with `--help` to see the full option list at the command line.

---

## Docker

```bash
docker build -t regsuite .
docker run --rm -v /path/to/data:/data regsuite \
  3DRegBsplines -f /data/fixed.nii.gz -m /data/moving.nii.gz -o /data/out.nii.gz
```

## Singularity

```bash
sudo singularity build regsuite.sif singularity.def
singularity run regsuite.sif \
  3DRegBsplines -f fixed.nii.gz -m moving.nii.gz -o out.nii.gz
```

---

## Notes

- All images should be 3D NIfTI format (`.nii` or `.nii.gz`).
- Label maps must use a **signed short** (`int16`) pixel type. Non-zero integers identify distinct structures; background must be `0`.
- Setting `--labelkappa 0.0` and `--labelkappaderiv 0.0` (the defaults) enables Dice monitoring only, without altering the cost function.
- **GD (Gradient Difference):** The `--rho` metric is based on Sobel-gradient magnitude differences. It is sensitive to image edges and works well for singlemodal structural alignment. GD does not use random voxel subsampling.
- **NMI (Normalized Mutual Information):** The `--sigma` metric uses a joint histogram (bins controlled by `--nmibins`, default 64). It is histogram-based, robust across modalities, and does not use random voxel subsampling. Prefer NMI over standard MI when the intensity relationship is non-linear or when normalised overlap robustness is important.
- The `-P` short flag maps to `--dfltpixelvalue` in Similarity/Affine but to `--projectedgradienttolerance` in B-splines (a B-spline-specific optimiser parameter).
- **v5.0 breaking change:** The legacy `-Z` / `--normalizederivatives` flag has been removed. Use `--derivativemode 1` instead.
- **Cross-transform `-W` support:** `3DRegAffine` and `3DRegAffineMultiLevel` can now warm-start from any linear ITK transform file (e.g. a `Similarity3DTransform` `.tfm` written by `3DRegSimilarity`). The transform is automatically converted to `AffineTransform` at load time. Previously, passing a non-`AffineTransform` file would crash with a segfault.
- **B-spline padding and direction matrices:** ITK's B-spline transform requires control points both inside and outside the image domain for proper basis function evaluation at boundaries. The `--overlappadding` parameter controls how many *physical* control points are placed outside the domain per side. The B-spline domain origin is computed to account for the image direction matrix (which can have negative diagonals, e.g., LPS orientation). ITK internally manages additional border coefficients for numerical stability, separate from `--overlappadding`. When `--snapshotgrid=true`, the actual mesh positions are visualised to allow verification of correct placement.
- **Metric padding (`--metricpadding`):** Separate from B-spline domain padding. Controls voxel padding around the fixed-moving image overlap region where metrics are evaluated. Default is 20 voxels.

## Contributors

See [contributors.txt](contributors.txt).

## Citation

If you use this software in your research, please cite:

```
Montin, E., Belfatto, A., Bologna, M. et al.
A multi-metric registration strategy for the alignment of longitudinal brain images in pediatric oncology.
Med Biol Eng Comput 58, 107–126 (2020).
https://doi.org/10.1007/s11517-019-02109-4
```
Software DOI:

https://doi.org/10.5281/zenodo.19003914


### Optional spatial B-spline regularization

The shared v2 core, `mplus register -c`, native Python and Pyable support fixed-space
scalar/tissue priors for bending and finite-strain rigidity. Both strengths default
to zero. Historical grids remain the default; opt into exact physical knot spacing
with `grid.geometry: "exact_spacing"`. See
[physical units, composition limits, configuration and validation](docs/spatial_regularization.md)
and the [example configuration](examples/config/tissue_regularization.json).


### Direct and inverse transforms

Optional `registration.bidirectional` returns an independently optimized backward
map; `registration.compute_inverse` separately requests numerical/analytic
inversion. Native/Python composition, displacement export, Jacobian determinant
maps and physical round-trip errors share the C++ implementation. Existing calls
remain unidirectional. See [milestone 10 interfaces and limits](docs/milestone10.md).

On `v2.1-dev`, optional [CUDA MI/NMI](docs/cuda_mattes.md) reuses the
[resident B-spline pipeline](docs/cuda_bspline.md). CPU defaults and frozen v2.0
remain preserved; this development branch is unpublished.

Final v2.1 [metric/optimizer audit and compatibility matrix](docs/metric_optimizer_interoperability.md) documents named modes, fixed bounded balancing, optional NC/label spatial derivatives, diagnostics and owner validation. Matching weights are required for consistent composition; inherited approximate term derivatives remain approximate.
