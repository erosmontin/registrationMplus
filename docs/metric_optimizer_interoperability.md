# Final metric and optimizer interoperability audit (RC-O)

For the later `MultipleValuedNonLinearOptimizer` question, ITK 5 migration
boundaries and anatomical provider review, see the
[anatomical registration plan](anatomical_registration_and_itk5_plan.md).
Multiple scalar metric terms do not require a vector-valued optimizer interface.

The v2.1 defaults remain unchanged: linear RSGD, nonrigid LBFGSB,
`weighted_sum`, independent historical derivative weights, no balancing, and
legacy NC/label spatial derivatives. v2.0 is preserved. This owner-authorized
iteration extends selection and diagnostics; it does not silently retune saved
registrations or relax anatomical guards.

## What failed and what the checks establish

The [corrective review](v21_corrective_iteration.md) records the confirmed GD
orientation defect, its inherited O(parameters × image voxels) central differences,
and the ignored explicit physical overlap inset behind Huber/Charbonnier/MIND
boundary jumps. Those fixes and ROI checkpoint tests are retained. The seven-case
`v21-corrective-rc-02` handoff still awaits owner execution; it has not been repeated.
There is no evidence that increasing optimizer iterations or changing all defaults
would resolve these defects. GD's saved 42.3% folding is unacceptable, not a passing
quality result. Correct orientation does not guarantee topology or recovery.

`metric_objective_audit` uses the existing 16³ analytic phantom, physical spacing
2 mm, a nonzero cubic field (0.137 mm plus sinusoidal coefficients), fixed sample
sites, and three directional steps. GD uses three translation parameters to avoid
its prohibitive 1536-parameter image differences. These are **local** checks away
from interpolation knots/support changes, not proofs of global smoothness.

| Metric | Absolute directional FD error at h=1e-5 | Interpretation |
|---|---:|---|
| MI / NMI (legacy estimator) | 0.00303 / 0.000764 | Inherited histogram central-difference approximation; not exact gradients |
| NGF (dynamic) | 2.62e-5 | Float/resampling sensitivity; h=1e-3 error 2.22e-7; precomputed mode remains approximate |
| MSE | 1.92e-9 | Actual trilinear spatial derivative |
| NC, legacy | 8.10e-5 | Native smoothed gradient differs from derivative of interpolated value |
| NC, consistent option | 1.80e-10 | Same scalar objective; derivative of actual interpolation |
| Label distance, legacy | 2.21e-6 | Interpolated central gradient of distance image |
| Label distance, consistent option | 1.75e-15 | Same scalar objective; derivative of actual distance interpolation |
| Huber / Charbonnier | 6.90e-11 / 9.28e-11 | Matching loss derivative, fixed sampling mass and physical coordinates |
| LNCC / MIND | 1.48e-11 / 4.94e-14 | Full-patch / descriptor chain derivatives |
| Landmark | 2.10e-13 | Mean physical squared correspondence distance |
| GD | 0.0421 | Float-image parameter differences; at h=1e-3 error 0.00327 on a gradient ~230 |

CPU/CUDA agreement for an approximate estimator establishes parity, not exact
mathematical correctness. Existing maintained V4 MI remains a separate explicit
estimator; the new audit does not replace it or claim all estimators are equivalent.

The audit reviewed minimization signs, normalization denominators, physical image
directions/spacings, total upstream composition, interpolation and support. New
physical image losses use fixed retained sample/weight mass, explicit outside costs
and exact trilinear derivatives; binary moving masks and changing support can still
produce discontinuities. Huber delta/Charbonnier epsilon have intensity units;
landmark coordinates/distances and label distance maps use mm. NC is negative global
correlation (uncentered by default); LNCC is centered squared local correlation.
Their objectives are intentionally different. NGF automatic eta is fixed per level;
precomputed gradients are a documented approximation, not identical dynamic NGF.

Use `metric.spatial_derivatives: "consistent"` to request actual interpolation
spatial derivatives for NC and label distance. Defaults stay `"legacy"`. NC's
consistent path also honors the supplied moving mask. On unchanged valid support,
the two profiles have identical scalar values (asserted in the native test). Constant
half-voxel edge extension matches the native interpolator; the physical derivative
projects out clamped index directions. This does not differentiate support changes.

Hard Dice is reported by labels/QC, and ROI acceptance has ASSD, HD95, volume,
shape, strain and Jacobian criteria. These are evaluation/safeguard measures.
The current source also implements a separate CPU differentiable `metric.dice`
using smoothed label indicators; see [soft Dice guidance](soft_dice_and_folding.md).
This supersedes the earlier audit statement that soft Dice was absent. The robust
signed-distance label objective remains a separate supported metric.

## Composition and balancing

Canonical names replace numeric output. Old JSON integers, old C++ setters and
legacy CLI numeric strings remain accepted.

| Name (legacy ID) | Meaning | Compatibility |
|---|---|---|
| `weighted_sum` (0) | Sum scalar values and parameter derivatives | All supported metrics/channels/priors; exact composition only with matching weights and exact term derivatives |
| `normalized_direction` (1) | Normalize component directions with state-dependent coefficients | Experimental independent RSGD only; not a scalar objective gradient; no physical new terms/priors or joint symmetry |
| `legacy_reference_balance` (2) | Historical reference-norm ratios, frozen at level initialization | Legacy metric terms, matching value/derivative weights recommended; unbounded ratios remain experimental |

Independent value/derivative overrides are preserved explicit approximate behavior.
`weight_mode: "consistent"` requires `weighted_sum` and rejects unequal weights. Legacy reference mode retains the independent compatibility profile even when its user weights match. The normalized GD direction
now preserves its negative minimization sign; positive-weight behavior is retained.

Optional `metric.balancing` requires `weighted_sum` and matching weights in every
contributing channel. At each resolution, evaluate the saved initial transformation,
compute weighted component gradient norms, select their upper median and clamp
median/norm to `[minimum_factor, maximum_factor]`. Norms at/below `norm_floor` retain
factor 1; nonfinite norms fail explicitly. Apply each factor to **both** its value
and derivative. Factors stay fixed for separate calls, trial steps, rejected steps
and final evaluation; reinitialization restores original weights before recalibration.
Value-only first calls cannot calibrate at a trial transformation.

Primary metrics are individual components. Each additional channel is a group,
including its scalar channel weight; optional channel-local balancing is hierarchical.
Spatial priors retain their user strength and are not automatically balanced. Norms
are in metric parameter coordinates, before optimizer scales and before the SVF
velocity pullback. For SVF the anchor is the actual integrated initial displacement.
This is a reproducible heuristic, not invariant material-property normalization.

```json
{
  "mi": {"weight": 0},
  "mse": {"weight": 0.2, "sampling": 1},
  "huber": {"weight": 0.4, "sampling": 0.125},
  "mind": {"weight": 0.4, "sampling": 0.125},
  "overlap_padding_mm": 2,
  "derivative_mode": "weighted_sum",
  "weight_mode": "consistent",
  "balancing": {"enabled": true, "minimum_factor": 0.2,
                "maximum_factor": 5, "norm_floor": 1e-10},
  "diagnostics": true
}
```

Optional diagnostics report per-term values, raw/effective gradient norms, effective
value/derivative weights and pairwise effective-gradient cosine similarities.
Zero/nonfinite norm cosines are explicitly undefined (`null`), never invented as
agreement. Channel prefixes identify contributions. Diagnostics store O(terms ×
parameters) vectors and compute O(terms² × parameters) cosines; leave them off when
unneeded. No dense image-by-parameter Jacobian is transferred. Reports refer to the
last derivative evaluation; value-only trials do not create gradient diagnostics.
Native finite-difference tests cover split/joint calls, rejected trials, clipping,
zero norms, priors, repeat initialization and diagnostics on/off invariance.

## Native optimizers and sampling

ITK5 `MultiGradientOptimizerv4` combines separately modified optimizer updates and
requires shared v4 parameter objects/metrics. It does not define this framework's
combined scalar objective for line searches and is not a suitable drop-in. Mplus
therefore dispatches maintained ITK algorithms instead of implementing new search
or update methods.

The table below records the original RC-O dispatch scope. The current source
adds eight more **linear** optimizer families, with runtime acceptance pending;
see [the optimizer expansion](optimizer_and_sequence_expansion.md) and the
[current consolidated status](status_2026-12-28.md). The original three-choice
linear row is not the complete current catalog.

| Transformation | Choices | Bounds / notes |
|---|---|---|
| Rigid, similarity, affine | `rsgd` (default), `lbfgs`, `conjugate_gradient` | CG requires physical-shift scales; LBFGS/CG iteration setting caps native function evaluations |
| B-spline, SVF | `lbfgsb` (default), `lbfgs`, `rsgd` | Parameter bounds require LBFGSB; LBFGS uses evaluation cap; RSGD uses min(iterations,evaluations) |
| Joint symmetric B-spline/SVF | Same nonrigid choices | Both directions must use matching optimizer/settings; normalized directions rejected |

Random, stratified and gradient samplers all freeze seeded sites within a level.
No per-evaluation resampling or objective change is introduced. Fixed balancing
works with the scalar-objective choices; it cannot make approximate term gradients
exact. Native optimizer compatibility errors are explicit rather than silently
falling back. Native LBFGS gets one initial joint preflight: an **exactly zero**
configured derivative returns initialization instead of VNL's zero-direction line
search error. No tolerance is loosened or custom step taken; this adds one evaluation
when nonzero. A cap is not convergence; VNL failure/precision codes are rejected by
calibration, while budget termination remains visible separately.

The seven short native identity cases establish dispatch/termination, not recovery.
The affected owner protocol measures convergence, mapping error, Jacobians, full
wall time and peak memory on the same known-warp evaluation region.

## Interfaces, calibration and owner validation

C++ uses `DerivativeComposition` and `MetricBalancing`; JSON accepts the names above.
CLI uses the same JSON and reports composition. Legacy CLIs accept named or numeric
`--derivativemode`. Nanobind and Pyable use unchanged JSON pass-through APIs;
`mplus.DerivativeComposition` is a JSON-compatible Python string enum.

```python
import mplus
from pyable import Imaginable
config = {"backend": "cpu", "stages": [{"transform": "bspline",
          "metric": {"mi": {"weight": 0}, "mse": {"weight": 1},
                     "derivative_mode": mplus.DerivativeComposition.WEIGHTED_SUM,
                     "weight_mode": "consistent", "balancing": {"enabled": True}},
          "optimizer": {"type": "lbfgs", "iterations": 10, "evaluations": 30}}]}
# fixed and moving are corresponding Imaginable objects.
# forward, inverse, result = moving.registerTo(fixed, backend="mplus",
#                                            config=config, return_result=True)
```

Optional calibration flags `consider_optimizers` and `consider_balancing` enable
finite requested/alternate-optimizer/fixed-balance profiles within the existing
maximum-three-candidate, time and memory budgets. They do not create a Cartesian
search. Unsupported profiles are reported/skipped. Automatic GPU probing is omitted
when these profiles consume the finite slots; backend selection remains conservative.
Anatomical rejection precedes ranking. Defaults leave both flags off.

The affected-only frozen handoff is prepared by:

```sh
PYTHONPATH=$PWD/build-v21-gpu/python python examples/validation/v21_framework_handoff.py prepare --interop --cuda \
  --output /data/PROJECTS/mplus-regression/runs/handoffs/v21-metric-optimizer-01 \
  --package build-v21-gpu/python/mplus --cli build-v21-gpu/bin/mplus \
  --job-seconds 120 \
  --reference /data/PROJECTS/mplus-regression/runs/handoffs/v21-framework-rc-01
```

Preparation does not register. The owner runs the generated `run.sh` once and resumes
with the same command. Fourteen finite profiles cover affected composition/optimizer
choices, optional NC/label derivatives, joint/SVF, channels and bounded calibration.
Cached original results remain immutable references; changed objectives/settings are
included explicitly, not described as identical baselines. Full builds, packaging,
patient accuracy and final release approval remain owner gates. CUDA NGF, inherited
approximate derivatives, sampled rather than global topology checks, and expensive
GD remain limitations. No release is merged, tagged or published by this iteration.

Short actual-device composition evidence: CPU/hybrid value error 3.55e-15,
maximum derivative error 1.20e-14; balanced CPU/hybrid directional FD errors
1.87e-9 / 1.73e-9 with bending/rigidity and independent channel geometry.
Tracked CUDA buffers total 1,962,520 bytes (1.87 MiB), not total process peak VRAM.
This unit check makes no registration speedup claim. JSON/Nanobind/Pyable balanced
LBFGS, native failure classification and finite planner profiles passed three short
interface tests (0.040 s). See the machine-readable evidence record.

Balanced actual integrated symmetric SVF (all physical terms, MSE, spatial priors,
upstream rotation and inverse consistency) passed directional errors
3.16e-10 / 3.39e-12 / 3.29e-12 and one/two-thread invariance. This short derivative
unit took 0.79 s and 27,752 KiB peak RSS; the composition/retry unit took 1.13 s
and 32,008 KiB. These are correctness-test resources, not registration benchmarks.
