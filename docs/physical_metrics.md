# Additional physical-space metrics

The shared registration adapter supports `metric.huber`, `charbonnier`, `lncc`,
`mind`, `landmark`, `ants_nc` and `joint_histogram_mi`. Defaults are disabled.
Disable default MI explicitly when requesting one alone, for example:

```json
{"metric":{"mi":{"weight":0},"lncc":{"weight":1,"sampling":0.125,
 "radius_mm":2,"step_mm":2,"epsilon":0.000001}}}
```

All are minimization costs, summed with existing metrics and physical regularization.
`derivative` defaults to `weight`; independent derivative weights remain explicit
approximate modes. `weight_mode:"consistent"` requires equality. New terms require
`derivative_mode:0`. The shared C++ adapter supplies CLI/JSON/Nanobind/Pyable
configuration. Existing physical terms support SVF integration pullbacks. These
metrics run on CPU inside CUDA/hybrid objectives; execution reports say so. No GPU
acceleration is claimed.

The two ITKv4 entries use ITK's maintained metric classes directly in the CPU
composite: `ants_nc` is `ANTSNeighborhoodCorrelationImageToImageMetricv4`, with
`radius_voxels` default2, and `joint_histogram_mi` is
`JointHistogramMutualInformationImageToImageMetricv4`, with `histogram_bins`
default20 (ITK permits a minimum of5). Both use deterministic fixed-grid sampled
points and the active fixed/moving spatial masks. In JSON configuration their
`sampling` default is0.2; set it explicitly when comparing runs. These settings
are returned in saved configs and can be combined with other terms. ITK returns
minimization costs for both metrics. Their ITKv4 descent-direction derivatives
are negated by the adapter to match Mplus's mathematical-gradient convention.
ITK's ANTS neighborhood derivative is an approximation to the scalar objective
derivative: the small B-spline phantom's directional finite-difference discrepancy
was about0.008. Joint-histogram MI also showed a local value/derivative mismatch
(about0.27 on that fixture, with nearly flat sampled values). Both are therefore
restricted to RSGD; LBFGS/LBFGSB and other line-search optimizers reject them.
SVF stages are also rejected. These ITK terms currently do not support spatial
weight images or residual chained upstream transforms; attempting either fails
clearly instead of silently changing their objective. Use them experimentally
and inspect the registration result. The ANTS term is separate from custom LNCC,
which uses physical-mm patch spacing and full patch-point derivatives.

Example metric section (set the stage optimizer to `rsgd` when either ITK term
is active):

```json
{
  "mi": {"weight": 0},
  "ants_nc": {"weight": 0.5, "sampling": 0.2, "radius_voxels": 2},
  "joint_histogram_mi": {"weight": 0.5, "sampling": 0.2, "histogram_bins": 20}
}
```

For residuals `r=I_m(T(x))-I_f(x)`, Huber uses `r²/2` within `delta` and
`delta*(abs(r)-delta/2)` outside. Charbonnier uses `sqrt(r²+delta²)-delta`.
`delta` has intensity units. Intensities are not normalized implicitly; choose
normalization or scales explicitly and keep them fixed in comparisons.

LNCC uses physical world-axis patch offsets, from `-floor(radius_mm/step_mm)`
to its positive counterpart, spaced by `step_mm` in mm. The cost is
`1-covariance²/((variance_fixed+epsilon)*(variance_moving+epsilon))` with population
moments. Fixed constant patches and incomplete fixed patches are excluded once at
initialization. **Every warped patch point** contributes through its own sparse
transform Jacobian. The maintained [ITK ANTS neighborhood metric](https://docs.itk.org/projects/doxygen/en/stable/classitk_1_1ANTSNeighborhoodCorrelationImageToImageMetricv4.html)
is available separately as `ants_nc`; its native ITK neighborhood definition and
derivative are preserved. It is not substituted for the custom LNCC objective.

MIND is a six-neighbor physical-offset descriptor based on
[Heinrich et al., 2012](https://pubmed.ncbi.nlm.nih.gov/22722056/), not MIND-SSC.
For each native image, mean patch SSD is computed to neighbors at ±`descriptor_mm`
along the common world axes. Components are
`exp(-(SSD-min_SSD)/max(mean_SSD,epsilon))`, normalized to a maximum of1. Boundary
patches use available paired samples. Native descriptor maps are float, with
trilinear evaluation and gradient accumulation in double precision. Registration
minimizes one-half mean squared component differences after warping descriptor maps.
This is a precisely defined precomputed-feature objective; it does not recompute
patch descriptors on the warped scalar image or reorient features during motion.
`epsilon` is the local variance floor; no global/adaptive variance clamp is inferred.

Landmarks use `metric.landmark` with `fixed_points_mm` and `moving_points_mm`, Nx3
physical points, and mean `|T(p)-q|²/2` (mm² before weighting). These are objective
constraints, separate from landmark initialization. Chained B-spline stages include
the upstream map and spatial chain rule; automatically constructed backward plans
swap the corresponding points. Bones or other tissues are not immobilized by a
landmark term unless the user supplies constraints to that effect.

Image sampling is deterministic striding on the fixed native/level grid, with stride
`max(1,round(cuberoot(1/sampling)))` per axis. This is an explicit sampling rule for
new metrics; existing MI/NMI/NGF samplers are unchanged. Interpolation is trilinear
with its actual physical derivative and symmetric slopes at grid knots. Outside
moving support contributes `outside_penalty` (default1) with zero derivative;
normalization uses fixed sample weight mass. This boundary convention can give
flat regions outside overlap, so use suitable initialization and ROI quality checks.
Finite differences are piecewise checks away from support/mask/knot transitions.

LNCC reconstructs patch data rather than storing dense parameter Jacobians or per-
voxel support matrices. MIND retains twelve scalar feature maps across both domains;
large-image preprocessing/memory/performance remains owner validation. Short tests
use the existing phantom and check all five directional derivatives at three step
sizes. Agreement is not a patient-quality or modality-validation claim.

Residual B-spline image terms use the original moving level image and the total
map `U(T(x))`, with `J_U(T(x))` included in the parameter derivative. MIND features
are computed before upstream warping. This avoids changing the feature objective
between residual B-spline and integrated SVF stages. Legacy metric prewarping is
preserved for compatibility. Moving masks are tested at mapped source points;
landmark masks filter fixed and corresponding target landmarks once, rather than
changing landmark membership as parameters move.

Corrective gate: physical image sample construction honors the existing
`overlap_padding_mm` when `compute_overlap` is enabled. The physical margin is
rounded up per level axis; sample mass stays fixed. The previous implementation
ignored this setting for new terms, causing boundary line-search failures even
with an explicit inset. Defaults remain0. See [corrective evidence](v21_corrective_iteration.md).

See the final [metric/optimizer audit](metric_optimizer_interoperability.md) for
named derivative composition, optional fixed per-resolution balancing, gradient
conflict diagnostics, boundary limitations and native optimizer compatibility.
