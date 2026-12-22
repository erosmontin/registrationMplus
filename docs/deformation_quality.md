# Optional deformation acceptance checks

Regularization changes an objective; an acceptance check rejects an output. They
serve different purposes. Bending controls smoothness; finite-strain rigidity
resists local shape changes while permitting rigid motion. Neither ensures an
injective map. A positive sampled Jacobian does not prove global topology.

The shared PairRegistration path has an optional post-optimization check, disabled
by default. It evaluates the **total composed fixed-to-moving physical transform**
on reference voxel centers, strided by `floor(spacing_mm/image_spacing)` with a
minimum stride1. Actual sampling may be finer than requested. It also checks an
independently optimized backward map in the moving domain when present. It never
changes optimizer steps, metric weights or default parameters, and is not a barrier
against invalid intermediate trajectories. The SVF guard remains mandatory.

```json
{"registration":{"deformation_quality":{
  "enabled":true,"reject":true,"spacing_mm":2,
  "jacobian_step_mm":0.01,"maximum_fold_fraction":0
}}}
```

Use `mplus register fixed.nii.gz moving.nii.gz --config examples/config/deformation_quality.json --transform result.tfm`.
As usual supply the same config to `mplus.register(fixed,moving,config)` or
`moving.registerTo(fixed,backend="mplus",config=config,return_result=True)` in Pyable.
Nanobind/Python `result.pair_report['deformation_quality']` contains direction,
acceptance, reason, sample/nonfinite counts, minimum determinant, fraction J≤0,
compression fraction and mean Green-strain Frobenius norm. CLI prints these reports.
With `reject:true` and `rollback:false` the call fails before normal export on a
failed check. `reject:false` returns explicit failed diagnostics for
review. Disabled mode does not traverse the domain or allocate quality buffers.

Optional bone criteria: `bone_labels:[1,2]`, `bone_jacobian_floor:0.3`,
`maximum_bone_compressed_fraction:0.01`, `maximum_bone_mean_strain:0.1`.
These example thresholds are illustrative, not validated clinical cutoffs. Provide
fixed/moving labels through existing label inputs, or fixed/backward regularization
label arrays in the typed/Python API. The selected prior label arrays take precedence.
These criteria require label coverage and reject missing configured bone labels;
sampling must be fine enough to retain the tissues. No bone thresholds are active
by default. Jacobians are dimensionless; physical finite differences use mm and
strain is .5(FᵀF−I), including absorbed similarity scale. Bone motion is never pinned.
The check streams samples without allocating dense maps/Jacobians. Undefined or
nonfinite samples fail. Fractions are sampled statistics, not whole-domain proofs.

Saved anatomical diagnostics (no optimization): control image/prior gradient norms
.0005880 /7.5534e-7 (ratio.001285); bone-prior image/prior .0005833 /8.7579e-5
(ratio.1501). Image/prior values are−.961529/.00023157 and−.964274/.01065227.
The rigidity gradient opposes the image gradient in aggregate at the final point
(dot−3.47e-9), while substantial compression/folding remains. Both stages hit caps.
The mean energy is normalized by **all reference samples**, including background;
bone strengths therefore depend on tissue occupancy. We retain this definition and
independent derivative weights; no automatic reweighting or default changes.
Bending strength has units mm² (physical displacement Hessian squared is mm⁻²),
rigidity is dimensionless. All parameter derivatives are with respect to physical
coefficient displacements in mm. A gradient norm ratio alone cannot determine a
suitable penalty, enforce rigidity, or diagnose every local tradeoff.

Short native tests cover rigid rotation/translation, compression without folding,
folding, missing labels and explicit rejection. The Python/Pyable targeted check
compares enabled/disabled maps and evaluation counts on the common tiny phantom.
No new patient registrations, topology guarantee or benchmark tuning is claimed.


## Tissue ROIs and explicit rollback (v2.1)

Supply corresponding fixed/moving integer label images and a `tissues` object,
keyed by nonzero label value. See [configuration](../examples/config/roi_quality.json).
For Dixon, **1 is acetabulum, 2 is femur**, both bone. Criteria must be chosen by
the owner for the task; the example values are illustrative, not clinical cutoffs.

Each tissue reports full-grid nearest-neighbor warped Dice, surface HD95 (maximum
of the two directional 95th percentiles), pooled ASSD in mm, physical warped-to-native
moving volume ratio, and normalized covariance-eigenvalue shape change. Contours
use six-neighbor voxel boundaries and spacing-aware Euclidean distances. Shape
compares sorted covariance eigenvalues normalized by trace: rotation/translation
and isotropic scale do not affect it; volume checks handle scale. Resampling and
finite voxel resolution still affect all these measurements. Missing/empty or
degenerate configured ROIs fail explicitly. Source and target fields of view must
contain the whole tissue: clipping is counted as volume/shape loss.

Jacobian/strain criteria use the **fixed-to-moving** map at sampled fixed-domain
points bearing that tissue label. Volume ratio instead measures the **resampled
moving ROI in fixed space** divided by its native moving volume; these have inverse
mapping conventions and must not be confused. Tissue `minimum_jacobian`,
`maximum_fold_fraction` and `maximum_mean_strain` supplement the global fold check.
Finite strain is rotation invariant, so bones can translate/rotate. None of these
checks pins a tissue, changes the objective or guarantees global injectivity.
ROI labels take precedence over prior labels when tissue criteria are configured.
Quality allocations are linear in image size, processed one tissue at a time.

Set `enabled:true,reject:true,rollback:true` to keep the last checkpoint that
**actually passed all configured criteria**. Unidirectional registration checks
initialization and each completed stage. Symmetric/bidirectional registration
checks initialization and the final pair atomically, in both image domains;
intermediate joint optimizer iterations are not rollback checkpoints. A rejected
stage stops the remaining plan. An SVF topology-guard failure may also roll back;
configuration, allocation and other execution errors are never hidden by rollback.
If no checkpoint passed, registration fails instead of returning an unacceptable
initialization. Landmark initialization is evaluated as part of the first stage.

`pair_report['deformation_quality']` records every evaluated checkpoint, including
rejections. `pair_report['fallbacks']` records each fallback and its reason; CLI
writes it to stderr even with quiet output. Rejected stage optimizer reports are
retained with `checkpoint_rejected:true` (their metrics do not describe the returned
map). This is stage-level rollback, not a line-search barrier, per-iteration undo,
or continuation through a failed stage. Disabled mode retains the existing path.

The short native gate covers physical identity/translation, missing labels,
accepted/rejected stages, explicit fallback and no-acceptable-checkpoint failure.
Shared-interface checks cover configuration round-trip, Pyable passthrough and
unchanged enabled/report-only trajectories. Patient-level QC thresholds and
rollback behavior remain owner-validation work; no patient registrations repeated.

Optional global criteria `minimum_jacobian` and `maximum_mean_strain` apply to the
sampled total map; defaults impose no additional bound. `minimum_mapped_fraction`
(default0) requires a fraction of sampled fixed foreground (or the domain without
labels) to map inside the moving image bounds. Reports include mapping sample and
inside counts. A large rigid translation can have Jacobian1 and zero strain while
failing this coverage test. These are sampled acceptance criteria, not barriers,
dense guarantees or accuracy proofs. Pyable emits a warning for every fallback,
including when the caller requests only its historical two-value return.
