# Frozen v2 configuration examples

All six use schema `mplus.config`, version 1, seed 42. These are small readable
starting plans, not tuned patient protocols. Keep existing configurations unchanged.

| File | Behavior |
|---|---|
| similarity.json | Similarity preset, existing MI defaults |
| affine.json | Affine preset, existing MI defaults |
| bspline.json | Existing unregularized B-spline and explicit historical grid geometry |
| tissue-dependent.json | Exact physical knots; fixed-space tissue labels, weighted bending/rigidity |
| symmetric.json | One B-spline stage each way, MSE and both-domain inverse consistency |
| diffeomorphic.json | One CPU SVF stage, MSE, bending/rigidity, negative-velocity inverse |

```bash
mplus config -c examples/config/release/similarity.json
mplus register fixed.nii.gz moving.nii.gz \
  -c examples/config/release/bspline.json \
  -o registered.nii.gz -t forward.h5 --save-config resolved.json
```

Run in separate output directories. Paths in JSON are relative to the process
working directory. For the tissue example supply `fixed_tissues.nii.gz` in fixed
physical space (0 background, 1 deformable tissue, 2 bone), or edit the label
mapping explicitly. An optional scalar `weight_image` multiplies regularization
strength; it is not a displacement or optimizer-gradient mask. Bones can rotate
and translate. Label IDs are example semantics, never an automatic anatomical
inference. Regularization is zero by default in other existing configurations.

For scalar intensity images of comparable contrast, the advanced examples use
MSE to exercise the validated sparse derivative path. They are not multimodal
Dixon/Oxford presets. Do not select generic dense-Jacobian SVF metrics blindly on
full patient volumes. Symmetric plans support a single deformable stage per
direction; priors in reverse must belong to moving space. See
[limits and conventions](../../../docs/diffeomorphic_registration.md).

To export paired artifacts, add these `outputs` keys as applicable:

```json
{"transform":"forward.h5", "backward_transform":"backward.h5",
 "inverse_transform":"inverse.h5", "velocity":"velocity.nii.gz",
 "displacement":"displacement.nii.gz", "jacobian":"jacobian.nii.gz",
 "inverse_jacobian":"inverse_jacobian.nii.gz",
 "round_trip_fixed":"fixed_round_trip_mm.nii.gz",
 "round_trip_moving":"moving_round_trip_mm.nii.gz"}
```

Only request `backward_transform` for a plan intended to optimize backward:
requesting that output enables the extra registration. SVF returns its numerical
negative-flow inverse without a backward solve. For ordinary B-splines, request
`registration.compute_inverse` explicitly. Round trips select optimized backward
when available; that measurement differs from the forward map's own inverse.
Positive sampled Jacobians do not prove global injectivity. Cap exhaustion is not
convergence. See [release notes](../../../docs/release_notes_v2.md).
