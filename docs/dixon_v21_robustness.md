# Dixon robustness review: v2.1 development

Owner-completed C-5/C-6 3 mm results in `runs/dixon-lowres-01` and
`runs/dixon-timeout-retry-4threads` were read without repeating registrations.
Native SHA256 matches both manifests (`3c1020bd…57f2dd`), source `cc985fb`.
The retry used four threads versus two originally; do not infer speedups from it.
Label **1 acetabulum, 2 femur**, both bone. No landmark ground truth: overlap and
surface distance are surrogate measures, not a measured anatomical mapping error.

| Saved method | Dice acetabulum/femur | Registration seconds | RSS MiB | Domain fold % |
|---|---:|---:|---:|---:|
| Similarity | .4981 / .2632 | 5.62 | 342 | 0 |
| MI B-spline | .8275 / .9018 | 9.45 | 342 | 3.388 |
| MI+NGF B-spline | .8320 / .9004 | 29.89 | 366 | 2.842 |
| MSE B-spline | .7366 / .9173 | 82.88 | 649 | 6.904 |
| NGF B-spline | .8510 / .5699 | 19.55 | 342 | .0727 |
| Precomputed NGF | .4981 / .2632 | 47.07 | 342 | 0 |
| Symmetric MSE, longer retry | .3828 / .6257 | 751.26 | 6771 | 21.080 |

MI bone median Jacobians .5487/.5836; below .3 at 7.89%/6.86%. High Dice does
not establish plausible bone mechanics. Symmetric round trip fixed RMS38.273 mm,
moving36.753 mm, maximum170.75/160.42 mm: invalid result for practical use. The
reported fold fractions cover voxel centers (437,400), not every continuous point.
Both MI and symmetric stopped at their iteration caps, not convergence. Original
180-second timeouts were preserved; the longer retry completed label-guided and
symmetric jobs and rejected SVF at its discrete Jacobian guard.

## Confirmed CUDA defects / resource limitation

Four MI/NMI-containing CUDA jobs rejected a support cache; three dense MSE/NGF jobs
hit the configured 256 MiB per-metric cap. Existing storage duplicated 64 indices,
64 weights and transpose-edge weights per sample. At437,400 dense samples this
cannot fit256MiB. Increasing the cap is not the fix.

A synthetic16³ physical-geometry reproducer with near-knot points produces1,280
negative native ITK weights, minimum−1.178e-16, from cancellation in its expanded
cubic polynomial. Strict `w>=0` rejected valid floating-point boundary evaluations.
Validation now checks indices, grid strides, finite bounded weights, partition of
unity and tensor separability. Tiny signed roundoff is retained; meaningful
negative/nonfinite/corrupt support is still rejected with sample/corner details.
This reproduces the failure mechanism without rerunning Dixon; confirmation on
those exact jobs remains owner-run.

Resident support is now12 double axis factors plus one base index per sample;
transpose edges retain only sample IDs and reconstruct weights. No dense Jacobian.
Synthetic factorization error≤2.78e-16, GPU physical mapping difference≤1.43e-14mm.
Index errors, negative−.001, NaN and malformed weights remain errors. Existing
MSE/MI/NMI/NGF mathematical parity checks are run only because their shared storage
changed. No real-image acceleration claim or new optimizer timing is made.

## Symmetric and SVF diagnosis

Symmetric objective is one half of each directional image+regularization objective
plus `.1/2` times each mean squared round trip in physical mm. Saved total5320.46,
consistency140.782; reported forward regularizer.05738 (averaged by.5 in total).
Unnormalized MSE therefore dominates this configuration; a different consistency
weight would be a new scientific configuration, not a correctness fix. Existing
analytic consistency chain includes the outer spatial Jacobian. No evidence here
licenses weakening derivatives, changing defaults or treating termination as success.

The regularizer stores64 records of104 bytes per sample, plus sample/vector
metadata: about2.73GiB per direction at437,400 samples, explaining most of6.61GiB
RSS. `sample_spacing_mm=4` with3mm voxels floors to stride1; consistency also uses
all437,400 points per domain. This sampling convention is preserved. A compact
basis cache can fix memory without changing quadrature/objective. Approximate
B-spline initialization absorbs the similarity scale (determinant.7085); identity
continuation outside the spline domain may compromise inverse consistency near
boundaries. Saved results lack initial component energies/fit errors, so unique
causal attribution would be unsupported.

SVF's guard runs after optimization and checks27 points per voxel cell, not just
voxel centers. The saved exception provides no determinant/location/phase detail,
and no accepted velocity was exported. It proves a rejected discrete trajectory,
not an invertible result or necessarily an integration-derivative bug. Preserve the
guard and add diagnostics before any retry or CUDA acceleration. No automatic
parameter changes, symmetric/SVF retries or advanced acceleration are warranted
before the correctness/resource gate and owner review.

The failed MSE tissue configuration used residual initialization with a scaled
similarity upstream. Prepare a *new*, matched MI pair with `approximate` in both,
identical grid/init/optimizer and bending, differing only bone rigidity. Bone
rigidity penalizes `FᵀF−I`, allowing rotations/translations; it does not pin bones.


### Resource correction and derivative checks

The CPU regularizer now stores36 axis factors and a base per quadrature sample
(312 bytes), expanding64 basis derivatives on the stack during evaluation. The
quadrature, accumulation order and objective are preserved. The old per-sample
basis payload was6656bytes (plus vector/sample metadata). At437,400 samples the
new payload is130.15MiB/direction; actual reserved vector capacity is larger.
This is a storage estimate, **not a measured Dixon RSS/runtime improvement**.
The recomputation trades arithmetic for memory and requires owner timing.

Short native tests passed: bending/rigidity FD error≤1.38e-9, combined metric FD
≤1.87e-12, finite rigid rotation+translation energy9.45e-31; physical IC FD≤2.10e-10;
joint symmetric image/regularization/IC FD≤2.52e-10; integrated SVF joint objective
FD≤2.72e-10. These synthetic checks found no derivative defect explaining the
Dixon failures. They do not validate the real-image trajectories. The SVF guard
now reports determinant, threshold, physical point, cell and probe on rejection;
its acceptance criterion is unchanged. No symmetric/SVF registration was repeated.


Precomputed NGF stopped at function tolerance after1 iteration/9 evaluations and
returned the similarity mapping; that stopping condition is not anatomical
recovery. Other listed deformable CPU methods hit the iteration cap. MSE's femur
Dice.9173 coexists with acetabulum HD95=44.19mm and6.90% domain folds, illustrating
why overlap alone is inadequate. Hybrid diagnostics in a symmetric report are
*directional* metric contributions before the joint one-half factor; consistency
is reported separately. No default objective scaling was changed.

The concrete owner batch is prepared and hash/config verified without registration:
[owner command, scope and results](dixon_owner_validation.md). Resident MSE owned
memory on the existing small check falls6.481→1.871MiB; this does not establish
Dixon RSS or performance. CPU-only and mixed-device short tests pass. Larger-image
performance and invalid symmetric/SVF trajectories remain unvalidated.
