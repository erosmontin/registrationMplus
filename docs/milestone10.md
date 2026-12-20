# Milestone 10 — direct, symmetric and diffeomorphic registration

The owner accepted milestone 09 and authorized 10.1, 10.2 and 10.3 sequentially,
with independent commits and one small smooth invertible phantom. Existing
unidirectional defaults, metrics, initializers and tissue regularization remain.
No patient registrations, parameter searches, release tagging or publishing.

## 10.1 — direct and inverse registration

`registration.bidirectional: true` independently runs fixed→moving and
moving→fixed registration. `Result.transform` (also `forward_transform` in Python)
keeps the original fixed→moving contract. `backward_transform` is separately
optimized; it is never labeled as the inverse. To run only the opposite direction,
swap fixed/moving inputs in the existing unidirectional call.

`registration.compute_inverse: true` requests inversion of the forward map.
Linear/composite analytic inverses use ITK. Other maps use damped physical Newton
solves at target-grid nodes. The source grid is first checked for finite,
positive Jacobians; singular/folded samples or unconverged inverse nodes reject
inversion. The result contains no inverse in that case, with an explicit status.
Registration can still return its forward map and report this rejection; requesting
an unavailable inverse file in the CLI exits with an error.

Numerical inversion uses a 2× finer target lattice by default, preserving physical
extent (`inverse_refinement`, 1–8). It does not merely negate a displacement field.
`inverse_tolerance_mm` controls node residual; it does not bound interpolation
error between nodes. Inverse field validity is limited to its supplied domain.
Positive sampled Jacobians plus converged solves do not prove global injectivity.
Orientation-reversing analytic linear maps can be inverted; the numerical path
conservatively rejects nonpositive sampled Jacobians.

`mplus/TransformOps.h` provides native composition `outer(inner(x))`, field export,
dense Jacobian determinant maps, and round-trip displacement vectors and norms.
Jacobian maps use numerical physical-coordinate differences, with one-sided
stencils in a finite field's own oriented axes at boundaries and a physical basis
conversion. Composite Jacobians use the composition chain rule. Round-trip error
maps contain mm; points outside either finite field's valid support are NaN,
not identity substitutions. Statistics retain finite/invalid counts.

JSON example:

```json
{
  "preset": "bspline",
  "registration": {
    "bidirectional": true,
    "compute_inverse": true,
    "inverse_tolerance_mm": 0.00001,
    "inverse_refinement": 2,
    "inverse_iterations": 80,
    "jacobian_step_mm": 0.01
  },
  "outputs": {
    "transform": "forward.h5",
    "backward_transform": "backward.h5",
    "inverse_transform": "inverse.h5",
    "jacobian": "forward_jacobian.nii.gz",
    "backward_jacobian": "backward_jacobian.nii.gz",
    "inverse_displacement": "inverse_displacement.nii.gz",
    "round_trip_fixed": "fixed_round_trip_mm.nii.gz",
    "round_trip_moving": "moving_round_trip_mm.nii.gz"
  }
}
```

A requested backward/inverse output enables its required computation. Round-trip
outputs use the independently optimized backward map when present, otherwise the
computed inverse. Set `compute_inverse` without `bidirectional` to evaluate the
latter explicitly. `backward_stages` can specify a separate stage plan and priors;
label and scalar priors belong to that direction's reference space. Forward file
priors are not silently reused in reverse. Python/Pyable expose
`backward_regularization_weights` / `backward_regularization_labels` for in-memory
moving-space priors. Uniform strengths can be shared across directions.

```bash
mplus register fixed.nii.gz moving.nii.gz -c pair.json -t forward.h5
mplus compose outer.h5 inner.h5 -t composed.h5
mplus invert forward.h5 --source fixed.nii.gz -r moving.nii.gz -t inverse.h5
```

```python
r = mplus.register(fixed, moving, config)
forward, backward, inverse = r.transform, r.backward_transform, r.inverse_transform
print(r.pair_report)  # backward kind/reports; inverse method/status/node residual
j = mplus.jacobian_determinants(forward, fixed)
e = mplus.round_trip_errors(forward, backward, fixed)
inverse, report = mplus.invert_transform(forward, fixed, moving)
composed = forward.compose(backward)  # forward(backward(y))
```

Pyable returns the same extended native result with `return_result=True` and keeps
its existing `(registered, sitk.Transform)` default tuple. `pyable.mplus_backend`
also exposes inverse, Jacobian and round-trip helpers. Native dense fields convert
to SimpleITK using their stored physical geometry.

### 10.1 validation

ITK 5.4.8, GCC 13.3, Release C++17; existing able Python/Nanobind. One 16³, 2 mm
phantom has the exact separable stationary flow `dx/dt=a sin(pi*x/15)` with
amplitudes [0.8,-0.5,0.35] mm. The analytic negative flow is its inverse. All
substeps use this same fixture and common independent 24³ physical points in
[-11.5,11.5]³ mm for registration comparisons.

An initial inverse field on the original 2 mm target grid solved nodes to 5.4e-15
mm but had maximum interpolated round-trip error 0.0378 mm, failing the declared
0.03 mm bound. This exposed inverse representation error. The inverse lattice is
now refined explicitly; the threshold was not relaxed. No registration tuning or
additional phantom was introduced.

**10.1 PASS.** Native/CLI/package/Python CTest **19/19** (156.53 s); Pyable
integration **11/11**. Inversion checks: source Jacobian range 0.71558–1.38881;
refined inverse node residual ≤8.31e-14 mm, forward round-trip RMS/max
0.012682/0.018063 mm and opposite round-trip RMS/max 1.59e-15/5.40e-15 mm.
The two compositions differ because the inverse is interpolated. Analytic linear
inverse/composition and oblique anisotropic field-boundary Jacobians passed.
The folded map was rejected with an explicit nonpositive-Jacobian status.

One paired registration (12 mm knots, mesh 5³, coefficients 8³, uniform bending
0.05/rigidity 0.01, 2 mm metric overlap margin, seed 42, one thread):

| Measurement | Forward | Independently optimized backward |
|---|---:|---:|
| Identity mapping mean (mm) | 0.75983 | 0.75552 |
| Final mapping mean (mm) | 0.62424 | 0.49596 |
| Final mapping p95 (mm) | 0.94290 | 0.81551 |
| Mean motion (mm) | 0.32478 | 0.44119 |
| Round-trip RMS (mm) | 0.37429 | 0.36712 |
| Round-trip max (mm) | 0.90577 | 0.87801 |
| Jacobian min/max | 0.95804/1.26468 | 0.79674/1.07914 |
| Folding fraction | 0 | 0 |
| Evaluations | 42 | 42 |
| Final objective | 0.00022533 | 0.00018296 |
| Native seconds | 3.254 | 2.774 |

Total wall time 6.051 s. Both hit the 40-iteration cap (ITK reports 41 iterations
and `Too many iterations ... Failed user requeset`), **not convergence**. These
are new, nonzero optimized deformations with partial recovery, no upstream
fallback. Both improve their identity mapping error. Independent optimization
does not enforce inverse consistency, as the measured round trips show. One run
per direction; no tuning, repeats or speed claim. The common overlap margin and
quality checks were fixed before this registration run.

[Raw configuration/reports/measurements](validation/milestone101_phantom.json).
Reproduction commands:

```bash
cmake -S src -B build-itk5
cmake --build build-itk5 -j 4
ctest --test-dir build-itk5 --output-on-failure
PYTHONPATH=build-itk5/python /data/softwares/installations/miniconda/envs/able/bin/python \
  examples/validation/flow_phantom.py --output /tmp/mplus-101-phantom.json
```

Local logs: `/tmp/mplus-101-ctest.log`, `/tmp/mplus-101-ops.log`,
`/tmp/mplus-101-pyable.log`, `/tmp/mplus-101-phantom.log`. This substep does not
claim inverse consistency or diffeomorphism. Numerical inversion is a bounded,
sampled-domain validation and can reject otherwise valid unsupported maps.

## 10.2 — inverse consistency

Not started.

## 10.3 — stationary velocity fields

Not started.
