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

Opt in with `registration.symmetric: true`. This also enables both directions.
The objective is

```
0.5 * (E_fixed_to_moving + R_fixed + E_moving_to_fixed + R_moving)
+ inverse_consistency_weight / 2 * (
    mean_fixed |B(F(x))-x|^2 + mean_moving |F(B(y))-y|^2)
```

`inverse_consistency_weight` defaults to zero and has units mm⁻² relative to the
image objective. `consistency_spacing_mm` defaults to 4 and specifies a fixed
reference-space quadrature lattice in each original image, independent of image
pyramid levels and metric samples. Each domain has its own sample-count
normalization. The displayed RMS/max errors are physical mm, not weighted or
squared losses. The two maps remain distinct estimates; finite consistency
penalties do not construct an exact inverse.

Both spline coefficient vectors are optimized jointly with ITK L-BFGS-B. Each
image objective retains its configured metrics and independent derivative
weights; use consistent image derivatives for an exact total objective.
`derivative_mode=0` is required. The two regularizers keep their own fixed-space
scalar maps, segmentation strengths and full physical cubic derivatives.
Neither optimizer-gradient reweighting nor displacement averaging is used.
The consistency gradient includes the outer map's spatial Jacobian and each
map's local coefficient basis, for both compositions. Spatial derivatives are
analytic in physical coordinates, including oriented, unequal knot spacings.

The bounded joint driver currently supports one B-spline stage per direction,
with configured multiresolution image levels and separate physical spline grids.
The stage pair must have matching level counts and shared optimizer settings;
per-direction bounds, metrics and priors can differ. A supplied initial map must
use `initializer=approximate` (or `refine` for a pure B-spline), making absorption
explicit and reporting forward fit errors. Arbitrary retained upstream nonrigid
composition is not silently approximated. Existing multistage unidirectional and
independent bidirectional paths remain unchanged.

See [JSON example](../examples/config/inverse_consistent.json). The same config
works through CLI, Nanobind and Pyable. `pair_report["consistency"]` contains
per-level energy, both RMS/max errors and sample counts. Forward/backward level
reports describe the same joint optimization; do not sum their elapsed times or
interpret their identical total objective as separate image similarity scores.

Native checks passed: both-domain IC derivative errors 2.10e-10 / 2.09e-12 /
4.70e-13 for steps 1e-3/1e-4/1e-5 on unequal anisotropic oblique domains;
analytic spline spatial Jacobians agree with independent physical differences.
The actual joint image+weighted-regularization+IC cost gives errors 2.52e-10 /
2.72e-12 / 8.07e-13 and a negative-gradient step decreases it. Identity and
multiresolution driver checks passed.

**10.2 PASS.** Commits: Mplus `167cad7`, Pyable `dda54f2`. Full CTest **21/21** (152.23 s); Pyable **12/12**.
One joint run of the unchanged 10.1 phantom/stage configuration, adding only
symmetric mode, consistency weight 0.1 and spacing 4 mm:

| Measurement | Forward | Jointly optimized backward |
|---|---:|---:|
| Mapping mean (mm) | 0.51871 | 0.51607 |
| Mapping p95 (mm) | 0.76194 | 0.75122 |
| Mean motion (mm) | 0.30093 | 0.29761 |
| Independent evaluation round-trip RMS (mm) | 0.003087 | 0.003144 |
| Round-trip max (mm) | 0.009007 | 0.008878 |
| Jacobian min/max | 0.96702/1.10464 | 0.90205/1.02979 |
| Folding fraction | 0 | 0 |

Wall time 8.243 s; shared native joint time 8.013 s, 49 evaluations,
41 reported iterations at the 40-iteration cap, **not convergence**.
The joint objective was 0.000287799. Both mapping errors improve identity;
forward error improves versus independent registration while backward mean
error is slightly worse (0.516 versus 0.496 mm). Both round-trip RMS values
are below the predeclared 80% of independent-registration RMS bound.
No tuning, retries, fallbacks, patients or speed claim.

[Raw resolved config, reports and measurements](validation/milestone102_phantom.json).
The runner verifies the unchanged fixture hash and stage configuration against
10.1 before registration:

```bash
PYTHONPATH=build-itk5/python /data/softwares/installations/miniconda/envs/able/bin/python \
  examples/validation/consistent_flow.py \
  --reference docs/validation/milestone101_phantom.json --output /tmp/mplus-102-phantom.json
```

Local logs: `/tmp/mplus-102-{math,cost,ctest,pyable,phantom}.log`.
Finite penalties enforce approximate consistency and do not establish topology
or exact inversion.

## 10.3 — stationary velocity fields

**10.3 PASS — bounded owner-authorized gate.** See
[SVF mathematics, settings, interfaces and supported combinations](diffeomorphic_registration.md)
and [release candidate preparation](v2_release_candidate.md).

Cubic stationary velocity coefficients are sampled on a padded physical dense
grid and integrated by positive/negative scaling and squaring. The objective
uses the actual integrated transformation; a complete discrete adjoint pulls
image, spatial bending/rigidity and optional both-domain consistency forces
through integration and the velocity basis. Physical upstream chain rules support
one final SVF stage after existing stages. Joint symmetric SVF supports one stage
per direction with multiresolution image levels. Existing independent defaults
and B-spline paths remain unchanged.

The new family exports forward/inverse/backward transforms, velocity and
physical displacement fields, Jacobian maps and round-trip errors through the
shared C++/JSON/CLI/Nanobind/Pyable implementation. Inverse method
`integrated_negative_velocity` is distinct from numerical inversion and the
`independently_optimized` backward estimate. Spatial priors remain optional;
finite-strain rigidity penalizes deformation while admitting rigid motion.
The stage and numerical limits are explicit, rather than silent substitutions.

### Mathematical and interface evidence

Final full CTest **23/23** (161.15 s); Pyable **13/13** (14.957 s).
GCC 13.3, ITK 5.4.8, Release C++17, able Python 3.10, CPU; Intel Xeon
E3-1505M v5 @ 2.80 GHz (8 logical CPUs). Registration uses one thread, seed 42.
The native actual-cost check also verifies one/two-thread clone invariance.

| Native derivative check | Error h=1e-3 | Error h=1e-4 | Error h=1e-5 |
|---|---:|---:|---:|
| Positive integration adjoint | 9.53e-11 | 9.43e-13 | 8.42e-14 |
| Negative integration adjoint | 1.10e-10 | 1.10e-12 | 6.42e-14 |
| Oblique anisotropic weighted field regularizer | 8.69e-10 | 8.72e-12 | 8.32e-13 |
| Actual joint integrated image + priors + IC, rotated upstream | 2.72e-10 | 3.07e-12 | 1.89e-12 |

The actual gradient decreases the objective. Identity, translation, both
composition orders, finite-field initial maps, multiresolution symmetric SVF,
physical geometry, file exports, SimpleITK conversion and Pyable defaults pass.
Finite rigid-motion regularization energy is 6.15e-32, demonstrating freedom to
translate and rotate. A smooth compressive velocity integrated with zero
squarings produces a fold and is rejected.

Two defects were reproduced and fixed before the timed SVF run. A rigid→SVF
HDF5 export failed because its composite was nested; ITK's maintained flattening
utility preserves composition order and enables HDF5/SimpleITK export. A new
oblique boundary-tie probe exposed an interpolation derivative error of 0.105383:
roundoff could put a tied point just outside the lattice before knot handling.
Canonicalizing ties before the outside test reduces its FD error to 5.10e-12.
The failing probes remain regression tests. Full suites were rerun after the
boundary fix. A Python vector-geometry list/tuple mismatch was also corrected to
match the existing Image geometry contract.

Known analytic flow, same 2 mm fixture, independent common off-lattice region:

| Squarings | Mapping RMS (mm) | Minimum sampled Jacobian |
|---|---:|---:|
| 1 | 0.022237 | 0.705446 |
| 3 | 0.020950 | 0.711410 |
| 6 | 0.021398 | 0.713081 |
| 7 | 0.021443 | 0.713199 |

Each topology check samples 91,125 cell-interior/one-sided-corner positions over
the full reference image. Refinement increments shrink, but physical error is
not monotone: spatial interpolation leaves an approximately 0.0214 mm RMS floor.
Seven-squaring negative-flow round-trip RMS/max is 0.007164/0.012205 mm.
These are integration refinement checks, not registration parameter searches.
[Native output](validation/milestone103_native.txt).

### One registration comparison

The frozen 10.1 generator hash, stage metric, grid, image level, regularization
strengths, optimizer budget and common 24³ evaluation region were checked before
the single SVF paired run. Only transformation family and explicit integration
settings differ: six squarings, 4 mm padding, minimum Jacobian 1e-6 and maximum
full-domain inverse round trip 0.1 mm. Both families use actual 12 mm coefficient
spacing, mesh 5³, coefficient dimensions 8³ (1,536 parameters per direction).
SVF's dense integration/velocity export grid is 20³ at 2 mm spacing.

| Common evaluation measurement | B-spline F / B (frozen 10.1) | SVF F / B |
|---|---:|---:|
| Mean mapping error (mm) | 0.62424 / 0.49596 | 0.61890 / 0.49582 |
| Mapping p95 (mm) | 0.94290 / 0.81551 | 0.93595 / 0.80495 |
| Mean motion (mm) | 0.32478 / 0.44119 | 0.33195 / 0.43623 |
| Independent-pair round-trip RMS (mm) | 0.37429 / 0.36712 | 0.38643 / 0.38028 |
| Independent-pair round-trip max (mm) | 0.90577 / 0.87801 | 0.88110 / 0.86088 |
| Jacobian min | 0.95804 / 0.79674 | 0.95580 / 0.79840 |
| Jacobian max | 1.26468 / 1.07914 | 1.26974 / 1.08271 |
| Folding fraction | 0 / 0 | 0 / 0 |
| Evaluations | 42 / 42 | 43 / 43 |
| Native optimizer seconds | 3.254 / 2.774 | 7.717 / 6.976 |
| Total registration wall seconds | 6.051 | 16.451 |

SVF final objectives are 0.000221235/0.000179752; forward integrated-deformation
regularization energy is 5.46078e-5 on 512 quadrature points. Both directions
hit the 40-iteration budget (41 reported iterations, literal `Too many iterations
... Failed user requeset`), **not convergence**. Both produce nonzero optimized
motion and improve identity errors 0.75983/0.75552 mm, with no fallback. Differences
versus B-spline are small and do not establish superiority. Independent SVF
registration does not make the two optimized directions inverses; its pair RMS
is slightly worse than independent B-splines.

Separately, the forward velocity's **own negative-flow inverse** has full-domain
round-trip RMS 0.004044/0.004705 mm and max 0.016019/0.019215 mm in the two image
domains. This passes the predeclared 0.1 mm bound. The independently estimated
backward velocity's own inverse has RMS 0.004491/0.004158 mm and max
0.015718/0.013556 mm. These must not be confused with the independent-pair errors
in the table. Full-reference cell checks find forward/negative minima
0.949438/0.769608 for the forward estimate and 0.796906/0.883320 for the backward
estimate, each over 91,125 positions. The actual inverse target-grid Jacobians
also pass. These full-image checks supplement the identical comparison ROI.

Peak process RSS at registration completion is 70,750,208 bytes (67.47 MiB),
including the Python/native process. Earlier frozen runs have no RSS measurement,
so no memory comparison is inferred. One run per direction, no retries, tuning,
patients, benchmark matrices or performance claim. SVF wall time includes its
additional integration, topology and inverse-accuracy checks.

[Raw resolved config, hashes, reports and comparison](validation/milestone103_phantom.json).
Reproduce only when implementation changes require a new bounded measurement:

```bash
PYTHONPATH=build-itk5/python /data/softwares/installations/miniconda/envs/able/bin/python \
  examples/validation/diffeomorphic_flow.py \
  --reference docs/validation/milestone101_phantom.json --output /tmp/mplus-103-phantom.json
```

Local logs: `/tmp/mplus-103-{ctest,pyable,phantom}.log`,
`/tmp/mplus-103-boundary-{before,after}.log`, and
`/tmp/mplus-103-prefix-{before,after}.log`.

### Gate and limits

Milestone 10's bounded gate is complete. Numerical positive sampled Jacobians
are not a global injectivity proof. Finite support, integration resolution and
interpolation constrain inverse accuracy. The validated image objective is MSE;
other retained metrics use their existing derivative contracts and the generic
field Jacobian, with potentially much higher cost. SVF is CPU-only, uses one
final stage, and symmetric plans use one stage per direction. No patient,
held-out, multimodal-matrix or GPU release validation is claimed. Those release
candidate checks, packaging/license review and approval are prepared in
[v2 release candidate checklist](v2_release_candidate.md); milestone 11 was not
started. No tag, push, merge or publication was performed.
