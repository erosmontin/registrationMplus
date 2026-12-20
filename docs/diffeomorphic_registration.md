# Stationary velocity registration

Use `transform: "svf"` in a stage, or the `svf`, `similarity+svf` or `affine+svf`
presets. B-splines and all historical defaults remain available. SVF is opt-in;
regularization is disabled unless nonzero strengths are specified. The
[configuration example](../examples/config/diffeomorphic.json) enables uniform
regularization explicitly. Its two image levels demonstrate multiresolution;
the milestone timing comparison uses one level, matching the frozen B-spline run.

The cubic velocity coefficients have physical world components in millimeters
per unit integration time. The existing `grid` settings select their geometry;
`legacy` remains the default compatibility option, while `exact_spacing` uses
requested knot spacing. Reports state actual knot spacing, mesh intervals and
coefficient dimensions. Velocity is sampled on the original reference voxel
lattice, padded by `ceil(padding_mm / spacing)` nodes on each side. Coefficients
must cover the entire padded grid; increase border knots or grid margin explicitly
if they do not. Image pyramid levels change image resolution, while keeping this
integration grid, velocity basis and physical regularization quadrature fixed.

## Discrete transformation and derivatives

For `squaring_steps = S`, integration uses

```
u0 = +/- v / 2^S
u_next(x_i) = u(x_i) + interpolate(u, x_i + u(x_i))
phi(x) = x + interpolate(u_final, x)
```

Interpolation is trilinear in physical coordinates. During integration,
displacement is continued constantly beyond the padded grid. The exported ITK
field has finite support. The registration objective rejects queries outside that
support, including inverse-consistency compositions; it does not silently optimize
an extended map and return another one. At interpolation knots the derivative
uses symmetric one-sided slopes. Direction matrices and physical spacing enter
every spatial derivative.

The reverse pass differentiates every discrete squaring operation: direct node
contribution, interpolation-coordinate derivative and the transpose of the eight
interpolation weights. The final sampled-velocity gradient is pulled back through
the cubic velocity basis. Thus optimization differentiates the actual integrated
image objective, rather than treating velocity as displacement. ITK5 images,
transforms, interpolators, metrics, pyramids, L-BFGS-B, serialization and resampling
are reused. The discrete integration trace and adjoint are local because the ITK5
exponential-field filter does not expose this required reverse pass.

All existing combined metrics and independent derivative weights remain available
through the ITK metric bridge, with `derivative_mode=0`. Exact total objective
derivatives require matching metric value/derivative weights and consistent metric
implementations. MSE has a local-support field-Jacobian path (24 nonzero columns).
Other metrics retain the generic full ITK parameter Jacobian and can be much more
expensive with dense fields. This milestone validates integrated MSE; it does not
claim comparable performance or numerical derivative evidence for every metric.
The new SVF driver supports CPU metrics; it rejects CUDA explicitly.

## Spatial bending, rigidity and symmetry

The existing regularization settings, scalar fixed-space image and segmentation
label weights apply to the **integrated total deformation**. The driver uses
centered physical first derivatives, pure second three-point differences and all
mixed first-by-first differences on the dense field. Their exact stencil
transposes contribute to the integrated-field derivative before the integration
adjoint. Samples remain in the original reference image; padded neighbors provide
stencil support. Padding must include at least one neighbor around those samples.

Bending is the squared physical displacement Hessian. Rigidity is
`||F^T F - I||^2 / 4`; finite rotation and translation have zero energy. This
penalizes deformation without immobilizing bone. It is a discrete field penalty,
so its quadrature/stencils differ from the analytic cubic B-spline penalty;
strength values are not claimed to be model-independent material constants.
Maps retain independent physical geometries, linear scalar interpolation and
nearest-neighbor segmentation. The priors can later be supplied by external
ADC/mechanics/pathology models; no FEM is implemented.

`registration.symmetric: true` jointly optimizes two velocity fields with the
same both-domain physical inverse-consistency objective as B-splines. Both image
and regularization contributions receive the symmetric factor 1/2. Composition
forces include the outer integrated map's spatial Jacobian, then each integration
adjoint. Shared optimizer settings and matching level counts are required.
Independent unidirectional registration remains the default.

## Initial maps and supported stage plans

An independent plan can contain existing stages followed by **one final SVF
stage**. The previous result is frozen as `U`, and the objective evaluates
`U(exp(v)(x))` directly against the original moving image. The image derivative,
regularizer and consistency forces include the physical upstream chain rule.
The inverse order is `exp(-v)(U_inverse(y))`. Arbitrary supported initial linear,
cubic B-spline, finite displacement-field or composite maps are accepted if their
inversion and physical support checks pass. Numerical upstream inversion is
constructed on a padded target lattice. Unsupported spatial derivatives or
insufficient finite-field coverage cause explicit errors.

SVF uses `initializer: "residual"`; it does not infer a logarithm of an arbitrary
initial transform. Refine/approximate are rejected for this new family. Landmark
initialization can use a preceding linear stage; landmarks directly initializing
a velocity field are rejected. Symmetric SVF currently supports one SVF stage
per direction with an optional explicit initial map. Existing B-spline
initializers and multistage paths are unchanged.

## Inverses and numerical topology

`Result.inverse_transform` is the forward velocity's negative-flow inverse,
possibly composed with the upstream inverse. It is returned for SVF even without
`compute_inverse`. `inverse_method = integrated_negative_velocity` distinguishes
it from independently optimized backward registration and numerical Newton
inversion. Negative integration is approximate at finite spatial/time resolution;
it is not simply negation of the final displacement.

Each optimized level must pass sampled Jacobian checks. Final positive and
negative flows are checked inside every original reference-grid cell at 27
positions, including points approaching each corner from within the cell.
The actual inverse composite is additionally checked on the moving lattice.
Nonfinite determinants, determinants at/below `minimum_jacobian`, insufficient
finite support, or full-domain round trips above `inverse_tolerance_mm` reject
the result. No last-good-map fallback is returned as successful optimization.
Boundary extension and inadequate integration resolution can cause rejection.

These are numerical checks on stated domains, not a global injectivity proof.
Smooth velocities alone do not ensure positive discrete Jacobians. The native
regression deliberately integrates a smooth compressive velocity with zero
squarings and verifies that its folded discrete map is rejected. Increasing
squarings cannot remove spatial interpolation error; native refinement evidence
reports that floor as well as time-integration convergence.

## Interfaces

```bash
mplus register fixed.nii.gz moving.nii.gz -c examples/config/diffeomorphic.json
```

New output keys are `velocity`, `backward_velocity`, `inverse_jacobian` and
`backward_displacement`; the existing transform/displacement/Jacobian/round-trip
keys also work. Velocity images carry padded reference-space geometry and world
vector components. `backward_velocity` belongs to the other reference space.
Velocity and HDF5 flow transforms retain double precision. Displacement exports
keep the existing float-vector format; re-reading a quantized export can change
errors and determinants slightly. Use `.h5` for composed transform files. Round-trip output selects optimized
backward when present; evaluate the negative-flow inverse explicitly when needed.

```python
r = mplus.register(fixed, moving, config)
v = r.velocity_field             # VectorField: array[z,y,x,xyz], physical geometry
inverse = r.inverse_transform
print(r.pair_report['flows'])     # topology samples/ranges, negative-flow RT in mm
j = mplus.jacobian_determinants(r.transform, fixed)
e = mplus.round_trip_errors(r.transform, inverse, fixed)
f, b, check = mplus.integrate_velocity(v, squaring_steps=6)
```

The standalone integration helper accepts a `VectorField` and checks positive and
negative sampled topology over its supplied grid. Its return fields have finite
support; it does not enforce registration's round-trip tolerance or infer padding.
For a nonidentity upstream map, integrating the exported velocity alone produces
the residual flow, rather than the total composed registration transform.

Nanobind exposes the same native driver, artifacts and integration helper; its
historical four-tuple registration return remains the default. Python's high-level
wrapper requests the extended result. Pyable's existing optional backend forwards
SVF JSON and returns this result with `return_result=True`; the default registered
image/SimpleITK-transform tuple is retained. `pyable.mplus_backend.integrate_velocity`
accepts a SimpleITK vector image and returns SimpleITK forward/inverse transforms
plus the native topology report. No separate Python registration algorithm exists.
