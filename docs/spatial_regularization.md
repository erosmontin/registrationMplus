# B-spline geometry and spatial regularization (milestone 09)

Opt in through `mplus.config` v1 stage configuration. Existing configurations keep
historical grid geometry and zero regularization. The legacy `3DRegBsplines`
executable remains unchanged; use `mplus register -c config.json` for these options.
All transforms map fixed physical LPS points to moving physical LPS points.

## Grid geometry

Let `L = spacing * (size - 1) + 2 * margin_mm`,
`K = ceil(L / spacing_mm) + 1 + 2 * border_knots` per axis.
The historical construction treats K as a coefficient count but sets the domain
length to `(K-1)*spacing_mm`. ITK's cubic spline has `mesh = K-3` intervals,
so the actual knot spacing is `(K-1)*spacing_mm / max(1,K-3)`.
This mismatch was previously described as if it produced the requested spacing.

`grid.geometry: "legacy"` preserves it, including its historical origin convention.
`grid.geometry: "exact_spacing"` instead uses `mesh = max(1,K-1)` intervals and
`domain_length = mesh * spacing_mm`. Coefficient dimensions are `mesh + 3`.
The centered, oriented domain covers the image with requested padding. Exact mode
also accounts for a nonzero image-region start index when computing the center.
The additional coefficients change parameter count and optimization cost.

For a 32³ image with 2 mm voxels, border_knots=2, margin_mm=0:

| Requested mm | Geometry | Actual mm (xyz) | Mesh (xyz) | Coefficients (xyz) |
|---|---|---|---|---|
| 16 | legacy | 21.333333 | 6 | 9 |
| 16 | exact_spacing | 16 | 8 | 11 |
| 8 | legacy | 9.6 | 10 | 13 |
| 8 | exact_spacing | 8 | 12 | 15 |

Each table entry applies to all three axes. For unequal image extents, mesh and
legacy spacing can differ by axis. Native `LevelReport`, CLI reports and Python
`result.reports` expose `knot_spacing_mm`, `mesh_size`, `coefficient_size`.
Exact spacing alone does not guarantee nested grids: padding/domain length can
change with spacing. Use the validated initializer to transfer coefficients.

## Objective and units

For fixed reference-space samples x, displacement u(x), and F=I+du/dx, add

```
R = mean_x [ b(x) * sum_c,a,b (d²u_c / dx_a dx_b)²
           + r(x) / 4 * ||Fᵀ F - I||²_F ]
b(x) = bending * scalar_weight(x) * label_bending(x)
r(x) = rigidity * scalar_weight(x) * label_rigidity(x)
```

Displacements and x use mm; `bending` has units mm² and `rigidity` is dimensionless
relative to the image objective. No validated tissue property values are assumed.
Both global strengths default to zero. Missing scalar maps and unspecified labels
have multiplier 1; label 0 is not implicitly excluded. Set any background label's
multipliers to zero explicitly if desired. Weights are finite and nonnegative.
The denominator includes every quadrature sample, including zero-weight samples;
weights are not renormalized per tissue. Scaling all weights scales the energy.

The bending term includes both mixed Hessian entries. Cubic basis derivatives and
their coefficient derivatives are analytic, with 1/h and 1/h² factors. Evaluation
uses grid coordinates and orthonormal grid directions; the Hessian norm and strain
norm are invariant under the corresponding physical orthogonal change of basis.
Nonorthonormal grid directions are rejected. Parameter derivatives accumulate the
full local basis transpose. Neither displacement nor the image-metric derivative
is multiplied by tissue weights. The regularizer adds its own value and derivative;
combined metrics and their independent derivative weights are preserved. Use
`derivative_mode: 0`; adaptive derivative normalization is rejected when enabled.
An objective derivative is consistent only when the chosen image terms are also
configured with consistent derivatives.

Finite rigid translation and rotation have zero bending and strain energy. This
permits bone motion while penalizing stretching/shearing; it does not freeze bone
coefficients. Orthogonality also permits reflections, and this is not a topology
barrier or a diffeomorphic method. Inspect Jacobians independently.

Samples use the original fixed image geometry at every pyramid level, independent
of metric sampling/seed. Each axis strides by
`max(1, floor(sample_spacing_mm / fixed_voxel_spacing_mm))` voxels from the region
start. Thus effective quadrature spacing may be smaller than requested. This is a
sampled mean on a uniform physical lattice, not exact volume integration. Thin
regions can be missed; decrease spacing for them and validate densely. Cached
64-coefficient stencils are rebuilt per level and per run; memory is approximately
7 KiB per sample, so choose quadrature density deliberately for large domains.

## Priors and composition

Scalar weights use linear interpolation, segmentation uses nearest neighbor, each
in its own physical geometry. Input maps must cover all quadrature samples; missing
coverage fails explicitly. Smoothing tissue transitions is recommended when abrupt
changes are inappropriate: externally construct a smooth scalar property map.
Hard labels give piecewise material strengths without spatially differentiating the
labels, because weights are fixed reference-space priors.

The penalty applies to the current B-spline stage. An upstream rigid mapping
preserves both energy norms. Retaining a nonrigid upstream mapping would require
additional composition derivatives, so this combination fails explicitly. Absorb
upstream deformations with `initializer: "refine"`, and absorb nonrigid linear maps
with `initializer: "approximate"`. Multiple sequential regularized grids must use
these initializer modes rather than retaining unpenalized deformations. Fitting
introduces approximation error, reported separately in `result.fits`. No claim of
full composite regularization is made when the upstream map is nonrigid.

External calibrated ADC, tissue mechanics or pathology models can generate scalar
maps and label properties through the same interfaces. ADC is not a direct
measurement of stiffness. Tensor properties, direction-dependent penalties,
selective parameter activation, sliding discontinuities and FEM are not implemented.

## Interfaces

See [configuration example](../examples/config/tissue_regularization.json).
Paths are interpreted relative to the process working directory.

```bash
mplus register -c examples/config/tissue_regularization.json \
  fixed.nii.gz moving.nii.gz -t result.tfm
```

Use the same JSON dictionary with Nanobind/Python. For in-memory maps:

```python
result = mplus.register(fixed, moving, config,
                        regularization_weights=weight_image,
                        regularization_labels=fixed_segmentation)
print(result.reports)  # geometry, regularization energy/sample count, optimizer stop
```

Images can be `mplus.Image`, scalar SimpleITK images or NumPy arrays. Plain arrays
use identity geometry; give an image object for physical priors. Regularization
labels are independent of metric labels and require no moving segmentation. File
paths `weight_image` and `label_image` also work through Python; giving both a path
and an array for the same prior fails. In C++, use `Stage::regularization` and
`Registration::SetRegularizationWeights/Labels` or the paths in the settings.

Pyable forwards these priors without implementing another algorithm:

```python
warped, transform, result = moving.registerTo(
    fixed, backend="mplus", config=config, return_result=True,
    regularization_weights=weight_image,
    regularization_labels=fixed_segmentation)
```

Pyable accepts Imaginable or SimpleITK objects for these maps. Mplus remains optional.

## Bounded validation

`regularization_regression` checks geometry, anisotropic/oblique physical derivatives,
nonzero origin/region index, independent physical finite-difference energy,
coefficient/directional central differences at three step sizes, zero/near-zero
fields, tissue weights, finite rigid motion, stretch and negative-map rejection.

`examples/validation/tissue_phantom.py --output result.json` runs exactly two
registrations of one 24³, 2 mm phantom (off/on). Its fixed core follows a finite
rigid transform; surroundings deform smoothly. Independent dense validation reports
mapping error, core strain and motion, bending, Jacobians and runtime. Iteration and
evaluation limits, final objective and stop descriptions are retained. A budget stop
is not convergence. Process peak RSS in a shared Python process is cumulative and
cannot establish per-case memory cost. One run per condition makes no speed claim.
