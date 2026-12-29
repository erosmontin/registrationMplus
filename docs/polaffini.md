# Optional Polaffini interoperability

Mplus can import a **complete displacement export** from external
[Polaffini](https://github.com/CIG-UCL/polaffini), without adding that package to
normal Mplus installations. The native registration engine, defaults, CPU/GPU
placement and anatomical acceptance/rollback are unchanged. This is an external
initialization workflow, not an in-core polyrigid solver or an automatic profile.

## Verified version and representation

The focused interoperability check used Polaffini **0.0.1**, upstream revision
[`d242fcfc480708bcf44007dcec29a7ecc79bf6df`](https://github.com/CIG-UCL/polaffini/tree/d242fcfc480708bcf44007dcec29a7ecc79bf6df),
with its pinned NumPy 1.24.3, SciPy 1.12.0, SimpleITK 2.3.1 and nibabel 5.2.0.
It is separately licensed under [Apache 2.0](https://github.com/CIG-UCL/polaffini/blob/d242fcfc480708bcf44007dcec29a7ecc79bf6df/LICENSE.md).
No upstream implementation is vendored or linked into Mplus. Use an isolated
optional environment, retaining the upstream license and dependencies:

```sh
python -m venv .venv-polaffini
# Activate this environment, then install the matching Mplus wheel separately.
python -m pip install 'git+https://github.com/CIG-UCL/polaffini.git@d242fcfc480708bcf44007dcec29a7ecc79bf6df'
```

Use **`-ot`**, the complete displacement map on the reference segmentation grid.
`-ota` is only the affine component; `-otp` is an unintegrated stationary velocity
field. Neither is a complete displacement map. Upstream composes the affine with
its integrated velocity as **affine(exp(velocity)(x))**. The result maps reference
physical points to moving physical points, matching ITK pull resampling.
Coordinates are ITK/SimpleITK LPS, vector components are world x/y/z in millimetres;
do not flip vectors manually because the container is NIfTI.

## Prepare a native initialization

For suitable corresponding labels, an external command is:

```sh
polaffini -ms moving_labels.nii.gz -rs fixed_labels.nii.gz \
  -transfo rigid -transfo_bg rigid -ot initial_full.mha
python examples/polaffini_initialization.py \
  --fixed fixed.nii.gz --moving moving.nii.gz \
  --displacement initial_full.mha --out prepared_initialization
# Explicit owner execution, after reviewing import_report.json and config.json:
mplus register -c prepared_initialization/config.json
```

Preparation checks finite vectors, complete fixed-domain coverage, native/SimpleITK
point parity and sampled physical Jacobians. It does not run registration.
Conventions and completeness are caller declarations: an image header cannot
prove that a file was exported with `-ot` or identify a velocity field reliably.
An incorrect declaration is not made safe by import parity. The example keeps the
exact finite displacement map as upstream state and optimizes a residual B-spline;
it applies the initial map once. Normal native quality checks remain active.

For a regularized stage requiring absorption of a nonrigid upstream map, explicitly
request `--fit-grid-mm 30 --fit-tolerance-mm 0.5`. This uses the existing checked
Mplus spline fitter, records independent probe errors and sampled Jacobians, and
rejects excess error. These illustrative values are not validated accuracy
recommendations. Review native stage fit reports as well; an approximation is
never an exact inverse or topology guarantee. Configure optional priors explicitly.

The Python entry point is `mplus.external.load_polaffini_displacement`, with required
`representation="full_displacement"`, `point_direction="fixed_to_moving"`,
`coordinates="LPS"`, `units="mm"` declarations. It returns the native transform and
an import report. Its native HDF5 output works through `inputs.initial_transform`
in JSON/CLI and the existing Python/Pyable initial-transform argument. No new
registration schema or optimizer is introduced. Existing CLI transform inspect,
convert, invert and regrid operations remain available.

## Support and limitations

- A five-label 16³ example with rotated anisotropic geometry and nonzero origin
  verifies known translation, noncommuting affine/SVF order, a tiny supported
  inverse, complete HDF5/displacement import and image/label resampling parity.
  These are interoperability checks, not recovery on patient anatomy.
- Upstream polyrigid estimation uses a **3D Delaunay triangulation** of label
  centroids. It needs enough noncoplanar corresponding labels; fewer than four
  or a rank-deficient centroid cloud cannot support that triangulation. The tiny
  two-label check raises `QhullError`. Two whole-bone labels are therefore
  **unsuitable for the pinned polyrigid method**. Mplus ROI-derived initialization
  remains available. Local translation is a different explicit upstream method;
  it is not silently substituted, and no artificial label splitting is performed.
- Complete finite fields must cover the original fixed domain. NIfTI header
  rounding can put a boundary outside a field exported from different geometry;
  use an exact-geometry MetaImage export or correct matching grids. Import rejects
  uncovered domains rather than clamping, cropping or inventing displacement.
- Reverse maps, affine-only/velocity inputs, nonfinite fields and failed sampled
  Jacobians reject. Use a supported inverse and independently validate its domain
  and round-trip error; never negate arbitrary spline/displacement coefficients.
- Guidance labels are not independent accuracy labels. Neither polyrigid blending,
  later spline refinement nor positive sampled Jacobians guarantee exact bone
  rigidity or global invertibility. Quality, runtime and memory on real images
  remain owner validation. The optional Dixon comparison is ineligible with the
  existing two labels and does not block the Mplus release.

Please cite the upstream Polaffini methods listed in its repository, including
Legouhy et al., *POLAFFINI: Efficient feature-based polyaffine initialization for
improved non-linear image registration*, IPMI 2023, and the upstream polyaffine
framework references. See [validation](validation.md) for remaining release gates.
