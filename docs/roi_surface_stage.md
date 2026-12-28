# Optional ROI surface stage

The R1–R5 continuation adds global rigid/similarity output, typed per-label maps
and an opt-in anatomical workflow. See [current contracts and limits](v21_completion.md).
The fitting controls below apply to B-spline output; global outputs use surface
alignment controls only. Earlier preparation status below is historical.

The experimental `method: "roi_surface"` stage returns one B-spline map for later
registration stages. It uses paired label boundaries to propose local alignment
before image-based refinement. Implementation is shared by the native CLI and
Nanobind API; the HTML configurator provides a dedicated stage editor. Optimized
build/package integration and full stage recovery checks remain owner validation
gates. No patient run or speed improvement is established.

An explicit pipeline can be:

```text
accepted rigid/similarity map → ROI surfaces → image B-spline 30 mm → image B-spline 15 mm
```

It can also refine an accepted deformable map. Repeated surface/B-spline stages
use the usual accepted-map handoff. Linear stages must still precede deformable
stages. The first version supports independent forward CPU surface processing;
paired/bidirectional and joint symmetric surface registration are rejected.
Other image stages may use supported CPU/GPU placement under `auto`/`hybrid`.
An explicit all-CUDA request is rejected for the surface stage.

## Method and safeguards

ITK label contours provide boundary voxel centres in physical millimeters; there
is no triangle mesh or finite-element material model. Deterministic subsampling
bounds each label's point count. Matching positive IDs identify corresponding
pieces; ICP estimates point correspondence separately within each label, using
ITK k-d trees and the ITK rigid landmark solver. The accepted map seeds all fixed
points. A centroid translation is tried first and retained only if it improves
the sampled nearest-surface RMS. Trimmed nearest-neighbor rigid fits then refine
each piece, subject to distance, motion and rotation limits. This is local ICP,
so large rotations, partial surfaces and symmetric shapes can remain ambiguous.

The existing native least-squares fitter converts the resulting per-piece target
positions into one B-spline. Soft anchors outside nonzero fixed ROIs encourage
retaining the upstream map. The whole fitted map replaces the upstream map once;
later `initializer: "approximate"` B-spline stages absorb it without applying it
twice. Coefficient damping and anchors do not enforce exact bone rigidity,
exterior preservation, topology or anatomical joint constraints. This is not a
diffeomorphic polyrigid implementation. The representation is only as detailed
as the input segmentation grid.

CLI/Python resolution requires `deformation_quality.enabled`, `reject` and
`rollback` to be true. Existing ROI/Jacobian checks assess the candidate and retain
the last acceptable map on rejection. Surface motion, correspondence and fit
failures have a classified rollback reason; an explicit
`continue_after_rejection` allows a later image stage to try that accepted map.
Missing-data errors and unexpected failures are not silently treated as QC passes.
Typed low-level C++ callers should use `PairRegistration` and the same safeguards;
calling the geometric fitter alone produces an unchecked candidate.

`on_missing: "skip"` skips the whole stage for absent paired ROIs or required
labels, preserving the upstream map exactly. It does not hide malformed geometry,
insufficient surface/inlier support, excessive motion or poor fitting. Required
tissue checks elsewhere in the configuration still require their ROIs. A skipped
stage is reported as skipped, even if its unchanged map passes native QC.

## Inputs and actual defaults

Set `transform: "bspline"`, `method: "roi_surface"`, then use `roi_surface` options:

| Option | Default | Meaning / selection guidance |
| --- | --- | --- |
| `labels` | `[]` | Empty requires equal nonempty label sets; otherwise specify corresponding positive int16 IDs. At most 16 labels in each guidance image. Remap atlas/patient bone IDs consistently first. |
| `on_missing` | `error` | `error` for required guidance; `skip` for an optional stage with a usable upstream map. |
| `points_per_label` | 256 | Deterministic maximum per label/image, 12–1024. Increase for surface coverage; more points increase fitting cost. |
| `iterations` | 20 | Maximum rigid ICP iterations per label, 1–100; separate from image optimizer iterations. |
| `maximum_distance_mm` | 20 | Correspondence gate after seeding, in world mm. Too small can remove necessary inliers. |
| `trim_fraction` | 0.8 | Closest fraction retained for each fit, 0.25–1. At least 12 nondegenerate inlier pairs must remain after trimming. |
| `maximum_motion_mm` | 20 | Bound on sampled per-piece rigid correction relative to the accepted map. This is not a bound on every point of the final fitted field. |
| `maximum_rotation_degrees` | 30 | Bound on the correction rotation of each piece; not a joint constraint. |
| `motion_tolerance_mm` | 0.05 | Stop ICP when maximum sampled change between fitted rigid maps falls below this value. Heuristic, not anatomical acceptance. |
| `anchor_grid` | 7 | 7 positions per axis; nonzero ROI positions omitted. Range 3–9. More anchors encourage retaining the upstream map away from surfaces, with a possible fit tradeoff. |
| `fit_damping` | 0.001 | Positive coefficient damping relative to the fit system diagonal; not bending regularization. |
| `fit_iterations` | 200 | Maximum coefficient solver iterations per component, 1–1000. Inspect reported fit residuals. |
| `maximum_fit_error_mm` | 5 | Reject a candidate whose maximum surface/anchor residual exceeds this bound. |

The output grid defaults to exact 30 mm spacing, one border knot and zero margin.
A conservative 100000-control-point preallocation bound and 300000-parameter fit
bound reject excessively fine grids. Surface/fit iteration caps and point counts
are finite; no new global time/RAM scheduler is introduced. Image metrics,
optimizers, convergence controls, pyramid levels, initializer mode and bending
regularization are deliberately rejected as unused keys on this stage. Put them
on subsequent image stages. Calibration probes and cohort `--retry-sampling`
orchestration currently reject surface-containing pipelines; surface processing
has its own bounded controls. Existing frozen sampling-retry batches are unchanged.

## JSON, HTML and Python

Start with `examples/config/roi_surface_bspline.json`. Replace its image/ROI/map
paths and review label IDs and quality thresholds. It is a saved-map continuation,
not a claim that unaligned data can always skip global initialization. The
example has no patient-specific paths and does not modify historical results.

The configurator's **Add stage → ROI surface alignment → B-spline** exposes the
options above and enables the rollback flags. The **Registration method** select
on B-spline stages switches between image registration and surface alignment;
switching creates that method's defaults. Import/export retains the method and
its controls. Missing-ROI policy and grid geometry are selects with actual values,
and every input has a description and native default. Existing Linux/PowerShell
commands and Python examples export the same JSON.

After rebuilding the matching Python extension:

```python
import mplus

surface = mplus.roi_surface_stage(label_ids=[1, 2], grid_spacing_mm=30)
config = {
    "backend": "cpu",
    "registration": {
        "deformation_quality": {"enabled": True, "reject": True, "rollback": True}
    },
    "stages": [surface],  # append your image B-spline stages here
}
result = mplus.register(fixed, moving, config,
                        fixed_labels=fixed_rois, moving_labels=moving_rois,
                        initial=accepted_map)
```

The helper returns an ordinary dictionary; the native resolver supplies defaults
and validates it. The existing Pyable `backend="mplus"` path forwards the same
configuration through `mplus.register`; optional Pyable end-to-end acceptance is
not established by the native/NumPy tests. `explain_config` describes the surface
method without claiming image-optimizer stopping support.

CLI logs include a structured `roi_surface:` record. Python level reports include
`roi_surface`, and debug history records the candidate/map metadata. These show
surface point counts, each local rigid fit, RMS before/after, motion, rotation and
global coefficient-fit errors. `status: "candidate"` means fitting completed;
native QC and returned checkpoint determine acceptance. Stage fit error/ROI scores
are guidance measurements, not independent accuracy evidence.

## Validation and speed comparison

The focused geometric check covers anisotropic rotated physical geometry, map
direction, existing-map initialization, paired labels, missing data and motion
bounds. An added opposite-motion case checks actual nonrigid fitting. The stage
test adds schema round trips, unsupported/unused controls, quality prerequisites,
skip and accepted-map handoff, rejection rollback and continuation. Python checks
cover native resolution, in-memory ROIs and structured reports; a browser check
covers the editor and actual defaults. Full optimized integration remains pending.

The frozen owner handoff is `build-v21-validation/roi-surface-01`. Run:

```sh
/data/softwares/installations/miniconda/envs/able/bin/python /data/PROJECTS/registrationSuite/build-v21-validation/roi-surface-01/run.py --execute
```

It builds only matching CPU CLI/extension and the two affected tests, then runs
bounded native/Python/default-parity checks, reusing the matching passed browser
check (or running it if no matching local evidence exists). Sources, runner, environment
and dependency configuration are fingerprinted. Logs/status and artifact hashes
permit reuse of completed checks; failed/incomplete logs remain preserved and
require a new output directory. No installation or patient job is included.

Before adopting it for the cohort, compare from the same saved accepted map:
existing image-only refinement versus surfaces plus identical image refinement.
Include surface construction/fitting, image optimization, evaluations, peak memory,
QC/fallback and returned-map quality in total cost. Reuse completed baselines when
source/config provenance matches. A tiny translation pass cannot establish a
patient speedup. Keep all old results and review one affected hip before preparing
a broader data comparison.

Reuse references: [ITK landmark initializer](https://docs.itk.org/projects/doxygen/en/stable/classitk_1_1LandmarkBasedTransformInitializer.html),
[ITK points locator](https://docs.itk.org/projects/doxygen/en/stable/classitk_1_1PointsLocator.html),
and [ITK label contours](https://docs.itk.org/projects/doxygen/en/stable/classitk_1_1LabelContourImageFilter.html).
