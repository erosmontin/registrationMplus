# Offline registration history and `mplus-debug`

Registration now records lightweight native transformation state. It does **not**
warp debug images/labels, construct grids, export dense Jacobians/displacements or
compress/render debug images in optimizer callbacks. Normal final outputs, metric
work and anatomical acceptance checks remain in registration.

Enable the existing JSON option:

```json
{"registration":{"debug":{"enabled":true,"directory":"history-001",
 "maximum_frames":40,"maximum_bytes":268435456,"every_iterations":10,
 "motion_mm":1,"maximum_seconds":60,"snapshot_inputs":true}}}
```

The same configuration works through CLI, Nanobind and Pyable. Debugging remains
off by default. `snapshot_inputs` is optional: it stores each original input once,
uncompressed, during recorder setup. Otherwise provide source references or supply
the exact original images to playback. Geometry and native component fingerprints
are always recorded once. Fingerprints detect accidental provenance mismatches;
they are not security signatures. Input snapshots count toward the artifact budget.

```sh
mplus-debug history-001 --out frames-001 --spacing-mm 1 --annotate
# For in-memory inputs recorded without snapshots:
mplus-debug history-001 --out frames-002 --fixed fixed.nii.gz --moving moving.nii.gz
# Full volumes/fields are deliberately explicit offline work:
mplus-debug history-001 --out frames-003 --nifti --fields
python -m mplus.animate frames-001 --output registration.gif
```

`mplus-debug` is an installed native executable with no Python or Pyable runtime
requirement. GIF generation uses the existing optional Pillow utility. Existing
NIfTI snapshot directories remain supported by that utility. `--axis 0|1|2`
selects a central physical image plane (default axial image axes); planes and fixed
intensity windows remain constant across stages. `--window LO HI` overrides the
window. Rendering normally resamples only the requested thin slice from the
original moving image. Labels use nearest-neighbor interpolation; intensity images
use linear interpolation. `--direction forward|backward|all` selects chronology. With `--slice-index N`,
select an integer image index along the selected axis instead of the central slice.
The index is interpreted in the reference image for each direction and must be in
range for every direction being rendered. For images with different dimensions,
leave it unspecified or render each direction separately.

When either recorded ROI is available, two additional panels are shown below the
four image panels: a filled fixed/warped ROI comparison and both ROI contours on
the registered image. Fixed labels 1/2 are cyan/yellow, warped labels 1/2 are
orange/green, coincident same-label pixels are white, and different-label overlaps
are magenta; other positive labels use purple/pink. `--no-roi-panels` disables the
extra row. `--roi-contours` explicitly requests it and warns if inputs are missing.
Inputs must match recorded geometry and pixel fingerprints.

B-spline checkpoints show the local B-spline lattice in green, evaluated at its
control-node positions as in the historical renderer. The nearest lattice plane is
projected onto the selected image plane; it is not an exact slice through the 3D lattice.
The lattice is the local
B-spline component of a composite transform, not the full composed displacement
field. A dim yellow border marks the image extent. A 30 mm display margin (capped
at half the image dimension) leaves room for nodes beyond the image; nodes outside
the margin are clipped. Other checkpoints show an antialiased regular warped grid.
The rendered index records `deformation_view` per frame. These views are qualitative;
use `--fields` to export the full composed displacement and sampled Jacobian.

The [configurator](../mplus_configurator.html) has a **Debug images and registration
history** panel. Enable history before running registration, choose a new history
directory, then use the generated renderer and optional GIF commands. Open
[the local debug viewer](../mplus_debug_viewer.html) and choose the rendered frames
folder to filter and play images with their stage/event information. Rendering
choices are page-local and are not saved in registration JSON. The native executable
must be rebuilt and available in `PATH` for the new renderer options; the Python-only
wheel does not include it. Use a new frames directory for each render because the
renderer refuses to overwrite an existing output index. The viewer and GIF utility
also read BMP frames from previous renderings.

Panel styling and annotation font reuse the historical branch 1.3 design:
fixed / registered above checkerboard / registered with green deformation grid.
Use `--orientation landscape` for 2 rows × 3 columns with ROIs, or
`--orientation portrait` for 3 rows × 2 columns. Without ROI panels both use 2 × 2. Clean numbered PNGs remain separate from optional annotated PNGs and text sidecars.
Optional warped NIfTI, nearest-neighbor labels, displacement fields and sampled
Jacobian maps are computed only by this executable. Jacobians are numerical samples,
not proof of global topology.

## Replay and provenance

`index.json` has schema `mplus.history.v1`. Global chronological IDs and per-direction
stage IDs distinguish repeated transform families/names and resolution transitions.
A checkpoint file contains the full composed fixed-to-moving map, not just its
latest residual. ITK native HDF5 stores parameters, fixed parameters, centers and
B-spline geometry. Composition is explicit: last-added transforms act first.
Unchanged native states share one immutable file. File fingerprints are checked at
playback. Input references are independently validated against geometry/pixel content;
use `--fixed-labels` and `--moving-labels` to supply missing corresponding labels.

SVF intermediate states store upstream composition plus native velocity B-spline
coefficients, the exact integration grid and squaring count. Playback uses the same
velocity support arithmetic and scaling/squaring implementation. Registration does
not reintegrate velocity for debug snapshots. Final states store the returned native
composed displacement map. SVF motion triggers are therefore unavailable at intermediate
velocity checkpoints; iteration, elapsed-time and boundary triggers remain. This is
explicit in metadata; velocity displacement is never mislabeled as anatomical motion.

Accepted iteration events come from native LBFGSB/RSGD events, not cost evaluations.
LBFGS/CG can provide level boundaries only. Null `accepted_iteration` marks boundaries.
RSGD objective values are unknown when the optimizer has not provided a matching
value; no extra metric call is made to fill them. Level reports retain their historical
`value` field and now expose `objective_at_returned_parameters`. History leaves
boundary/termination objectives null unless the native cached position and value
match the returned state (or an existing joint objective evaluation establishes it).
A rejected final trial is not mislabeled as the returned map's objective. Available scalar metric diagnostics
and effective weights/cosines are copied only when they match that checkpoint.
Backend and optimizer metadata distinguish actual placement from pre-initialization.

Rollback/rejected-stage events retain distinct maps. The termination checkpoint is
the actual returned accepted transformation. Backward initialization is the first
available complete directional state, not an invented inverse of the forward map.
`completed`, `incomplete` and `interrupted` histories are distinguished. Atomic
checkpoint/manifest renames avoid claiming partial files as valid replay states.

`maximum_frames` limits unique checkpoint files; chronology can contain additional
boundary records sharing those files. One final file per direction is reserved.
When a count/byte budget cannot preserve a new state, its event explicitly says
`replayable:false`; playback skips it with a warning, never substitutes the final
map. Increase budgets before a future run when a complete history is essential.
The current writer reserves one quarter of `maximum_bytes` for bounded JSON
metadata and the remainder for artifacts. Atomic manifest replacement may
transiently add one manifest block; filesystem allocation overhead is external.
Optional metadata records drop before essential ones, with truncation counts;
required loss marks incomplete. See [current contracts](v21_completion.md).

Optional `asynchronous: true` uses one bounded native-state writer, with
`maximum_queued_frames` (default 16) and `maximum_queued_bytes` (default 33554432).
It remains opt-in. Selection precedes owned capture, final directional records
reserve capacity, and flush/join completes before registration returns. No runtime
image renderer or GPU job is launched. Queue peaks, gaps, capture/writer/drain time
and incompleteness are reported. Mplus ITK/HDF5 transform I/O is serialized.

Standalone `mplus-debug` always adds offline `parameter_analysis.json`,
`trajectory.csv` and `trajectory.svg`; `--coefficient-heatmaps` adds optional
native lattice maps. SVF velocity and physical displacement remain distinct;
coefficient changes compare only compatible lattices. Common original-domain
physical probes span stages. Actual saved times and missing/gapped observations
remain explicit. Cached convergence/metric/weight diagnostics are retained; no
new objective or gradient evaluations are performed.
Recorder active timing excludes manifest flushing; on/off registration wall
time captures total recorder overhead. Source-volume copies occur only at setup.

Full-volume field checkpoints can still cost significant I/O. Input hashing and
optional snapshots are O(input voxels) once; native checkpoint capture is O(transform
parameters) plus bounded physical probes. No general negligible-enabled-overhead
claim is made. Disabled execution keeps the existing branch-only path.

Build/install just the standalone executable (no Pyable or Python package needed):

```sh
cmake --build build-v21-cpu-gate --target mplus-debug -j1
cmake --install build-v21-cpu-gate --prefix "$HOME/.local" --component visualization
```

ITK must provide PNG, transform-HDF5 and requested image IO modules. The Python-only
wheel does not bundle this standalone executable; install the native visualization
component separately. Tiny targeted evidence is in
[the validation record](validation/v21_offline_history.json). That fixture measured
~47.5 ms total recording overhead and 213,074 artifact bytes; BMP replay of 30 events
took 0.277 s. These single tiny timings are not patient-scale performance claims.

## Focused workflow check

After building the native CLI and renderer, this optional local test uses tiny
synthetic images and requires NumPy and SimpleITK:

```sh
python3 src/test/debug_renderer_workflow_test.py -v
```

It checks both directions, contour colors, explicit slice selection, legacy
rendering, missing ROIs, output-overwrite protection and input fingerprint
validation. Set `MPLUS_BINARY` and `MPLUS_DEBUG_BINARY` to use other builds.
The optional browser workflow test covers the configurator, quoted debug commands
and local viewer (requires Chromium; set `MPLUS_CHROME` if needed):

```sh
python3 src/test/configurator_browser_test.py -v
```
