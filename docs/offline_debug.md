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
use linear interpolation. `--direction forward|backward|all` selects chronology.

BMP layout and the annotation font reuse the historical branch 1.3 design:
fixed / registered above checkerboard / registered with green deformation grid.
Clean numbered BMPs remain separate from optional annotated BMPs and text sidecars.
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
Artifact bytes exclude the JSON manifest and filesystem allocation overhead.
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

ITK must provide BMP, transform-HDF5 and requested image IO modules. The Python-only
wheel does not bundle this standalone executable; install the native visualization
component separately. Tiny targeted evidence is in
[the validation record](validation/v21_offline_history.json). That fixture measured
~47.5 ms total recording overhead and 213,074 artifact bytes; BMP replay of 30 events
took 0.277 s. These single tiny timings are not patient-scale performance claims.
