# Native history and offline PNG replay

For live terminal output during a direct registration:

```sh
mplus register -c config.json --progress
mplus register -c config.json --progress-seconds 2
```

Progress is off by default; `--quiet` suppresses it. Updates go immediately to
stderr, including redirected logs, with direction, stage, zero-based level,
iteration when known, cached objective and elapsed seconds. Iteration/evaluation
updates are limited to one per second by default (minimum interval 0.05 seconds);
stage/level/attempt boundaries are always reported. Joint values belong to the
combined objective. VNL trial evaluations are labeled separately from accepted
steps; RSGD values describe the evaluation before its step. Unavailable values or
counters are explicit. This observer adds no objective calls, parameter snapshots,
warps or rendering. A long individual evaluation/setup can still be quiet until
the next native event; the cadence is not a watchdog or completion percentage.
C++ callers may set `Registration::SetProgressObserver`; this CLI presentation
option is not a scientific JSON setting or a Python/Pyable registration keyword.
PNG images and plots remain offline. Running binaries require no intervention;
the new flag is available after rebuilding the affected CLI.

History is off by default. Enable before registration:

```json
{"registration":{"debug":{"enabled":true,"directory":"workspace/runs/history-01",
 "maximum_frames":40,"maximum_bytes":268435456,"every_iterations":10,
 "motion_mm":1,"maximum_seconds":60,"snapshot_inputs":true}}}
```

The same JSON works through CLI/Nanobind/Pyable. Capture records bounded native
parameter/fixed-parameter hierarchies and cached diagnostics, not images. There is
no runtime debug warp, dense field/Jacobian export, compression, renderer, extra
objective evaluation or debug GPU work. Normal output and budgeted anatomical QC
remain part of registration. Off means no recorder/queue/writer allocation.

```sh
mplus-debug workspace/runs/history-01 --out workspace/runs/frames-01 \
  --direction all --orientation landscape --annotate --separate-windows --coefficient-heatmaps
python -m mplus.animate workspace/runs/frames-01 --output workspace/runs/movie.gif
```

`mplus-debug` is the native offline executable, also carried by the current wheel.
Use a new output directory: existing render indices cannot be overwritten. PNG
frames only; old BMP/NIfTI animation adapters were retired. Saved native histories
can be rendered without re-registering. Optional Pillow GIF animation consumes
rendered PNGs. Full-volume NIfTI/fields require explicit offline `--nifti --fields`.
The [viewer](../mplus_debug_viewer.html) opens a local rendered folder without upload.
The [configurator](../mplus_configurator.html) generates quoted commands.

Image/ROI/field panels remain separate. With ROIs: landscape is 2 rows ×3 columns,
portrait 3×2; without ROIs 2×2. Fixed/warped ROI fill and contour panels are separate
from deformation. Labels 1/2 fixed cyan/yellow, moving orange/green, same-label
overlap white, different labels magenta; other IDs purple/pink, not inferred anatomy.
B-spline panels show local control-node lattice (nearest lattice plane projected
onto the slice), not the complete composed displacement. Other types show a warped
regular grid. Use fields/probes for quantitative complete-map analysis.

`--axis 0|1|2`, optional `--slice-index`, common `--window LO HI` or independent
`--fixed-window` / `--moving-window` preserve consistent slices/intensity windows.
Original image geometry/pixel fingerprints must match; provide original
`--fixed --moving [--fixed-labels --moving-labels]` when references/snapshots are
missing. Input snapshots/hashes are one-time work and count toward budgets.

## Replay, cadence and resource scope

`mplus.history.v1` retains chronological IDs, repeated stage/directional IDs,
levels, accepted events, attempts, QC rejection/rollback and the exact returned
map. ITK native hierarchy/fixed parameters preserve composition. Intermediate SVF
records store velocity/grid/squaring/upstream state for replay through the same
integrator, not invented displacement. Final records retain complete returned
maps. Independent backward initialization is not an invented forward inverse.

Accepted LBFGSB/RSGD iteration events differ from objective evaluations. LBFGS/CG
may provide level boundaries only. Unknown matching objectives/gradients stay null;
no reporting evaluation fills the gap. `objective_at_returned_parameters` and
cached-parameter matching distinguish old optimizer values from returned-state
values. Saved times, missing observations and sampling cadence gaps remain explicit.

Offline outputs include parameter_analysis.json, trajectory.csv/trajectory.svg,
optional coefficient heatmaps and clean/annotated PNGs. Linear polar decomposition
flags reflections/degeneracy; compatible-lattice coefficient changes remain
separate from common physical-probe motion. SVF velocity is never labeled physical
displacement. Analysis uses cached diagnostics, not new image-objective calls.

Count/byte exhaustion marks missing checkpoints `replayable:false`; replay skips
with warnings rather than substituting the final map. `maximum_frames` limits
unique artifacts, with final directional capacity reserved. Three quarters of
`maximum_bytes` cover persisted artifacts, one quarter metadata; atomic manifest
replacement can temporarily add one metadata block. Filesystem overhead is external.
Optional metadata drops first; required loss marks history incomplete.

`asynchronous:true` remains opt-in: one joined bounded native writer, owned
immutable snapshots, serialized Mplus ITK/HDF5 I/O, default16 queued/in-flight
frames and33554432 charged bytes. Final paired records reserve capacity; optional
frames may coalesce/drop. Errors/lost required states mark incomplete. Flush/join
and drain complete before returning and overruns are reported. Charged bytes do
not include allocator/HDF5 scratch; the lock does not govern arbitrary external
ITK calls. The prior tiny matched fixture measured off/sync/async wall
0.219/0.508/0.578s with exact mapping/evaluation parity: **no async speed benefit
was established**. Do not promote it or render concurrently during optimization.
