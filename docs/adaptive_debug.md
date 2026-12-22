# Adaptive registration snapshots

Historical branch1.3 generated registration snapshots in
`src/includes/registrationUtils.h::IterationSnapshotObserver`. The shared v2.1 path
restores these artifacts without its legacy CLI coupling. Enable with the same JSON
in native CLI, Nanobind or Pyable:

```json
{"registration":{"debug":{"enabled":true,"directory":"debug/run-001",
 "maximum_frames":24,"every_iterations":10,"spacing_mm":4,"motion_mm":1,
 "objective_improvement":0,"maximum_seconds":60,"grid_mm":10}}}
```

Use a fresh output directory. `index.json` records events, accepted iteration counts,
physical motion since the last frame, objective when available, stage and level.
Frames include warped intensity, nearest-neighbor labels when supplied, physical
millimeter displacement vectors, sampled Jacobians and a deformed grid as NIfTI.
Reference fixed images are saved once. Geometry is retained; snapshot spacing is
never finer than the input and the global frame budget reserves termination frames.
The animation utility requires optional Pillow and SimpleITK:

```sh
python -m mplus.animate debug/run-001 --output debug/run-001.gif --fps 4
```

The GIF shows orthogonal index planes, grid lines and labels1/2. The NIfTI artifacts
retain physical geometry; GIF planes preserve spacing-based aspect ratios within
letterboxed panels. Inspect native images for quantitative geometry or other labels.

Triggers cover initialization/termination, multiresolution boundaries and accepted
optimizer iterations. Motion uses at most approximately512 deterministic physical
probes, preferring nonzero fixed ROI labels. Time/objective/motion thresholds are
checked at accepted events, not by a background timer; a long objective evaluation
can exceed the requested interval. Setting a threshold to0 disables that trigger.
ITK LBFGSB NEW_X and RSGD completed steps count as accepted iterations; line-search
function/gradient events do not. ITK's legacy LBFGS supplies only cost-evaluation
events, so that optimizer has level/start/end snapshots rather than invented
accepted-iteration events. RSGD's value precedes its accepted step: its iteration
objective is recorded as unavailable, not associated with the wrong parameters.

Debug callbacks clone accepted parameters and composed transforms. SVF visualization
integrates a separate local trace rather than mutating the objective's tape. No extra
objective calls or random sampling occur. CPU rendering can slow enabled runs; use
coarse resolution and a small frame budget. Disabled mode creates no writer or image
buffers. Output failures are reported to stderr and disable further frames; they do
not alter or abort the optimization. Invalid configuration or reused directories
fail before optimization. A debug snapshot is not an accepted anatomical checkpoint
or topology proof; intermediate frames can show invalid deformation trajectories.

The current native path now records replayable history instead of producing debug
images during registration. See [offline history and mplus-debug](offline_debug.md).
The older live snapshot layout above documents previously generated artifacts;
the GIF utility continues to accept them. New images are rendered offline.
