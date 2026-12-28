# Automatic calibration, datasets and transform I/O

## Single pair

`mplus auto FIXED MOVING --output NEW_DIR --seconds 60 [--profile fast|balanced|accurate]`
uses the existing finite native planner and isolated Python workers. Optional
`--fixed-labels` / `--moving-labels` enable ROI-first initialization. `--config`
retains expert settings. `mplus calibrate ...` produces settings/report/selected map
without the automatic workflow's final image export. CLI uses `MPLUS_PYTHON` when
set; wheel entry points set it to their own interpreter.

The deadline includes initializer, bounded candidates and one refinement;
setup/cleanup overrun is reported. Candidate count is at most 3, refinement at most
1. Fixed attempt/evaluation reservations prevent workers/retries from multiplying
a global budget. CPU/GPU parity and benefit screens are additional acceptance
requirements, not substitutes for anatomy. QC rejection precedes ranking. Failed
line searches and unsupported paths do not rank as successful registration.

`resolved_config.json`/selected configuration, original geometry/input hashes,
actual initial transform, guidance/fallback reasons, per-attempt stop/QC/backend,
resource scope and exact selected map remain reusable. The automatic command
reuses that map without re-optimizing successful work; its full output grid does
not imply full-resolution optimization. It distinguishes accepted deformable
stage from linear/fallback-only, and clinical usefulness stays an owner judgment.

Use a new output path, then `--resume` for the same immutable request. Build/workflow,
input, config and output hashes reject false resume. Completed matching jobs do
not restart; interrupted/failed scientific work is retained for inspection. No
owner-job monitoring is performed by the development agent. Process control
requires POSIX/WSL; the native planner remains available independently.

## Dataset profile mode

```sh
mplus calibrate dataset manifest.json --output workspace/runs/dataset-01
# Same immutable request:
mplus calibrate dataset manifest.json --output workspace/runs/dataset-01 --resume
```

Explicit manifest, no automatic cohort discovery:

```json
{"schema":"mplus.dataset.v1",
 "budget":{"seconds":120,"per_job_seconds":30,"memory_mb":1024,
           "maximum_attempts":256,"maximum_evaluations":10000},
 "profiles":[{"name":"balanced","config":{"preset":"similarity+bspline"}}],
 "cases":[
  {"id":"train01","subject":"person01","split":"calibration",
   "fixed":"train_fixed.nii.gz","moving":"train_moving.nii.gz"},
  {"id":"held01","subject":"person02","split":"held_out",
   "fixed":"held_fixed.nii.gz","moving":"held_moving.nii.gz"}]}
```

At most 16 explicit cases and 3 profiles. Paired optional guiding `fixed_labels` /
`moving_labels` stay distinct from `evaluation_fixed_labels` /
`evaluation_moving_labels`. Evaluation masks require explicit positive unique
`evaluation_labels` IDs, the same IDs for comparable cases; exact duplicates of
guiding masks reject. Separate supplied labels do not by themselves prove blinded
independent annotation. Explicit subject groups and exact pair fingerprints prevent
known split leakage; distinct IDs alone do not prove distinct subjects.

Each profile/case uses the same single-pair calibrator with fixed worker quotas,
finite screening/refinement, cached compatible native initializer and a portable
resolved profile. Case-specific inputs/prior files are not published as reusable
settings. Different scientific phases/resolved profiles across cases reject as
incomparable. Guiding ROI quality remains separate from explicitly supplied
native evaluation ROI QC. Missing/undefined/failed cases are counted, never averaged
away. Every training case must qualify; ranking prioritizes accepted deformable
count, comparable quality then measured cost. Held-out cases run once after
selection and never tune the profile. No held-out cases means no held-out accuracy
evidence. Larger scientific calibration is optional owner/application work, not
an agent-run experiment or a distributed registration solver.

## External maps

```sh
mplus transform inspect input.h5 --direction fixed-to-moving
mplus transform convert input.tfm --output converted.h5 --direction fixed-to-moving
mplus transform apply moving.nii.gz -r fixed.nii.gz -t converted.h5 -o warped.nii.gz
mplus transform regrid input.h5 --reference fixed.nii.gz --grid-mm 30 \
  --tolerance-mm 0.1 --output regridded.h5 --direction fixed-to-moving
mplus transform compose outer.h5 inner.h5 -t composed.h5
mplus transform invert input.h5 --source fixed.nii.gz -r moving.nii.gz -t inverse.h5
```

ITK HDF5/text compatible rigid/similarity/affine/B-spline/composite maps and physical
displacement fields use existing native readers/writers. File contents do not
establish units/direction; inspect reports the caller declaration. Only physical
millimetres are supported, with no inferred unit conversion. Conversion/regrid
require explicit direction/output and refuse existing output files. Preserve exact
maps on ordinary format conversion; explicit regrid uses the shared coefficient
fitter and reference domain. Bounds: ≤1 million parameters and ≤50000 finite-field
fit sites; independent interior/corner probes measure fit RMS/max and sampled
positive Jacobians. Excessive tolerance error/coverage/folding fails. Sampled
checks are not global topology/inverse guarantees. ITK applies last-added component
first. Do not reinterpret arbitrary ANTs/elastix conventions or SVF velocity files
without a verified adapter; dense displacement is not velocity.

For paired registrations, saved backward/inverse maps and separate backward
original-grid image/label exports are retained. GPU screening compares physical
probes in both directions; an absent paired observation cannot pass. Final image
exports are separately timed work after the calibration-worker deadline.
