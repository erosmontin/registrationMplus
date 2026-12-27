# Optional finer B-spline stage

The owner has now completed the original 130-job cohort. Use the new
[cached-only cohort continuation](cached_cohort_refinement.md) for these subjects;
the full four-stage example below is for new registrations. The cached batch
adds only the fine stage and preserves all previous outputs.

Updated 2026-12-27. Owner requested finer local refinement after the existing
30 mm B-spline. Added optional `--fine-grid-mm 15` to the cohort builder, with
20 iterations / 60 evaluations and a single finest-working-image level by
default. Existing explicit/default three-stage requests and frozen batches stay
unchanged. The finer grid adds flexibility, not evidence of improved accuracy.

The sequence becomes ROI-aware initialization → rigid → similarity → 30 mm
B-spline → 15 mm B-spline. The final stage retains the preceding metric weights,
sampling, regularization and registration quality policy. It uses the native
`initializer: "approximate"` to fit the whole last accepted map onto the fine
grid before optimizing. This also supports an accepted scaled-linear fallback
when the coarse stage was rejected. It does not apply the coarse deformation
twice or weaken the fold/ROI guards. Fitting is an approximation, not exact knot
insertion; inspect the native initialization-fit RMS and returned checkpoint.

The same stage JSON works through the existing HTML editor, CLI and Python API.
Import `examples/config/atlas_coarse_to_fine.json` in the HTML to inspect/edit
both grids. For Python pass its configuration through the existing `mplus.register`
API with the case's paired image/label inputs. No new native transform, optimizer
or package installation is introduced here.

## Test only the new stage on the completed Oxford result

A frozen fine-only continuation is prepared at
`build-v21-validation/oxford-ft1025-fine15-03`. It consumes the fingerprint-verified
saved `oxford-ft1025-02/result/transform.h5` and the identical frozen 2 mm pair.
It reuses the previously built CPU executable and passed native gates; it does
not rerun initialization, rigid, similarity or the 30 mm optimization.

```sh
/data/softwares/installations/miniconda/envs/able/bin/python /data/PROJECTS/registrationSuite/build-v21-validation/oxford-ft1025-fine15-03/run.py --execute
```

This attempt has its own 15-minute registration deadline, maps, logs, history and
three-axis native PNGs. `summary.json` retains the older `coarse_input_map` field
name for compatibility; in this continuation that baseline is the **previous
accepted 30 mm B-spline** (Dice 0.666566 / 0.719997), not the historical coarse
similarity. Compare the returned map against it. Inspect fallback and caps: a
returned prior map is a successful safeguard, not accepted fine improvement.

Preparation checks pass: all 308 frozen-file fingerprints, the one-stage/parent
map selection and the native CLI JSON dry run. No registration launched.
Native build reuse requires identical CMake/native files and binary fingerprints.
Python-only tests under `src/test` are excluded from compilation-input equality
for these explicitly Python-OFF native targets; they are not evidence that a
native implementation changed or needs rebuilding.

## Cohort configuration

A new full four-stage batch is prepared for the same 65 subjects / 130 hips:
`runs/atlas_to_dixon_2mm_grid15_v2`. All 133 frozen-file hashes and the representative
schema dry run pass; no worker has been launched by the agent. Choose a subject
whose full new pipeline has not already run:

```sh
/data/softwares/installations/miniconda/envs/able/bin/python /data/PROJECTS/registrationSuite/runs/atlas_to_dixon_2mm_grid15_v2/run.py --execute --subjects C-1
```

Remove the subject filter only after reviewing the affected result. Keep any old
running/completed batch intact; a new batch does not reuse its job completion
markers. If subjects already completed, prepare a fine-only expert configuration
with their corresponding maps using `--initial-transform-pattern` instead of
repeating the full pipeline. That path requires explicit correct per-hip map
associations; do not reuse the Oxford map for Dixon patients.

For future batches:

```sh
python run_atlas_cohort.py --fine-grid-mm 15 --out runs/my_coarse_fine_batch
# Use finer working images as well when a separate higher-resolution evaluation is needed:
python run_atlas_cohort.py --fine-grid-mm 15 --spacing-mm 1 --out runs/my_1mm_coarse_fine_batch
```

With `--config`, add the final stage in that JSON instead; combining an expert
template with the automatic fine-stage flag rejects rather than silently ignoring
the requested stage. Fine grid/iteration/evaluation flags configure the built-in
template. Grid spacing is in physical mm; it is distinct from image spacing.
The prepared runs remain at 2 mm, so a denser grid cannot restore image information
discarded by downsampling. Native final-output resampling also does not add such
information to the optimization. A finer grid may cost more and overfit anatomy;
retain unchanged acceptance checks and assess it using the saved baseline.

The targeted builder check passes: the coarse pipeline and global safeguards
remain equal, fine-stage metrics/priors are independently copied, stage names
are unique and only the intended grid/level/budgets change. Existing tiny native
registration/propagation checks retain their earlier scope; no new recovery,
speed, full-resolution, topology or release acceptance is claimed.
