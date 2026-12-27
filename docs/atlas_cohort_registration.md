# Atlas water-only registration to patients and controls

The original cohort has now completed. For an additional B-spline without
repeating its earlier stages, use the
[cached fine-only continuation](cached_cohort_refinement.md). Original processing
completed for 130 hips, but 24 cached baselines need review before local refinement.

For the optional final 15 mm stage and a fine-only continuation of the completed
Oxford result, see [coarse-to-fine refinement](bspline_fine_refinement.md).
The existing `atlas_to_dixon_2mm_v1` batch is unchanged. The new four-stage batch
is `runs/atlas_to_dixon_2mm_grid15_v2`; do not run both on the same subjects merely
to update configuration, and do not repeat already completed stages unnecessarily.

`run_atlas_cohort.py` prepares an owner-run batch using the native Mplus CLI.
It registers the atlas `wo.nii` to each selected Dixon subject's `data/wo.nii`,
separately for left and right hips. Defaults target
`/data/MYDATA/CARTILAGE_HIP/images` and `/data/MYDATA/fulldixon-images`.

The prepared local batch is `runs/atlas_to_dixon_2mm_v1`: 65 subject/session
folders (10 controls, 55 patient sessions), 130 hip jobs, no missing-file blocks.
No real registration was launched by the agent. Inspect `inventory.csv` or
`report.html` in that directory. Counts describe discovery, not image/ROI validity
or completed registration.

Run one subject first:

```sh
/data/softwares/installations/miniconda/envs/able/bin/python /data/PROJECTS/registrationSuite/runs/atlas_to_dixon_2mm_v1/run.py --execute --subjects C-1
```

Run/resume all prepared patient and control jobs with:

```sh
/data/softwares/installations/miniconda/envs/able/bin/python /data/PROJECTS/registrationSuite/runs/atlas_to_dixon_2mm_v1/run.py --execute
```

Completed jobs skip only after input/output hashes match. Jobs run sequentially
under one batch lock. Failures/interrupted attempts are preserved and skipped,
not silently restarted. Unattempted jobs remain available on resume. A changed
input, template, binary or output requires review and an explicitly new batch;
never overwrite a completed registration just to regenerate a report.
Linux/WSL process control is required for locking and process-tree timeouts.

## Registration and anatomy

The default path is ROI-aware automatic initialization → rigid correction →
similarity correction → 30 mm B-spline, with consistent MI/label-distance weights,
bending regularization, sampled folding/mapping checks, ROI regression protection
and rollback/continuation. It uses fresh initialization; it does not reuse the
Oxford transform or assume that Oxford's 7.6-second timing transfers to this cohort.
An optional `--initial-transform-pattern` accepts existing per-hip coarse maps.
There is no automatic segmentation or segmentation-model download.

Images are oriented to LPS and split at the image's x-index midpoint, matching the
existing bilateral workflow. Left is the higher-x half, right the lower-x half.
This assumes bilateral coverage with the pelvis centred in the acquisition.
Review unusual/unilateral acquisitions; a nonempty ROI is not proof of correct
laterality. Missing/disappearing required labels fail clearly. Physical headers
are retained, and ROI maps resample with nearest-neighbour interpolation.

Patient ROI IDs are 1 acetabulum / 2 femur. Atlas `combinedL/R` uses 1 acetabular
cartilage / 2 femur / 3 femoral cartilage / 4 acetabulum. Bone guidance explicitly
maps atlas 4 → 1 and 2 → 2; cartilage is excluded from the bone objective. Final
propagation retains all four original atlas IDs. Guidance scores are not held-out
accuracy. Label preservation in the tests is a pipeline check, not recovery evidence.

Working images default to 2 mm, with physical-centre-preserving downsampling and
intensity anti-aliasing; an axis already coarser is not upsampled. Optimization
uses two pyramid levels (working shrink factors 2 and 1). Native outputs are then
resampled using the final physical map on each subject's LPS-oriented native
half-volume grid. These are separate L/R products, not a merged bilateral volume.

## Files and reports

Each `<subject>_<L|R>/` contains:

- `config.json`, `resolved_config.json`, `inputs_sha256.json`: exact settings and input provenance.
- `worker.log` and `registration.log`: preprocessing/error details, native stops,
  fallback/quality reports and GNU time resources when available.
- `transform.h5`: patient/fixed physical point → atlas/moving physical point, mm.
  This is the resampling map for moving atlas data on the patient grid.
- `registered_working.nii.gz`, `registered_bones_working.nii.gz`,
  `atlas_labels_working.nii.gz`, `jacobian_working.nii.gz`: working-grid products.
- `registered_native.nii.gz`, `atlas_labels_native.nii.gz`: native patient
  half-volume products, unless `--no-native-outputs` was chosen.
- `summary.json`, `report.html`, `overlays.png`: returned checkpoint, guidance
  scores, sampled Jacobians, iteration-cap observations and image/ROI review.
  Fixed and registered images use separate display windows; data is unchanged.
- `completed.json`: successful artifact and input fingerprints.

Root `status.json` and searchable `report.html` track the cohort. Processing
completion does not automatically accept accuracy, convergence or useful
deformation; distinguish a final B-spline from a returned initializer/linear
fallback. Native tissue surface/strain bounds remain permissive unless explicitly
configured. Sampled positive Jacobians do not guarantee topology or bone rigidity.

## Prepare a different batch

From the repository root:

```sh
# One finer-resolution patient, both hips; prepare only.
python run_atlas_cohort.py --subjects P08-1 --spacing-mm 1 --out runs/atlas_P08_1mm

# Add a 15 mm B-spline after the default 30 mm stage (prepare only).
python run_atlas_cohort.py --fine-grid-mm 15 --out runs/atlas_coarse_fine

# Controls only, right hip, longer B-spline budget.
python run_atlas_cohort.py --group controls --sides R --bspline-iterations 40 --bspline-evaluations 100 --out runs/atlas_controls_R

# Expert stages/metrics/optimizers/quality exported from the existing HTML editor.
python run_atlas_cohort.py --config my_config.json --out runs/atlas_expert
```

With `--config`, the supplied stage and registration settings take precedence over
the built-in stage flags. The wrapper assigns per-job inputs, outputs, threads,
seed and private debug directory. Shared additional channels and subject-specific
initial inputs in that template are rejected rather than applied to the wrong
subject. Use `--initial-transform-pattern '/results/{subject}/out{side}.tfm'`
for explicit per-hip coarse maps. The copied default executable is CPU-only;
another backend requires a matching executable and its own validation.

Common defaults:

| Option | Default | Meaning |
| --- | ---: | --- |
| `--spacing-mm` | 2 | Working spacing floor, mm; native outputs retained |
| `--grid-mm` | 30 | B-spline physical knot spacing, mm |
| `--fine-grid-mm` | disabled | Optional final grid, e.g. 15 mm; must be smaller than the coarse grid |
| `--fine-iterations` / `--fine-evaluations` | 20 / 60 | Fine stage caps; runs only at the finest working image level |
| `--sampling` | 0.1 | MI/label sample fraction, with minimum 2,000 samples |
| `--label-weight` | 0.2 | Label-distance contribution relative to MI weight 1 |
| `--bending` | 500 | Existing bending penalty strength, not a calibrated tissue stiffness |
| `--linear-iterations` | 20 | Per-level rigid/similarity iteration cap |
| `--bspline-iterations` / `--bspline-evaluations` | 15 / 45 | Per-level B-spline caps; not convergence criteria |
| `--threads` / `--seed` | 4 / 42 | Native thread request and repeatable sampling seed |
| `--timeout-seconds` | 900 | Entire hip worker, including image preparation, native outputs and report |
| `--history` | off | Optional bounded checkpoints, separate from always-created final report |

Use `--help` for input-root, image/ROI relative paths and atlas-path overrides.
Preparation captures file sizes/mtimes without reading every cohort volume.
Each owner-run worker hashes all its raw inputs before processing and verifies
them afterwards. The runner, native executable and every job config are frozen
at preparation. No environment packages are installed or changed.

## Validation and environment

Five geometry/configuration checks pass. One additional tiny synthetic native
identity workflow passes: exact four-label native propagation, verified resume
without a second registration, and rejection after accepted transform corruption.
No real cohort quality/speed acceptance follows from these checks.
The 130 real configs prepare successfully, one representative JSON dry run passes,
and all 133 frozen-file hashes plus the manifest seal match. No build or patient
registration was launched during preparation.

Prepared on Linux host `46and2`, using the `able` interpreter (Python 3.10.20),
SimpleITK 2.5.5, NumPy 2.2.6 and Matplotlib 3.10.9. The copied Mplus CPU binary
reports 2.1.0.dev0 with ITK 5.4.8 and is the artifact already built/tested in the
Oxford handoff. Exact executable, platform and dependency versions are recorded
in the private batch manifest. Hostname is not a verified physical laptop model.
