# FT1025 Oxford CPU smoke test

Prepared 2026-12-27 at `build-v21-validation/oxford-ft1025-01`. No build or
registration was launched during preparation. Use this after other validation
jobs finish:

```sh
/data/softwares/installations/miniconda/envs/able/bin/python /data/PROJECTS/registrationSuite/build-v21-validation/oxford-ft1025-01/run.py --execute
```

This is one new engineering test on the frozen 2 mm FT1025 pair, not a historical
Oxford pipeline replay or a full-resolution accuracy assessment. The cache has
36×76×76 fixed and 88×175×40 moving voxels, with matching label IDs 1 and 2.
The configuration uses ROI initialization, rigid and similarity corrections,
then a 30 mm B-spline with bending regularization. Image MI and label-distance
terms use consistent weights; guidance labels also support ROI safeguards.
These settings are a starting example, not parameters calibrated on this case.

The launcher verifies the cached input hashes, builds a private frozen source
copy with CPU-only ITK 5.4.8, runs the targeted linear-handoff and anatomical
safeguard regressions, then validates and executes the JSON. It neither uses the
older installed Python Mplus nor writes into the earlier validation build.
Compilation uses two jobs with a 30-minute cap; registration including final
outputs has a 15-minute cap. Regression executables have 30-second caps.
Dependencies are read from the existing system/ITK installation; nothing is
installed into the environment. Python QC uses the existing NumPy/SimpleITK.

The handoff freezes source/config/runner/input fingerprints independently of the
older `stage-safeguards-02` manifest discrepancy. Its recorded git commit identifies
the base checkout; the explicit frozen-file hashes identify the files actually
used. The compiled binaries receive separate output fingerprints. This new test
does not repair or validate the provenance of the earlier batch.

Inspect these paths inside the handoff directory:

- `status.json` and individual job logs: current step, completion, timing and errors.
- `registration.log`: optimizer stops, execution and `/usr/bin/time -v` resources.
- `summary.json`: identity-versus-returned-map guidance Dice and finite sampled
  Jacobian statistics. Completion is not automatic quality acceptance.
- `result/warped.nii.gz`, `warped_labels.nii.gz`, `transform.h5`, `jacobian.nii.gz`:
  returned map artifacts. A successful process can return a safeguarded fallback.
- `result/history/index.json`: checkpoint/event history for returned-state review.
- `result/frames_axis0`, `frames_axis1`, `frames_axis2`: annotated and clean PNG
  panels with separate ROI comparisons, at each axis's central slice. Use the
  repository's `mplus_debug_viewer.html` to open one rendered folder.

ROI scores are fitting-guidance measures, not independent ground truth. Sampled
Jacobian checks do not prove global invertibility. Review the actual returned
checkpoint and fallback reasons before describing the result as a useful
deformable registration. This test does not include the planned PRR, articulated
or Polaffini providers, an optimizer sweep, symmetric registration or CUDA.

The same command skips verified completed jobs. A failed/interrupted registration
is preserved and cannot silently rerun; review it before preparing another test.
Preparation refuses an existing output directory. A later source change requires
a new handoff, for example:

```sh
/data/softwares/installations/miniconda/envs/able/bin/python examples/validation/prepare_oxford_smoke.py --out build-v21-validation/oxford-ft1025-02
```

Preparation checks performed: all four selected cache fingerprints match; the
existing CPU CLI accepts the JSON dry run; Python syntax parses; all 296 frozen
file fingerprints verify. These are preparation checks, not execution evidence.
