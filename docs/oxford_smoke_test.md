# FT1025 Oxford CPU smoke test

The owner has completed `-02`. See the
[saved-result review](oxford_smoke_owner_review.md) before scheduling any new work.
All three stages were accepted, with improved guidance scores and no sampled
folding; iteration-cap, history-budget, display and accuracy limitations remain.
Do not rerun this completed registration for visual changes.

Updated 2026-12-27. The first owner attempt stopped during required ROI
initialization before the requested stages. The corrected **coarse-map refinement**
handoff is `build-v21-validation/oxford-ft1025-02`. Run:

```sh
/data/softwares/installations/miniconda/envs/able/bin/python /data/PROJECTS/registrationSuite/build-v21-validation/oxford-ft1025-02/run.py --execute
```

This is one new engineering test on the frozen 2 mm FT1025 pair, not a historical
Oxford pipeline replay or a full-resolution accuracy assessment. The cache has
36×76×76 fixed and 88×175×40 moving voxels, with matching label IDs 1 and 2.
The configuration starts from the frozen Oxford historical coarse transform,
then applies rigid and similarity corrections,
then a 30 mm B-spline with bending regularization. Image MI and label-distance
terms use consistent weights; guidance labels also support ROI safeguards.
These settings are a starting example, not parameters calibrated on this case.

The `-02` launcher verifies cached inputs, the historical transform and the
previous handoff's source/build/test fingerprints. All native sources match,
so it reuses the existing CPU-only ITK 5.4.8 build and its two passed regression
checks. It then validates and executes the new JSON. It neither uses the
older installed Python Mplus nor writes into the earlier validation build.
Registration including final outputs has a 15-minute cap. A handoff without
verified build reuse compiles with two jobs and a 30-minute cap, then runs the
two native regressions with 30-second caps.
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
- `summary.json`: identity, coarse-input and returned-map guidance Dice, finite
  sampled Jacobian statistics, attempted-quality reports and logged fallbacks.
  Completion is not automatic quality acceptance.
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
/data/softwares/installations/miniconda/envs/able/bin/python examples/validation/prepare_oxford_smoke.py --out build-v21-validation/oxford-ft1025-03
```

Preparation checks performed for `-02`: all selected cache and coarse-transform
fingerprints match; the frozen CPU CLI accepts the JSON dry run; Python syntax
parses; all 304 frozen-file fingerprints verify. No second registration launched.

## First owner attempt: initialization screening rejected

Preserve `oxford-ft1025-01` unchanged. Configure/build and both native regressions
passed; the registration process exited 1 after 0.165 s of launcher wall time
(GNU time reported 0.11 s), with peak RSS 35,712 KiB. The error was:

```text
required ROI initialization failed: no ROI candidate passed initialization overlap/surface/motion checks
```

No requested rigid/similarity/B-spline stage completed and no final maps were
written. History is interrupted and contains the initial identity checkpoint.
The CLI did not export the individual initializer attempts on this exception.

A read-only geometry review, without optimization, reproduces why the centroid
translation is rejected: its per-label Dice on the 8 mm screening grid is
0.5667/0.6374, but HD95 is 32/40 mm, exceeding the unchanged 30 mm criterion.
At the original 2 mm grid its Dice improves from identity's 0.0487/0.1653 to
0.5437/0.5846. Both labels exist, but only two label centroids cannot uniquely
constrain a full 3-D rotation. This does not establish that changing the threshold
or adding iterations would produce a suitable initializer.

The frozen historical coarse transform gives guidance Dice 0.6091/0.6609 without
reoptimizing it. It is a similarity map (scale approximately 0.999668), despite
the legacy filename `rigid.tfm`. The repeated composed stages preserve that full
upstream map. `-02` uses this explicit map through the existing precedence rule;
ROI fitting, checkpoint quality, folding rejection and rollback stay enabled.
This is a changed initialization contract, not successful from-scratch ROI
initialization or a relaxed quality threshold. Compare the returned result with
this coarse baseline, and do not count initializer-only fallback as a deformable
recovery pass. General ROI candidate diagnostics/refinement remain a separate task.
