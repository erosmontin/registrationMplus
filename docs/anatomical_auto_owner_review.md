# Anatomical automatic owner results and Dixon follow-up

All 24 frozen files in `v21-anatomical-auto-01` match their manifest. Four owner
jobs finished as processes; the automatic image-only job produced no acceptable
configuration. No registration was repeated during this review.

| Saved result | Mapping RMS mm | Sampled fold fraction | Returned map |
|---|---:|---:|---|
| ROI-initialized B-spline | 0.53636 | 0 | two-level B-spline |
| Image-initialized B-spline | 0.61958 | 0 | two-level B-spline |
| Automatic ROI | 0.78756 | 0 | ROI initializer after rollback |
| Automatic image | unavailable | unavailable | no acceptable configuration |

The first two entries are **final registrations**, not measurements of the
initializers alone. Their 13.43% relative difference is specific to this synthetic
phantom and their ROI availability/QC differs. Both ran the same 12 mm B-spline
and two levels; both hit iteration caps. Automatic ROI used a similarity then
30 mm B-spline at one shrink-4 screening level. The ROI and image comparisons
therefore do not isolate initialization or demonstrate a general ROI advantage.

The automatic initializer used physical ROI centroid translation. Its fixed saved
transformation gives 0.7875597401 mm RMS on the identical known-flow evaluation
region and matches the returned map exactly (maximum difference 0 mm). The first
similarity stage reduced guidance-label Dice from 0.92593/0.90000 to
0.66981/0.56667. ROI-score protection rejected that stage and explicitly rolled
back to initialization; B-spline was not reached. Guidance labels and hard Dice
are coarse measurements, not independent mapping truth. Both non-automatic final
ROI Dice values were unchanged at the sampling resolution despite different
mapping errors. Positive sampled Jacobians alone do not prove recovery or topology.

All candidates reused the same saved initializer path/hash. `requested_screen`
was the only acceptable automatic ROI probe (score 0.91009); selecting it was
consistent with the recorded ranking policy. `correlation_native_screen` and
`requested_refine` failed before producing usable results. The image-only candidate
failed with the identical error: `regularization: absorb nonrigid linear upstream
with initializer=approximate first`. The automatic profile incorrectly combined a
scaled similarity, regularization and a residual B-spline initializer. It is a
confirmed compatibility defect, not a missing report or a quality pass.

Commit `e800383` changes only the automatic profile to the existing `approximate`
initializer; explicit user defaults remain unchanged. A targeted 8³ test composed a
1.05-scale similarity and regularized B-spline and reached that stage; the finite
profile test verified the setting. An initial test assertion looked for `transform`
in a report that uses `stage`; the recorded corrected assertion passes. This fixes
the known error but does not establish automatic recovery or prove the former
image-only workload will pass all subsequent quality checks. It requires owner
validation. Successful jobs were not rerun.

## Prepared Dixon comparison

```sh
/data/PROJECTS/mplus-regression/runs/handoffs/v21-dixon-anatomical-final-01/run.sh
```

This frozen, resumable owner batch uses the original full-resolution C-5/C-6 water
images and their ROIs, with 21 verified files/input fingerprints, pinned to source
`75ce82b`. Three matched CPU multilevel similarity + regularized B-spline pipelines
compare image initialization, ROI initialization, and ROI-guided metric/rollback;
the fourth runs the bounded balanced ROI autoconfigurator (900-second calibration
budget). Each outer job has a 3600-second deadline. Guided scores use the same
bone ROIs for guidance and evaluation and are not independent accuracy; label 1 is
acetabulum and label 2 femur. These settings are a limited practical comparison,
not a tuned or validated clinical protocol.

Each finished map is resampled once onto the original fixed grid; results include
per-bone Dice, ASSD, HD95 and Jacobians, full-domain Jacobians/folding, optimizer
termination and fallbacks, registration and total runtime, process peak RSS, and
sampled process VRAM where available. Comparison JSON/CSV, resolved configs,
logs and maps are retained. The three direct jobs record bounded offline history
and render BMP/GIF animation separately. Calibration disables history while probing:
its selected map receives a clearly labeled offline fixed/warped blink GIF, not a
fabricated optimizer animation. Automatic registration time is calibration time;
selected coarse maps may not be full-resolution optimized. CPU-only execution is
expected; unavailable VRAM samples are null, not zero measurements. Sampled VRAM
is a lower bound and excludes child processes.

Completed outputs are skipped on resume; a saved direct transform without a
complete report is retained without repeating registration. No patient run was
launched while preparing this handoff. Final installed builds, full suites and
owner assessment remain release gates. Preserve inherited approximate metric
derivatives, experimental CUDA NGF, partial GPU coverage, SVF and sampled-
Jacobian limitations. No merge, tag or publication was performed.
