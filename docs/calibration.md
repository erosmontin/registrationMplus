# Bounded automatic calibration

Calibration is an explicit owner-initiated workflow, never enabled by registration
defaults. Its bounded native planner is available as `mplus::CalibrationPlan` and
Nanobind `_mplus.calibration_plan`. File-based C++ applications can call
`mplus::CalibrateFiles(fixed, moving, config, output, options, python, fixedROI, movingROI, resume)`
to reuse the same coordinator and return its structured report. Python coordinates isolated evaluations of the
same native `PairRegistration` objective/QC; it contains no second registration
algorithm. Install optional SimpleITK (`pip install '.[calibration]'`).

```sh
mplus calibrate fixed.nii.gz moving.nii.gz --output runs/calibration-001 \
  --config settings.json --seconds 120 --fixed-labels fixed_roi.nii.gz \
  --moving-labels moving_roi.nii.gz
# Resume completed/pending work without repeating successful jobs:
mplus calibrate fixed.nii.gz moving.nii.gz --output runs/calibration-001 \
  --config settings.json --seconds 120 --fixed-labels fixed_roi.nii.gz \
  --moving-labels moving_roi.nii.gz --resume
```

The native CLI delegates orchestration to `python -m mplus.calibration`. Set
`MPLUS_PYTHON` to the interpreter containing the same Mplus package when needed.
CPU-only C++ registration and the native planning API do not require Python.
The full workflow currently uses POSIX process groups, `/proc` RSS sampling and file
locks; its tested platform is Linux. No Windows/HPC portability validation claimed.

```python
report = mplus.calibrate(fixed, moving, config, output="runs/calibration-001",
                         seconds=120, fixed_labels=fixed_roi, moving_labels=moving_roi)
# Pyable:
report = moving.calibrateTo(fixed, config=config, output="runs/calibration-002",
                            seconds=120, labels=moving_roi, other_labels=fixed_roi)
```

`config.calibration` optionally sets `budget_seconds`, `memory_limit_mb`,
`maximum_candidates` (1..3) and `maximum_refinements` (0..1). These are workflow
options; ordinary `register` does not silently launch calibration. Runtime hardware
reports include CPU threads, available RAM and CUDA device/free VRAM/capabilities
when available, without assuming a particular GPU architecture.

With no expert stages/preset, calibration expands a named `fast`, `balanced`
(default) or `accurate` profile through native `AutomaticCalibrationConfig`.
These names denote resource presets, not validated accuracy rankings. Defaults are
30/60/120 seconds and at most 1/2/3 profiles. Each uses the existing similarity +
B-spline sequence, consistent composition, fixed stratified sampling, physical
linear parameter scales, exact-spacing grid and bending regularization. Finite
alternatives compare MI/LBFGSB, NC/native RSGD and fixed-balanced MI+NC with stronger
bending, subject to the candidate cap and compatibility checks. Explicit expert
stages/preset retain their existing behavior; `calibration.automatic: true` opts
an expert configuration into the named workflow. Explicit overrides win.

Existing expert profiles remain the requested configuration, a smoother alternative
and an optional linear alternative. Screening uses shrink4/Gaussian2mm; at most one
accepted profile is promoted through shrink2/Gaussian1mm to the original grid.
Optimizer iteration/evaluation budgets are explicit in each saved configuration.
Quality is evaluated on the same original reference geometry in all phases;
ROI surface statistics are not compared across different evaluation grids.

For the simple automatic workflow, `backend:auto` remains CPU and does not spend
the time budget on speculative GPU probes. Explicit CPU/CUDA/hybrid choices and
actual placement remain supported. In the existing expert workflow only, on compatible GPU builds/hardware,
a bounded CUDA probe can replace the second screening profile when eligible
B-spline MI/NMI/MSE work exists. Experimental NGF and SVF are excluded from this
probe. Automatic GPU selection requires an acceptable CPU reference, final sampled
mapping discrepancy≤1e-5mm and at least5% lower measured native registration+QC
time on this same screening workload. One observation is not a general speed claim
or a persistent automatic backend preference. Refined profiles remain CPU until
matching fine-resolution evidence exists. Explicit CUDA requests retain actual
placement/failure reports. GPU caps are conservative per-context limits, not global
VRAM reservations; owner hardware remains responsible for aggregate feasibility.

Every candidate must pass native quality control before ranking. Failed SVF guards,
folding, compression/strain thresholds and missing tissues are rejected,
even if Dice is high. A rejected attempt can explicitly return the last/best accepted
checkpoint: calibration assesses that exact returned map, separately from all
rejected attempts. Actual optimizer failures reject when configured; iteration caps
are reported as caps, never convergence. Global calibration gates use minimum sampled Jacobian≥0.1 and
mean Green strain≤1 and mapped foreground/domain coverage≥0.5, retaining stricter
supplied criteria. A failed CPU reference skips the CUDA probe entirely. Existing per-tissue owner
criteria are preserved. With ROIs but no supplied criteria, the saved permissive
screening policy uses Dice≥0.1, HD95≤30mm, ASSD≤10mm, warped/native volume0.5..2,
normalized shape change≤0.5, min Jacobian0.1, zero sampled folds and mean strain≤1.
**These are transparent heuristics, not clinically validated tissue thresholds.**
Empty/absent configured tissues fail. Users should supply tissue-appropriate policy.

Acceptable candidates are ranked using equal-tissue mean overlap, surface error,
shape/volume change and strain. Runtime and RAM enforce budgets; they do not alter the quality ranking. Without ROIs, a squared NCC
proxy on a common anti-aliased ~4mm grid supplements deformation plausibility;
ROI measures are explicitly unavailable. Undefined/constant-image proxies without
ROIs are rejected. This proxy may be misleading across
modalities and provides no clinical accuracy guarantee. Calibration may return
`no_acceptable_configuration`; it never fabricates a successful setting or relaxes
criteria until a result passes. A selected coarse configuration remains coarse in
`selected_config.json`; it is not described as a validated full-resolution solution.

Workers have hard execution deadlines and sampled RSS limits, covering native
initialization, optimization and QC. Setup/file hashing/materialization and process
cleanup can overrun the total budget; overrun is reported separately. The memory
limit applies to worker RSS, not all parent/host processes or aggregate VRAM. Native
and sampled RSS are retained; GPU counters cover owned metric buffers. Unexpected
worker errors are retained with logs and rejected, not hidden as optimizer failures.

`plan.json`, immutable per-job configs, input/build/workflow SHA256 fingerprints,
`status.json`, per-job results/logs, transformations, `quality_report.json` and
`selected_config.json` support review and resumption. Changed inputs/build/settings
are refused on resume; completed jobs are not repeated. Primary arrays are staged
once as private NIfTI inputs; additional channels currently use config file paths.
External initial transforms/priors/channels are fingerprinted before each worker.
No patient data are written into the source repository. Preserve the run directory.
Short tests cover planner bounds, stricter owner criteria, rejection-first ranking,
CPU/GPU probe rejection, provenance/resumption and actual deadline/RSS watchdogs.
Registration quality/performance of calibration is reserved for the owner handoff.

Recovered completed workers are reused after coordinator interruption. An orphaned
transformation without its complete evaluation report is retained and rejected;
it is never silently registered again. Selected JSON contains actual staged input/ROI
paths and cleared output paths, so it can be reused by the CLI without placeholder
array names or accidental overwrite of earlier outputs. Keep staged inputs together
with that JSON.

Final interoperability options (off by default): `consider_optimizers` and
`consider_balancing` prioritize finite alternative profiles inside the existing
maximum-three-candidate and time/memory caps. They never start a Cartesian search.
Native optimizer failures/precision failures reject a candidate; evaluation caps
are reported separately. See the [compatibility and audit](metric_optimizer_interoperability.md).

## Simple anatomical workflow

```sh
mplus calibrate fixed.nii.gz moving.nii.gz --profile balanced --seconds 60 \
  --fixed-labels fixed_roi.nii.gz --moving-labels moving_roi.nii.gz \
  --output runs/anatomical-001
# Repeat the identical command with --resume to reuse completed work.
```

```python
import mplus
report = mplus.calibrate(fixed, moving, output="runs/anatomical-001",
    seconds=60, profile="balanced", fixed_labels=fixed_roi, moving_labels=moving_roi)
# Existing Pyable interface, same native implementation:
report = moving.calibrateTo(fixed, output="runs/anatomical-002", seconds=60,
    config={"calibration": {"profile": "balanced"}},
    labels=moving_roi, other_labels=fixed_roi)
```

ROI-first selection runs once in a deadline/RSS-controlled worker on the original
physical image geometry, then saves the initializer and normalized guidance with
SHA256 fingerprints. Every screening/refinement candidate reuses that initializer;
ROI preparation is not repeated at each scale. Missing/unusable guidance reports an
image fallback, unless explicitly requested label metrics/tissue criteria require
valid guidance. Owner tissue thresholds override permissive screening defaults.
For anatomical automatic candidates the optional best-ROI-score rollback policy is
saved explicitly. Normal explicit `register` defaults are unchanged.

`selected_config.json` is the exact winning probe configuration, including its
actual coarse levels, initial-transform and guidance references. `selected_transform`
is the already computed accepted map; reuse it to avoid repeating registration.
Running the selected JSON launches another registration and is not included in the
calibration budget. Retain the whole directory: the JSON is replayable, not a
standalone bundle. Native CLI and Python/Pyable registration load its label paths;
array arguments take precedence. Optional offline history continues through the
normal registration/debug controls and captures initialization and rollback events.

The tiny 8³ CPU workflow completed in 1.1085 seconds and matched a known translation
to 8.9e-16 mm. This checks orchestration, not patient recovery, resource scaling or
clinical quality. Real-image acceptance, installed packaging and final release
remain owner gates. Automatic frozen anatomical sampling/stopping remain excluded.

Native C++ uses the same profiles and coordinator:

```cpp
auto configuration = mplus::AutomaticCalibrationConfig("balanced");
mplus::CalibrationOptions limits;
limits.budgetSeconds = 60;
auto report = mplus::CalibrateFiles("fixed.nii.gz", "moving.nii.gz",
    configuration, "runs/anatomical-cpp-001", limits, "python3",
    "fixed_roi.nii.gz", "moving_roi.nii.gz");
```

The Python executable must contain the matching installed Mplus package. Native
`CalibrationPlan` is available without launching evaluations; `CalibrateFiles`
launches the explicitly requested bounded workflow. See the
[integration review and owner command](anatomical_workflow_integration.md).

## Release stabilization checks (2026-12-27)

A successful candidate must have its saved transform as well as an acceptable
quality report. Workers record the transform SHA256; recovery and selection refuse
missing or changed accepted maps. Explicit Dice guidance requires usable primary
ROIs just as label-distance guidance does. Candidate/refinement counts must be
integers; fractional values are rejected instead of truncated. Initializer probes
do not implement landmark-file initialization: use an expert configuration with
`registration.initialization.strategy: "legacy"` for that existing path.

Mapping parity probes evaluate the same flattened reference-grid locations directly
instead of allocating a complete displacement field and discarding most entries.
The legacy float-component rounding of saved probes is retained. One synthetic
56 × 52 × 48 B-spline comparison gave identical saved probe values: 139,776 dense
sites versus 512 direct samples. The export/sampling step took 0.08549 s versus
0.00139 s in that observation. These are component timings, not whole-registration
speed or process-memory claims.

The HTML configurator now downloads a separate `mplus_calibration.json`, generates
the Linux/WSL command and a Python example, and distinguishes automatic profiles
from expert stage comparison. Keep the whole results directory. See
[the release completion checklist](pre_release_completion.md) for current package,
interface evidence and remaining validation.
