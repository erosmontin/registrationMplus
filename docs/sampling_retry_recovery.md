# Bounded B-spline retries with denser sampling

Implemented 2026-12-27 in `run_atlas_cohort.py`. Sampling recovery is opt-in:
after a completed native B-spline attempt fails its quality checks, restart that
stage from its accepted starting map with more metric samples. With the current
10% baseline, `--retry-sampling .25 .5 1` gives at most four attempts:
10% → 25% → 50% → 100%. Stop at the first accepted attempt. If all attempts fail,
return the last acceptable map; a nonrigid result is never forced through QC.

## Prepared cached cohort

Use the new frozen batch `runs/atlas_cached_sampling_retry_v4`. It inherits the
completed `atlas_to_dixon_2mm_v1` maps, per-hip objectives and safeguards. The old
batches and results are intact. No real registration was launched during preparation.

Run a subject first:

```sh
/data/softwares/installations/miniconda/envs/able/bin/python /data/PROJECTS/registrationSuite/runs/atlas_cached_sampling_retry_v4/run.py --execute --subjects C-1
```

Run/resume the eligible jobs:

```sh
/data/softwares/installations/miniconda/envs/able/bin/python /data/PROJECTS/registrationSuite/runs/atlas_cached_sampling_retry_v4/run.py --execute
```

There are 110 eligible hips and 20 held because at least one guidance-label Dice
is below 0.1. Of the eligible jobs, 106 continue directly to the 15 mm stage.
Four returned an earlier checkpoint in the parent batch; these first try the
parent's 30 mm B-spline at 25%, then 50% and 100% on rejection, before the 15 mm
stage. This avoids repeating the original failed 10% coarse attempt. One further
earlier-map case remains held for zero overlap. Held jobs keep the overall batch
in a review-required state, which can produce a nonzero exit even when eligible
jobs complete. More sampling does not correct wrong labels, geometry or coverage.

The 15 mm stage starts at the parent's configured 10% sampling and retries at
25%, 50% and 100% only on rejection. If the coarse recovery exhausts its attempts,
later stages run only when the inherited `continue_after_rejection` permits it.
Both stages use the original atlas and the accepted physical map. The native
`approximate` initializer fits that whole map onto the new coefficient grid;
this is an approximation, not exact knot insertion or double application.

## What changes on a retry

Only positive sampling fractions of active sampled metric components increase.
Metric weights, derivative weights, regularization, random seed, backend,
iteration/evaluation caps and quality thresholds stay unchanged. Each attempt
uses a fresh native process, restarting optimizer state. Retries use the stage's
accepted input map, never a rejected candidate. Once a stage is accepted, its
returned map seeds the next stage. A rejected later stage cannot discard an
earlier accepted B-spline in favor of an older pipeline map.

Sampled components are MI, NMI, MSE, label, Dice, Huber, Charbonnier, LNCC, MIND,
ANTS neighborhood correlation and joint-histogram MI. Dense NGF, NC, GD and
landmark terms are unchanged. Fully sampled components do not create duplicate
configured profiles. `minimum_samples` and masks can make two different configured
fractions yield the same actual sample count; those plateaus are not deduplicated.
100% means all eligible samples after native masking/selection rules, not every
voxel irrespective of masks. Objective values at different sampling densities
are not directly comparable acceptance scores; native QC decides acceptance.

Only a successful native exit with explicit stage QC rejection triggers a retry.
Unexpected process/configuration failures or missing QC/map evidence stop the
worker. For a stage without an explicit initial transform, a rejected first
attempt must provide a native-accepted initialization checkpoint before retrying.

All attempts share the existing outer per-hip process-tree deadline: 900 seconds
in this prepared batch, including preprocessing, exports and plots. Each attempt
retains its own iteration/evaluation limits; the finite attempt count bounds their
sum. History/frame/storage limits remain per native attempt. There is no new
shared evaluation counter, RAM cap or global history-byte budget. Dense sampling
can increase time and memory substantially; it is not a speed or recovery guarantee.

## Configuration and audit

Prepare another batch without executing:

```sh
python run_atlas_cohort.py --refine-cached runs/atlas_to_dixon_2mm_v1 --fine-grid-mm 15 --retry-sampling .25 .5 1 --include-cached-fallbacks --history --out runs/my_sampling_recovery
```

`--retry-sampling` takes at most three finite, strictly increasing fractions in
`(0,1]`, and defaults off. A target below an existing fraction never lowers it.
`--include-cached-fallbacks` explicitly permits earlier-map parents; the overlap
screen remains active. Use `--subjects`, `--group` or `--sides` for affected cases
when another child refinement has already completed successfully.

This is currently a cohort-wrapper feature, using native-resolved configurations
and the existing CLI. It requires enabled rejection/rollback with pipeline
checkpoints and independent forward registration. Bidirectional/symmetric,
inverse generation, SVF, ROI-surface stages and landmark-file initialization are rejected. It is not
a new native JSON key, direct Nanobind optimizer API or HTML retry control.
The shared native policy/UI/API integration remains on the roadmap.

Every attempt saves its config, native log, returned map, optional history and
QC evidence under `attempts/stage_XX_attempt_YY/`. `attempts/index.json` records
sampling changes, accepted starting-map hashes, native QC, runtime, acceptance,
exhaustion and returned checkpoint. The per-hip HTML report shows an attempt table
beside the existing before/after ROI and image comparison. Completion hashes cover
all attempt artifacts; resume verifies them. `accepted_new_bspline` denotes an
accepted B-spline stage, not proof of a useful nonidentity deformation or held-out
anatomical accuracy. Review the maps and ROI alignment before accepting results.

Focused deterministic checks cover same-map retries, stop-on-acceptance,
exhaustion, dense-profile deduplication, fatal errors and earlier accepted-stage
preservation. A tiny native identity workflow checks output promotion, four-label
propagation, audit, cached continuation, resume and corruption handling. These
checks do not establish patient recovery. Structured evidence is in
`validation/v21_sampling_retry_recovery.json`.
