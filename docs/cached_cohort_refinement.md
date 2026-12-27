# Fine-only B-spline from cached cohort results

The later opt-in [sampling recovery batch](sampling_retry_recovery.md) adds denser
retries after native QC rejection. Its `atlas_cached_sampling_retry_v4` handoff
has 110 eligible / 20 held hips and coarse recovery for four earlier-map cases.
The v3 batch documented below remains frozen with its original fine-only behavior.

Prepared 2026-12-27 following the owner's request to add refinement using the
cached registrations. The original `atlas_to_dixon_2mm_v1` completed all 130 hip
jobs. This does not mean all 130 produced acceptable deformable alignment:
125 returned the final B-spline, one rigid, two similarity and two initialization.
58 jobs contain at least one fallback record; that is distinct from the five
whose **returned** map is an earlier checkpoint. Twenty jobs have at least one
guidance Dice below 0.1. Surface mismatch/initialization still needs review in
some cases, even though the saved summaries report finite positive grid Jacobians.
No old registration or report was changed during this review.

The new batch is `runs/atlas_cached_fine15_v3`, with 106 eligible hip jobs and
24 held for review (the union of low-overlap and earlier-fallback cases).
The eligibility rule is explicit and separate from native optimization acceptance;
it does not change or relax the parent's safeguards. The per-hip reason and
baseline scores are visible in the new `inventory.csv`, `summary.json` and
searchable `report.html`. No real fine-stage worker has been launched by the agent.

Run a subject first:

```sh
/data/softwares/installations/miniconda/envs/able/bin/python /data/PROJECTS/registrationSuite/runs/atlas_cached_fine15_v3/run.py --execute --subjects C-1
```

Run/resume the eligible cached continuations:

```sh
/data/softwares/installations/miniconda/envs/able/bin/python /data/PROJECTS/registrationSuite/runs/atlas_cached_fine15_v3/run.py --execute
```

Use this batch instead of `atlas_to_dixon_2mm_grid15_v2` for subjects already
registered. The latter is the full four-stage pipeline and would repeat earlier
work. Keep all existing batches intact.

## What is reused and what runs

Each job uses its own exact parent `transform.h5` as the initial physical map.
Only a single 15 mm B-spline stage runs, at the finest existing working image
level, with a 20-iteration / 60-evaluation cap. The parent metric, sampling,
regularization, backend and native quality/rollback configuration are copied
per job. The already built native executable is verified and copied, not rebuilt.
No initialization probe, rigid, similarity or 30 mm optimization is repeated.

The existing engine fits the whole accepted map onto the finer coefficient grid
using `initializer: "approximate"`, then optimizes it. This fit is approximate;
inspect its RMS/max error and any returned-state fallback. The original moving
atlas is used, not the already warped atlas, so the previous map is not applied
twice. If the fine attempt is rejected, the supplied parent map is the fallback.
Do not call unchanged returned scores an accepted fine improvement.

Image preparation is regenerated from the verified original files at the parent's
recorded working spacing (2 mm here), preserving laterality, physical headers,
anti-aliasing and label mappings. It does not optimize again. Full four-label
native-grid exports and the final image/ROI report use the new returned map.
The worker deadline includes preprocessing, fine registration, exports and plots.
Bounded native history is enabled for this prepared batch.

## Comparison and provenance

The new per-hip report has a before/after Dice table, a saved copy of the baseline
overlays, the new overlays, Jacobian measures and native fallback/iteration-cap
information. `summary.json` includes `cached_baseline` and `guidance_dice_change`.
Root `report.html` and `summary.json` also expose baseline and change columns.
Guidance labels participate in fitting; improvement in these scores is not held-out
accuracy or proof of anatomical correctness.

Preparation verifies the parent's frozen configuration/executable hashes and each
selected completed summary/transform fingerprint. All 265 new frozen-file hashes
match; all 130 job configs contain only the fine stage and the correct per-hip map.
Before an owner worker begins, it verifies the raw inputs and **all** recorded
parent artifacts against the parent's completion record. Modifying the parent
completion record, transform or other accepted artifact invalidates continuation.
Existing completed child jobs resume only after their own hashes match; failed
attempts remain preserved. Held jobs are not attempted and keep the batch in a
review-required state; an overall nonzero exit can therefore indicate held jobs,
not failure of every eligible registration.

## Further cached refinement

Prepare rather than execute from the development script:

```sh
python run_atlas_cohort.py --refine-cached runs/atlas_to_dixon_2mm_v1 --fine-grid-mm 15 --history --out runs/my_cached_refinement
```

`--subjects`, `--group` and `--sides` limit the selection. Cached mode inherits
the parent's working spacing, metrics, priors and quality rules. It cannot be
combined with `--config` or a separate `--initial-transform-pattern`, because the
subject/map association comes from the verified parent batch.

The separate eligibility controls are `--minimum-cached-dice` (default 0.1 per
guidance label) and `--include-cached-fallbacks` (off). Change them only after
reviewing the original images/labels and returned checkpoint, then prepare a new
batch for the affected subjects. Finer deformation is not a substitute for
correct ROI IDs, side/physical geometry, image coverage or initial alignment.
The 24 held jobs need that review; their processing completion is not a release pass.

The changed tiny synthetic native workflow passes in 4.295 seconds, including
parent-map continuation, exact identity label propagation, baseline comparison,
verified resume, weak-baseline eligibility and corruption rejection. This is
workflow evidence, not new patient recovery or speed evidence. The prepared
patient refinements remain owner-run and unreviewed.

Structured evidence: `docs/validation/v21_atlas_cached_refinement.json`.
