# Anatomical automatic workflow integration review

The revised ROI-first initialization, returned-state safeguards and automatic
workflow are implemented in the shared native registration framework. Existing
explicit registration defaults, CPU/CUDA implementations and offline rendering
remain intact. Targeted integration passes do not constitute release approval.

## Changed-path review

- Corresponding label IDs, physical association and grid normalization are checked
  once. Equal-label physical centroids and bounded existing signed-distance rigid
  refinement avoid a separate anatomical registration engine. Explicit transforms
  and strategies take precedence. No ambiguous principal-axis orientation is guessed.
- The chosen fixed-to-moving initializer is composed before normal stages. Original
  intensity images retain their native geometries. Different label grids normalize
  by nearest neighbor, and actual native map parameters are retained in history.
- Stage acceptance applies the existing tissue/domain criteria first. The optional
  anatomical-score policy retains the best acceptable checkpoint. Joint states roll
  back atomically. Returned-map QC is separate from all rejected attempts, so a valid
  fallback is assessed honestly. No accepted checkpoint means explicit failure.
- Actual native optimizer failures are distinguished from observed capped termination
  containing ITK's appended failed-user text. A cap is still not convergence.
- Automatic profiles use existing compatible metrics, fixed weighting/balancing,
  sampling, optimizers, physical parameter scales, regularization and pyramid code.
  No image objective or derivative implementation changed. Prior RC-O numerical
  evidence is reused, not re-audited. New initialization/QC does not multiply fields
  or gradients by tissue weights.
- The coordinator includes ROI preparation in the existing worker deadline/RSS
  watchdog, freezes one initializer for all candidates, validates generated asset
  hashes and retains interrupted/orphan results without re-registering them. Setup,
  fingerprinting and cleanup can exceed the wall-time budget and are reported.
- Simple automatic backend selection stays CPU-first. Explicit GPU/hybrid execution
  retains component placement and resource reports. No new GPU speed or memory claim.
- Selected JSON references actual staged guidance and initializer; the accepted map
  is separately available for direct reuse. Offline history captures full composed
  initialization/rollback/final events; image rendering stays outside optimization.

## Targeted evidence

[Structured integration results](validation/v21_roi_autoconfiguration.json) record
changed native module/CLI/renderer builds, Pyable/Nanobind, JSON label-path replay,
expert resume/provenance mocks and the actual tiny bounded automatic workflow.
The latter completed in 1.1085 s with 8.9e-16 mm known-translation probe error.
The native CLI zero-iteration interface check generated seven offline BMP frames
in 0.0594 s. These are small correctness/orchestration checks, not general speed,
patient recovery or installed-wheel results. Prior successful tests were reused.

## Frozen affected-only owner batch

```sh
/data/PROJECTS/mplus-regression/runs/handoffs/v21-anatomical-auto-01/run.sh
```

Prepared only, pinned to `4e90280`, with 24 verified immutable files. Four jobs use
one existing small smooth-flow phantom: ROI initialization/history, image fallback/
history, automatic ROI and automatic image-only calibration. Each has a 100-second
outer deadline; calibration has a 60-second total budget. The batch saves maps,
Jacobian/mapping error/termination/resource reports, returned and rejected quality,
initialization provenance, resolved configs, logs and offline BMP/GIF output.
`comparison.json`, `summary.json`, `summary.csv` and `report.md` support review.
Completed jobs skip on resume after immutable hashes validate. Errors/timeouts are
retained, not silently retried or converted into acceptance. No prior owner batch
was rebuilt or executed. See [frozen evidence](validation/v21_anatomical_auto_handoff.json).

## Remaining owner release gates and limitations

- Review this affected-only synthetic batch before claiming integrated recovery or
  resource acceptance. No patient registration was run in development. A focused
  owner Dixon C-5/C-6 comparison should assess the new ROI/image-only automatic
  paths, existing water-only and optional water/fat settings, fallback decisions and
  offline frames. Reuse completed controls; labels 1/2 are acetabulum/femur. Final
  Oxford checks, if needed, remain FT1025/FT1054 only. Existing frozen corrective and
  optimizer protocols remain separate; no result is assumed.
- Final current-source installed CPU/GPU, CTest, wheel and installed Pyable/native
  renderer checks remain owner-run gates. No routine full suite was repeated.
- ROI thresholds and the equal-tissue guidance score are explicit screening
  heuristics, not clinical validation or independent accuracy. Two bones alone do
  not constrain centroid-only rotation; distance refinement has a bounded budget.
  Registration may honestly return the anatomical initializer or no acceptable map.
- Positive sampled Jacobians do not prove global topology. Existing approximate
  metric derivatives, experimental CUDA NGF, partial GPU coverage, SVF restrictions,
  and memory/resource limits remain as documented. No automatic promotion.
- Presets fast/balanced/accurate describe finite budgets/settings, not guaranteed
  accuracy. The NCC proxy can mislead across contrasts. Selected coarse probes
  remain coarse; subsequent full registration has a separate cost. Retain the full
  calibration directory for replay. Linux/POSIX orchestration and optional SimpleITK
  are required for calibration; native CPU registration remains independent.

No merge, tag, publication or release acceptance was performed. The next step is
owner validation and final release review, not another algorithm/tuning campaign.
