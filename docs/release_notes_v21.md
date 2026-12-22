# v2.1 development release notes — owner review pending

This unpublished candidate extends the frozen v2.0 framework without changing its
scientific defaults. CUDA B-spline evaluation/interpolation/sparse derivatives,
MI/NMI, NGF and spatial priors have explicit execution/resource reporting. Mixed
CPU/GPU channels share one physical objective; auto selection stays conservative.

Optional additions include compact SVF/prior support caches, ROI anatomical QC
and last-passing rollback, adaptive physical debug artifacts/GIFs, Huber and
Charbonnier losses, full-patch LNCC, six-neighbor native MIND, physical landmarks,
shared-transform multi-image/multimodal channels, and bounded hardware-aware
calibration with reusable configurations and resumable provenance.

The continuation separates lightweight native history from offline `mplus-debug`
rendering and reuses sparse/evaluation-local cubic support for label derivatives.
Optional frozen anatomical histogram sampling and native physical-motion stopping
remain experimental changed policies; existing defaults stay unchanged. Explicit
budgeted calibration probes are available without automatic preference. See the
[continuation evidence and limits](v21_continuation_review.md). Tiny-workload CPU
speedups do not establish general GPU speed or reduced peak memory.

The final source audit corrected composed-source evaluation/chain rules for new
image metrics, typed channel routing in joint registration, diagnostics and CUDA
aggregation, identity spatial Jacobians, calibration input paths/recovery, and
explicit fallback/debug IO reporting. Optional mapped-domain coverage now rejects
rigid maps that leave the image despite positive Jacobians. Existing defaults remain.

Important limits: partial GPU coverage; inherited MI/NMI approximate derivatives;
experimental NGF trajectory parity; per-context rather than aggregate VRAM caps;
CPU SVF/dense adjoint memory and discrete guard failures; sampled topology checks
without global guarantees. Legacy metrics do not support spatial channel weights;
new terms do. Shared transformation domains must cover all channels. Calibration
thresholds are heuristics and its registration workflow remains owner validation.
No new advanced patient or multimodal accuracy validation is claimed. Successful
Dixon process execution does not accept its known compression/folding.

See [candidate audit and owner commands](v21_release_candidate.md),
[installation](installation_v21.md), [license/attribution](../THIRD_PARTY_NOTICES.md)
and component documents. Owner full regression/wheel checks passed. Framework review is a partial pass: the
legacy GD quality failure and stationary new-metric line-search failures remain
explicit acceptance gaps; see [owner review](v21_owner_validation_review.md). Do not merge, tag or publish before owner approval.

Final corrective iteration: fix GD maximization/minimization orientation in the
shared adapter and honor configured physical overlap insets for new metrics. GD
value signs intentionally change; raw historical classes are preserved. No optimizer
defaults or quality thresholds are retuned. GD still uses expensive parameter finite
differences. Corrected affected registrations await owner review.

Owner-authorized final interoperability work adds descriptive derivative names
(legacy numeric inputs retained), bounded fixed per-resolution balancing, optional
per-term gradient conflicts/weights, maintained ITK optimizer choices and finite
calibration profiles. NC/label exact interpolation derivatives are explicit opt-ins;
legacy defaults remain. Inherited MI/NMI/GD/NGF derivative approximations remain
limitations. See [RC-O audit](metric_optimizer_interoperability.md). New affected
optimizer/balancing recovery and packaging evidence remain owner gates.
