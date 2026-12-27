# Anatomical acceptance and returned-state provenance

Existing tissue Dice, ASSD/HD95, volume, shape, strain, mapped coverage and sampled
Jacobian checks remain the acceptance mechanism. Thresholds and explicit registration
defaults are unchanged. Quality reports now distinguish `deformation_quality` (all
attempts, including rejection) from `returned_deformation_quality` (the exact returned
checkpoint). Forward/backward states are accepted or rolled back atomically.

Current-source independent bidirectional registration additionally accepts
`checkpoint_scope: "stage_pairs"` under `registration.deformation_quality` with
enabled/reject/rollback true. Each matched stage pair is committed only if both
directions pass. Later stages start from both exact accepted maps; the backward
map is not replaced by an inverse of the accepted forward map. Explicit backward
plans require equal lengths and matching unique nonempty names in the same order.
Omit backward stages to reuse the forward plan with direction-correct landmark
correspondences. Spatial regularization priors still require separate spaces.

The default `checkpoint_scope: "pipeline"` retains whole-pipeline bidirectional
rollback and existing per-stage unidirectional rollback. Symmetric joint runs
remain whole-pipeline atomic and reject `stage_pairs`. Current-source native
paired-checkpoint tests and combined CPU/GPU acceptance are pending the owner
handoff; rebuild the CLI and Python extension before use. See
[implementation tracking](stage_safeguard_execution.md).

Two optional quality settings consolidate automatic safeguards:

- `reject_optimizer_failures`: reject actual native failure stops. Iteration/evaluation
  caps remain nonconverged capped results, not failures by themselves. ITK/VNL may append
  `Failed user requeset` to `Too many iterations`; the shared native classifier recognizes
  this observed combination without suppressing abnormal/line-search failures.
- `preserve_roi_quality`: requires rollback and configured tissue criteria. After the
  first acceptable checkpoint, reject a reduction greater than 1e-6 in equal-tissue,
  equal-direction mean `Dice - .005*ASSD_mm - .001*HD95_mm`. Thresholds still apply first.
  This keeps the best accepted anatomical score along the attempted stage sequence.
  It does not modify the image objective, gradient or optimizer trajectory.

Every fallback remains explicit. Rejected-stage quality stays in history; callers
must assess the returned-state quality rather than requiring every rejected attempt
to pass. If no state is acceptable, registration fails. Positive sampled Jacobians
are not a global topology guarantee, and guidance-label scores are not independent
accuracy. Image-only workflows cannot claim unavailable anatomical measures.

A short known-phantom test forces a displacement with positive Jacobians and permissive
tissue thresholds, then verifies rejection specifically for ROI-score regression,
exact recovery of the accepted map, preserved returned-state provenance and retained
rejected attempts. Existing strict rollback/joint tests are reused as prior evidence.
The actual cap text from the owner batch is checked against real failure text; no
optimizer parameters or quality thresholds are tuned to make it pass.

`continue_after_rejection` is an optional setting (default `false`) under
`registration.deformation_quality`. When true in independent staged registration,
a rejected stage is recorded and discarded; the next stage starts from the last
accepted complete transformation. Later stages still undergo the same quality
checks and may also be rejected. No rejected transformation is used as input.
Symmetric registration and default bidirectional registration are assessed as one
atomic operation and cannot skip individual stages. With independent bidirectional
`checkpoint_scope: "stage_pairs"`, continuation skips the rejected pair and uses
both accepted directional maps for the next pair. A failed attempt with no
acceptable checkpoint still fails instead of returning an unacceptable map.
Unexpected exceptions remain errors; this option only covers existing quality or
optimizer rejection and guarded SVF failures. The option does not retry an
optimizer or guarantee a B-spline result.
