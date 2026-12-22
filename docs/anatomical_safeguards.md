# Anatomical acceptance and returned-state provenance

Existing tissue Dice, ASSD/HD95, volume, shape, strain, mapped coverage and sampled
Jacobian checks remain the acceptance mechanism. Thresholds and explicit registration
defaults are unchanged. Quality reports now distinguish `deformation_quality` (all
attempts, including rejection) from `returned_deformation_quality` (the exact returned
checkpoint). Joint forward/backward states are accepted or rolled back atomically.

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
Symmetric/bidirectional registration is assessed as one atomic joint operation and
cannot skip individual stages. Initialization must pass or the run still fails.
Unexpected exceptions remain errors; this option only covers existing quality or
optimizer rejection and guarded SVF failures. The option does not retry an
optimizer or guarantee a B-spline result.
