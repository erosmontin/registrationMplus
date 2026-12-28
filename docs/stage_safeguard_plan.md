# Composable stage safeguards and recovery — proposed design

Status: staged implementation started, 2026-12-27. See
[execution and validation tracking](stage_safeguard_execution.md) for implemented
interfaces, owner commands and pending gates. Most policy settings/actions below
remain proposals, not supported configuration keys. Existing defaults and release
gates remain intact.

Application-level subset: the external cartilage_hip cohort wrapper supports [bounded denser-sampling retries](application_boundary.md)
for independent forward B-spline QC rejection. It restarts from accepted maps
without changing native thresholds. This is not yet the shared native policy
engine or its HTML/Nanobind integration.

## Goal and current foundation

Allow users to compose image metrics, anatomical priors, numerical checks and
bounded recovery policies with predictable cost and an auditable returned map.
Keep one native policy implementation shared by CLI, Nanobind/Pyable and HTML.

Existing independent registration supports stage checkpoints, anatomical rollback,
optional continuation after rejection and selected accepted-step monitoring.
Default bidirectional/symmetric rollback treats the full pipeline atomically;
opt-in independent stage-pair checkpoints have been added pending owner validation.
Hybrid metric placement is available; symmetric B-spline/SVF regularization remains
CPU. These capabilities do not establish quality or speed for every combination.

## Policy model

Separate four concerns:

1. Objective: weighted metrics and regularizers that define the optimization.
2. Observations: numerical, motion, overlap, anatomical and resource measurements.
3. Acceptance: explicit rules determining whether a checkpoint is usable.
4. Recovery: a finite ordered list of actions starting from an accepted checkpoint.

Rules have stable IDs, scope, measurement, units, threshold, frequency, required
inputs and missing-measurement behavior. Support repeatable rules and named reusable
profiles with explicit per-stage overrides. Resolve profiles before execution and
save the complete effective policy. Start with conjunction of required rules;
avoid arbitrary scripts, recursive branching or unrestricted expressions initially.
Optional warnings do not silently replace required acceptance criteria.

Expose events for initialization, accepted optimizer steps, level completion,
stage completion and final returned-state validation. A line-search trial is not
an accepted iteration. Reject unsupported hooks during configuration validation.

## Check frequency and cost

| Frequency | Candidate checks | Constraints |
| --- | --- | --- |
| Existing evaluation/optimizer events | Nonfinite objective/gradient, native optimizer failures, deadline | Reuse available values; no extra objective evaluations for report-only monitoring |
| Every configured number of accepted steps | Physical motion, sampled Jacobians/coverage, selected ROI measurements | Explicit probe geometry, cadence, memory/checkpoint caps; report unavailable values |
| Level/stage boundaries | Tissue Dice, ASSD/HD95, strain, volume and directional consistency | Cache invariant reference data; bound expensive checks and account for their cost |
| Final return | Required acceptance criteria on the actual returned map | Reuse evidence only for the exact same map, geometry and policy; never skip required checks silently |

Sampled Jacobians do not prove global topology. Guidance ROI scores are not
independent validation. Objective values across different metrics, samples or
weights are not directly comparable; use fixed acceptance measurements to rank
accepted alternatives. Missing labels can skip an explicitly optional rule;
required label checks must fail preflight or reject the candidate.

## Transactional execution

Use: accepted checkpoint -> attempt -> observations -> accept or reject -> bounded
recovery -> next attempt/stage or return/fail. Keep the best accepted checkpoint
separate from the latest attempted state. Initial states also undergo acceptance.
If none is acceptable, fail explicitly.

A checkpoint includes the full composed transform, geometry, direction state,
stage/level identity, random/sample state and policy/configuration fingerprint.
Store optimizer state only for implementations with a validated resume contract.
Otherwise recovery restarts an optimizer from a saved accepted map and says so.
Trial rejection inside an optimizer requires a supported native integration hook;
restoring parameters alone must not reuse stale quasi-Newton or momentum history.

Recovery actions are explicit and ordered: stop and return accepted map; skip
stage; retry from accepted map with a declared smaller step or stronger prior;
use an explicitly named alternate metric/optimizer profile; or retry on CPU after
an eligible CUDA setup/resource failure. Distinguish backend recovery from quality
recovery. Never silently drop required metrics, regularization or anatomical rules.
Changing an objective requires optimizer restart and an explicit new attempt.
CPU recovery preserves the requested objective only where equivalent support exists.
Unexpected errors remain errors; only classified recoverable failures trigger retry.

Bound attempts per stage, total attempts, time, evaluations, checkpoint storage,
host memory and device contexts. All retries consume the same global budget;
per-attempt allocations cannot reset it. Detect exhausted or cyclic recovery plans
before execution where possible. Thresholds never relax automatically.

## Directional execution and compatibility

First add stage-pair checkpoints to independent bidirectional pipelines: finish
and validate both directions before committing the pair; restore both on rejection.
Require explicit pairing for unequal forward/backward stage lists and require
space-correct backward priors. Do not silently pair stages by list position.
Validate inverse construction for supplied initial maps; never assume inverses exist.

Joint symmetric optimization remains one B-spline/SVF stage per direction initially.
Add level/accepted-step pair checkpoints only through supported joint optimizer
hooks; multistage joint symmetry is a separate implementation task. Distinguish
independent bidirectional maps from inverse-consistent joint optimization in UI.

Build a capability registry for transform, optimizer, metric, direction mode,
regularization, backend and observation hook combinations. Include supported,
unsupported, experimental and validated scope with reason strings. Use it for
native preflight and interface controls; a schema alone cannot describe numerical
compatibility. Preserve imported JSON and flag incompatible combinations clearly.

## Interfaces and provenance

HTML stage cards show objective, execution placement, safeguards and ordered
recovery attempts. Controls display actual defaults, units, explanations, required
inputs, check cost/frequency and retry limits. Offer conservative presets and an
advanced editor. Preview the resolved execution/recovery plan before running.
Linux/Windows command generation remains separate from runtime capability support.

Reports retain every attempted map ID, triggering rule/value/threshold, action,
actual CPU/GPU placement, fallback reason, time/memory observations and returned
checkpoint. Record capped/nonconverged separately from failed. Debug replay should
mark rejected attempts and rollback without rerunning registration. Persist artifact
hashes and atomically committed state so interrupted attempts cannot appear accepted.

## Incremental delivery and acceptance

1. Capability registry and policy schema: inventory current combinations, define
   inheritance/units/missing-data semantics and reject unsupported requests.
   Gate: unchanged defaults and CLI/Python/HTML resolution parity.
2. Stage transactions: adapt existing unidirectional rollback, then add independent
   bidirectional stage-pair commits. Gate: forced second-direction rejection restores
   both exact prior maps and retains rejection provenance.
3. Bounded recovery: add finite retries and explicit backend fallback. Gate: attempt
   and global budget exhaustion, no retry loops, no hidden term removal, deterministic
   seeded replay, partial-artifact/crash handling and final-map acceptance.
4. During-optimization hooks: begin with currently supported independent LBFGSB/RSGD;
   add level checkpoints before other optimizers/joint/SVF. Gate: report-only mode
   preserves maps/evaluations; reject unsupported hooks; restart semantics tested.
5. Interface integration: same native schema in HTML, Python, CLI and calibration;
   debug displays actual attempts/returned maps. Gate: round-trip and browser checks.
6. Combined workflow evidence: one bounded known-deformation CPU test and matching
   current-build hybrid test for 30 mm B-spline, paired direction rollback, regularization
   and ROI rules. Compare mapping/quality and end-to-end resources, including QC cost.
   Reuse accepted evidence; prepare affected-only owner runs for real-image review.

Prioritize steps 1–3 over additional metrics or speculative stopping heuristics.
Keep Lyapunov/attractor diagnostics report-only research until they demonstrate an
advantage under a fixed protocol. Do not automatically promote CPU/GPU placement or
alter acceptance thresholds from one successful tiny test. Current real-image and
installed-package release gates remain open.
