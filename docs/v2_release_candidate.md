# v2.0 release candidate gate

Milestones 00–10 are **accepted by the owner**, 2026-12-20. The v2 feature set is
frozen. No additional algorithm or optimization cycle is authorized. Milestone
11 status is **WAITING_FOR_OWNER_RUN / INCOMPLETE**. No merge, tag, push,
publication or patient registration has been performed by this preparation.
The candidate remains `2.0.0.dev0` until explicit owner release approval.

## Frozen scope and correctness review

The [release notes](release_notes_v2.md) define included capabilities, defaults,
transform conventions and numerical limitations. Prior mathematical evidence is
retained in [milestone 09](milestone09.md), [milestone 10](milestone10.md) and
`docs/validation/milestone10*`; it is not rerun as a parameter search.
Existing CPU metrics, independent derivative weighting, ROI, legacy grids and
unregularized unidirectional defaults remain. No algorithm was changed here.

The short synthetic results show partial recovery with capped optimization;
they do not establish convergence, clinical validity, full-volume performance or
global topology. Generic SVF metric Jacobians, original-resolution dense trace
memory, finite field support, discretization and one-stage symmetric/final-SVF
restrictions remain material limits. CUDA covers only seeded label distances;
CPU-only SVF and sampled topology are documented without broader claims.

Packaging issues corrected: Pyable classifier metadata and wheel package scope,
conditional OpenMP dependency in installed CMake configuration, CLI candidate
version matching the Python version, and obsolete ITK4 installation prerequisite.
Source packages explicitly exclude historical image datasets already present in
the source checkout; no original data was changed or redistributed.

## Verification and examples

[Installation](installation.md) describes native and local-wheel workflows.
[Validation report](validation/v2_rc_checks.md) records the actual builds,
installation/consumer, CLI/JSON/Nanobind/Pyable checks and single regression pass.
No CUDA/container/hosted CI certification is inferred from CPU tests.

[Six configuration examples](../examples/config/release/README.md) cover similarity,
affine, B-spline, tissue-dependent, symmetric and diffeomorphic registration.
The [Dixon Pyable example](../examples/pyable/README.md) takes original images and
the owner's existing plan; private paths/configuration stay in ignored handoffs.
Its `--preflight` inspects metadata without registration.

## Owner-run final benchmark

The private harness supplies `prepare_release.py` and `owner_batch.py`.
The exact private batch path and command are in the local handoff record and
final response. Review `plan.json` before executing `run.sh` from a terminal.

- Only the two owner-selected frozen cases; full original inputs and original
  0.3 mm ROI, both 16/8 mm grids, complete level1→level2 chains.
- Copied v2 executables and native dependencies, copied runtime
  Pyable/Mplus/harness code, source/build/input/config hashes; externally
  provisioned Python dependencies content-fingerprinted before execution/resume.
- Sequential missing-v2-only continuation, seed42 and unchanged per-stage
  resources/budgets. Cached historical transforms are the quality reference;
  the identical frozen evaluator and samples are reused. Historical replay
  failures remain separate diagnostics and are not scheduled again.
- Per-case/per-label independent Dice, NCC, physical Jacobian samples, wall
  time, peak process RSS, native argv and stop reasons; fallback does not pass
  as accepted deformable optimization. Cached historical data supply no valid
  runtime/RSS comparison; failed replay costs are reported separately.
- The compatibility pipeline emits forward maps only. Its inverse consistency
  is explicitly unavailable; native paired/SVF examples expose this where
  applicable. No extra patient registration family matrix is scheduled.
- Atomic status/result/summary, timing and quality CSV, attempt-specific logs;
  resume only missing/interrupted jobs with matching content identities.
  Completed failures remain evidence; explicit retries require a new batch.
- One run per case/build is an observation, not a speed/reproducibility claim.
  The runner does not mark the release approved even if all comparisons pass.

The original Dixon example completed. Its executed budget is100/150; a later
200/300 edit is preserved separately with a byte-verified provenance audit.
A new guarded continuation schedules only missing v2 Oxford cases and compares
against cached historical QC. A separate optional tissue trial reuses the saved
linear stage; no completed similarity or baseline registration is repeated.
Read artifacts on a later owner turn; do not poll or wait for expensive jobs.

## Remaining release blockers and approval

1. Execute/review missing v2 Oxford cases and cached-reference comparisons,
   including all failures/caps/retries. Historical replay failures are separate.
2. Review the completed project/inherited attribution and packaged dependency
   notices; source/native/wheel checks are documented in the readiness report.
3. Treat CUDA and historical containers as unvalidated/experimental for this
   candidate; do not ship them as certified v2 artifacts.
4. Obtain explicit owner approval before merging, tagging or publishing v2.0.

Post-v2 research remains outside this gate.

[Current release-readiness report](release_readiness.md) separates required
release evidence from declared/deferred limitations. No defaults or algorithms
changed. Private handoff: `mplus-regression/runs/handoffs/20261220-v2-rc-completion-01/`;
optional tissue trial: `20261220-v2-rc-dixon-tissue-01/`. Do not resume the old batch
with the edited Dixon config. The guarded continuation refuses concurrent source
runners and reuses any subsequently completed candidate case.
