# Mplus v2.1 — maintainer instructions

Follow the authoritative [F1–F5 roadmap](ROADMAP.md), current
[architecture](docs/architecture.md) and [validation scope](docs/validation.md).
Historical R1–R5/milestone documents are preserved in Git and structured evidence;
do not restart them. Start from latest v2.1-dev. Preserve frozen v2.0, unique data,
results, manifests and immutable owner handoffs. No merge/tag/publication or
replacement of the default installation without explicit owner approval.

## Final v2.1 feature: optional external Polaffini initialization

Execute the Polaffini interoperability scope and minimal owner-run comparison in
ROADMAP.md, then freeze features and finish F1–F5 release validation. Keep the
existing ROI-derived B-spline initializer as a baseline and Polaffini external,
optional and absent from normal installs. Check license and actual transform
format, physical coordinates, fixed-to-moving direction, complete affine/SVF
composition and inverse semantics. Use a tiny known-translation/nonidentity-
geometry map and resampling check; reject unsupported representations or
unacceptable approximation. Reuse native transform I/O/fitter; do not create
a new core polyrigid solver. Prepare only one affected Dixon-pair owner batch,
with matching baselines, thresholds and resource accounting; never run or
repeat patient registrations yourself. Report inability to integrate honestly,
then continue release without forcing a dependency or relaxing QC.

## Guard demonstrated behavior and keep public docs clean

Treat existing validated core math, transforms, derivatives, optimizers,
multiresolution, ROI QC/recovery, execution backends, Python and offline history
as a protected baseline. Inspect source and matching tests before edits; prefer
small additive optional adapters. Change core behavior only for a demonstrated
need, add a focused regression and state impact on prior evidence. No broad
rewrites, mass deletions, changed defaults, patient-data movement or silent
retuning. Preserve frozen artifacts and their exact provenance. Reuse matching
results; changed binaries/configs require separately identified evidence.
Feature freeze does not prohibit necessary scoped bug fixes.

Tracked user-facing documents and commits must not contain private conversation
transcripts, prompts, agent chat history, local machine paths, patient identifiers
or patient data. Keep operational handoffs and detailed logs in private ignored
storage; publish only sanitized reproducible methods, support and aggregate
scientific evidence. Audit current tracked docs/examples and repair broken links
with a targeted review; retain licenses, citations and unique evidence. Removing
current files does not erase Git history: report historical exposure and never
rewrite history without owner approval. Do not delete unique artifacts or modify
a running owner's frozen jobs.

## Architecture and scope

- ITK **5.4.8 / C++17** first. Inspect existing Mplus and ITK5/6 once per affected
  primitive. Reuse upstream when numerical behavior, recovery, runtime and memory
  fit; retain justified custom sparse/shared/hybrid evaluators. No wholesale ITK6
  migration or competing registration engine. The external optional Polaffini
  evaluation above is the only final feature exception; do not add a mandatory
  scientific dependency.
- One typed native configuration/resolver/capability catalog and pipeline. C++, CLI,
  JSON, Nanobind, Pyable, HTML and calibration share definitions/defaults/preflight.
  Geometry/context-dependent native validation is authoritative. Explicit unsupported
  choices reject; automatic alternatives report reasons and actual placement.
- Keep objective/derivative, native optimizer, backend, finite stage/recovery/QC
  controller, calibration orchestration, native history writer and offline renderer
  separate. Prefer small composable helpers over dense duplication/grand refactors.
- No old Mplus executable/schema/signature/BMP compatibility obligation. Retire
  obsolete paths with consumers/docs updated together and scientific meaning
  documented. External ITK/SimpleITK transform interoperability remains required.
- Default fixed weighted scalar objective with matching derivative weights.
  Approximate term derivatives remain explicit. Normalized directions only in
  supported independent RSGD; never line-search/LBFGS derivatives. Freeze support,
  weights and samples within attempts; reset optimizer at declared changes.
- Preserve both physical point-map directions, independent/joint bidirectional,
  symmetric B-spline/SVF and optional directional inverse consistency. Forward is
  fixed→moving and ITK pull resampling. Independent backward is not an inverse;
  never negate arbitrary B-spline coefficients. Directional priors use their own
  masks/domains. Joint acceptance/rollback is atomic.
- Preserve ROI-first initialization, proper regional rigid proposals/global fit,
  ROI B-spline seed, finite denser/declared retries, best acceptable composed maps,
  optional accepted-state convergence and original-grid QC. Do not relax thresholds
  for a pass. Fallback-only/cap/process success is not useful deformation.
- New simultaneous two-scale scope is independent linear/B-spline weighted sums;
  unsupported joint/SVF/channel/balancing combinations reject. ROI-surface provider
  remains independent forward CPU. No repeated SVF or linear-after-deformation.
- Keep existing accelerated kernels and conservative CPU/CUDA/hybrid/auto policy.
  Reuse computations only for equivalent geometry/support/operators/state. No new
  broad kernels, speculative concurrency or speed claims. Auto GPU selection needs
  acceptable matched CPU, map parity and measured benefit; CUDA NGF stays experimental.
  Label per-context/cooperative/sampled resource limits honestly.

## Execution and validation

1. Read source/build/import fingerprints, existing tests/manifests/results first.
   Reuse compatible evidence; never repeat a successful unchanged registration.
   New generated work belongs in ignored `workspace/{builds,runs,cache,logs}`.
2. Continue independent F1–F5 work without routine approval pauses. Commit cohesive
   changes and update the one roadmap concisely. Copied regression/Pyable instructions
   reference it, without duplicate development roadmaps.
3. Use one/few affected deterministic checks on existing tiny phantoms, normally
   ~30 seconds local test execution per component; build affected targets only.
   Verify actual physical composition/derivatives/directions/atomic restore/support,
   not implementation-shaped assertions. Reuse the two-structure phantom/history.
4. No routine full builds/suites, patient registration, parameter sweeps or extensive
   benchmarks by the agent. Do not launch/monitor/poll/wait for owner jobs. Prepare
   one pinned immutable resumable handoff with explicit commands, budgets, hashes
   and structured failures. Missing expensive validation stays pending while other
   work continues. Final real cases are affected Dixon Dixon-reference/Dixon-moving or Oxford-case-A/Oxford-case-B only.
5. No broad git clean or deletion/relocation of unknown owner artifacts/frozen paths.
   Keep patient/generated medical data out of new commits. Preserve all notices,
   licenses, citations and unique structured scientific evidence. Retired local
   application tools may remain ignored on disk; document the source boundary.

History stays off by default, async opt-in and bounded/owned/joined. No debug
rendering/warps/objective calls during optimization. Replay saved maps offline to
PNG with separate ROI/deformation panels, explicit gaps and exact returned states.
Dataset calibration extends the same native coordinator with explicit split/group/
evaluation labels and finite global budgets; no cohort discovery/distributed solver.

Stop only for a genuine dependency/scientific decision, or when implementation is
complete and final owner-controlled release validation is ready. Do not approve
release based on old binaries or fallback-only outputs. Exact regional rigidity,
in-core polyrigid/articulated methods, true Lyapunov control, unbounded adaptation, new metric/
optimizer families and broader CUDA/ITK6 work are post-release. Next science:
v2.2 longitudinal interpolation/virtual patients. Application segmentation,
cartilage, cohort shape analysis and radiomics remain outside Mplus.
