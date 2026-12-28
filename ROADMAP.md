# Mplus v2.1 development roadmap

## Active release plan — 2026-12-28 (owner-authorized)

**Goal: finish a stable, supported v2.1, not another feature-expansion cycle.**
The central deliverable is a fast, reproducible two-image registration workflow
with optional paired anatomical ROIs, piecewise-rigid anatomical initialization,
ROI-derived B-spline initialization, bounded automatic configuration and
intelligent recovery. This section takes precedence over every earlier scope,
ordering, stop-at-gate and testing instruction in this file. The historical
progress record and prior technical contracts remain useful evidence; do not
restart completed work. Preserve v2.0, old explicit JSON defaults and valid
saved maps. No release merge, tag or publication without owner approval.

Baseline evidence is recorded in [the consolidated status audit](docs/status_2026-12-28.md)
and `docs/validation/v21_status_20261228.json`. Reuse that audit instead of
repeating a capability inventory.

### Release status and priority

| Gate | Required outcome | Current implementation / evidence |
| --- | --- | --- |
| R1 — source, package and transaction consolidation | Matching source/build/native wheel/Pyable and checkpoint semantics | Source/evidence pinned, current CPU CLI built; default able unchanged. Final matching CPU/GPU wheels/install remain owner validation |
| R2 — native anatomical initialization and recovery | Per-ROI/global/B-spline initialization, per-stage QC, finite retry and atomic rollback | Implemented in shared native path; tiny geometry/seed/pair-retry/budget/IC checks pass. Useful new patient deformation/resources pending |
| R3 — intelligent stopping and stage progression | Bounded accepted-state rules and compatible finite schedule | Independent native window/gradient/motion/ROI rules and advance/retry/terminate implemented; report-only invariance and targeted progression pass. Owner usefulness pending; joint/SVF new in-loop hooks reject |
| R4 — integrated guided/expert workflow | One engine and shared package/configuration interfaces | CLI/JSON/Nanobind/Python/Pyable/HTML integrated; selects, wrapper and offline separate-window checks pass. Bounded optional async history and offline parameter analysis integrated; targeted invariance/queue/failure/replay checks pass. Matching installed interfaces/calibration pending |
| R5 — release acceptance | Useful real-image deformation, numerical/resource/package evidence and owner decision | Final resumable owner handoff frozen/742 hashes verified at 69d2d69; no execution. Scoped evidence in docs/validation/v21_completion.json. No release acceptance or environment promotion |

R1–R5 are the finite v2.1 completion scope. R2/R3 are newly prioritized
required capabilities, not merely follow-up research. Proceed through independent
implementation while owner-only validation is pending; never claim a pending
gate has passed. No extra metric/optimizer families, new broad acceleration
campaign or advanced anatomical model beyond the scoped per-ROI rigid and
ROI-derived B-spline initializer below is required to finish this release.

ITK 5.4.8/ITK6 reuse decisions and bounded toolbox scope are in
[docs/v21_itk_reuse.md](docs/v21_itk_reuse.md); no migration or scientific dependency was added.

Current contracts, focused evidence, usage and limitations:
[docs/v21_completion.md](docs/v21_completion.md). Final owner command and exact
candidate revision are recorded in the companion validation JSON.

**Pinned candidate:** `69d2d6988a243a9b17901a974598b0c637e36069`,
Pyable `067e8cdc9aee54378499515029be7a971922573b`.
Owner command: `/data/PROJECTS/mplus-regression/runs/handoffs/v21-final-r1r5-01/run.sh`.
Add `--optional-bidirectional` only for the optional affected joint real-image case.
The frozen manifest is prepared/hash-verified, **not executed**. Later pin-documentation
commits do not change its source. Installation stays isolated; useful deformation,
current installed-package acceptance and release approval remain owner gates.
 Reuse completed
compatible work; do not promote the default environment or claim patient quality.

### R1 — pin evidence and consolidate the current engine

Continuation: clean `bf39674` equals fetched origin; regression/Pyable instructions
now reference this plan and preserve directional integration. Baseline manifest
comparison is in `docs/validation/v21_r1_consolidation.json`. Default `able` still
imports 2.0.0.dev0; no promotion. Matching current package acceptance remains pending.

- Start with git status, source and package version/location, ITK/CMake build
  settings, native extension/CLI/renderer hashes, Pyable revision, and existing
  logs/manifests. The December 28 status audit records source Mplus
  2.1.0.dev0 but the default able environment imports 2.0.0.dev0; verify locally.
  That report also records 16/258 changed manifest files (earlier repo record
  8/258); reconcile actual hashes, never infer acceptance from a mismatched build.
  Pin an immutable source revision/configuration for each owner validation,
  without freezing future corrective commits. Only revalidate affected evidence.
- Reconcile `stage-safeguards-02` and `roi-surface-01` artifacts first. The audit
  records 267/267 intact ROI-surface frozen files but no terminal summary. Preserve
  old manifests/results; if source differs, create a new affected-only handoff.
  Validate added linear optimizer adapters, composed corrections, independent
  paired-stage checkpoint restoration (including failed backward direction),
  deterministic seeds and unsupported-combination rejection. Reuse existing
  tests and older evidence for unchanged implementations. Keep experimental
  optimizer/provider combinations excluded from auto until accepted.
- Use the pinned ITK 5.4.8/C++17 toolchain. Keep the consistent scalar objective
  and documented derivative/optimizer compatibility. No wholesale ITK migration,
  blanket rewrites or unrelated metric tuning. Preserve existing sparse/shared
  support, hybrid placement, memory guards, native history and the separate
  `mplus-debug` renderer. Fix only confirmed defects, including version drift.
  Prepare matching isolated CPU/GPU installations before changing the user's
  default environment; package/source import checks must identify actual artifacts.

#### ITK-first, ITK6-aware reuse rule (applies throughout R1–R5)

Before implementing a pending mathematical primitive or provider, do one focused
read-only check of the current Mplus implementation, installed ITK 5.4.8 headers,
ITK 6 documentation/source and relevant maintained remote modules/toolboxes.
Reuse existing compatible algorithms and prefer thin adapters/native components;
check physical coordinates, value/derivative conventions, transformation model,
licenses, dependencies and memory/performance impact. Record a concise decision
with class/module/version and reuse-or-not reason alongside the implementation.
Do not repeat a broad upstream audit for every change, rewrite accepted code
because an alternative exists, install/downgrade dependencies or migrate ITK
mid-release. Keep ITK 5.4.8/C++17 as the v2.1 target; isolate version-specific
interfaces behind the shared native Mplus API and avoid new deprecated APIs when
practical. Functionality available only in ITK 6 may be deferred rather than
reimplemented. Preserve current validated defaults and CPU/CUDA semantics.

Priority reuse candidates: ITK LandmarkBasedTransformInitializer, existing
rigid/point-set/contour/nearest-neighbor primitives, BSplineScatteredDataPointSetToImageFilter
and DisplacementFieldToBSplineImageFilter (verify parametric coefficient vs field
representation and direction), CompositeTransform, transform adaptors, optimizer
physical-shift scales and convergence facilities, existing symmetric/SVF/ITK SyN
implementations as reference, and existing Mplus shared sparse kernels. Do not
replace Mplus's scalar objective with an incompatible normalized multi-metric
derivative contract. No build/registration is needed for the reuse check itself.

### R2 — anatomical initialization, native safeguards, bounded retries and rollback

Implement the minimal reusable subset of `docs/stage_safeguard_plan.md` using
the existing native PairRegistration/QC, not a competing engine. Dataset
discovery and cohort/application policies stay outside Mplus. The external
cartilage atlas retry wrapper is evidence/design input, not native functionality.

- Inherit global quality rules with explicit per-stage overrides; validate
  applicability, required/optional ROIs and missing-measurement behavior.
  Preserve default policy. Keep quality/acceptance separate from objective
  terms and convergence. For paired ROIs use existing Dice, ASSD/HD95, tissue
  strain/volume/shape, coverage and sampled Jacobians as appropriate; compare
  comparable per-label and per-direction measurements, not just averages.
  Keep physical coordinates, label correspondence and zero/empty handling explicit.
- Preserve ROI-first initialization in automatic mode when valid corresponding
  ROIs exist. An explicitly supplied initial map/strategy wins. Reject unsuitable
  anatomical initializers and report image-based fallback. Reuse accepted
  initializer states across compatible probes. Retain validated ROI-only
  checkpoints and subsequent image/ROI refinements; do not silently relax
  anatomy or QC to produce a deformation.
- **Required: scoped piecewise-rigid anatomical initializer and ROI-derived
  B-spline seed.** Consolidate the existing native `roi_surface` provider
  ([method and limits](docs/roi_surface_stage.md)), ITK contour/k-d-tree/rigid
  landmark registration and coefficient fitter; do not build a second engine.
  For each reliable explicitly corresponding ROI, estimate a bounded proper
  rigid transformation in physical mm, with centroid/landmark/trimmed surface
  alignment as appropriate. Return the per-label maps, correspondence quality,
  bounds, status and rejection reasons. Check empty, missing, ambiguous or
  incompatible anatomy/geometry; a poor ROI is not a trusted motion anchor.
  Distinguish rigid local corrections from complete rigid maps, especially
  when an upstream similarity/affine contains scale or shear. Do not describe
  their composed scaled maps as exact rigid transforms.
- Use the same accepted per-label correspondences for two outputs: (a) a
  conservative global rigid/similarity candidate estimated from label-balanced
  physical correspondences, for improved linear initialization before image
  stages; (b) a smooth ROI-derived B-spline candidate fitted to local mapped
  points with existing bounded fitting, exterior soft anchors, coefficient
  damping and appropriate optional tissue priors. Estimate the global map
  directly from correspondences, not by naively averaging rotations or composing
  independent per-piece maps. Preserve explicit initial-map precedence.
  Fit and transfer the complete map or a consistently defined residual once;
  reuse the existing `approximate` initializer to seed later B-spline stages,
  with no double application or unnecessary repeated image resampling.
- In the guided ROI workflow, consider the validated global anatomical proposal
  before the configured linear sequence, and the ROI-derived deformable seed
  before multilevel image B-spline refinement. Evaluate each candidate against
  the best accepted simpler map, with label-wise Dice/surface distances,
  deformation/strain/coverage and sampled Jacobian checks, and reject unsafe
  fits. Soft anchors and rigid inputs do not guarantee exact rigidity or
  continuous topology of the blended B-spline. Preserve the accepted anatomical
  seed for fallback and use the simpler/image-based path if proposals fail or
  usable ROIs are absent. Charge per-label alignment, fitting, QC and all
  retries to the same global budget, reuse compatible results, and expose
  selection/skip/failure reasons in the resolved plan and offline history.
  Required support is the scoped independent forward CPU anatomical provider
  with supported mixed CPU/GPU image refinement; do not force all-CUDA or
  paired/symmetric surface support when incompatible. Other paired workflows
  retain their existing atomic transaction requirements.
- Expose an opt-in finite ordered retry policy after classified recoverable
  failure/rejection: first a conservative compatible denser-sampling retry
  (reuse the external policy's demonstrated behavior); allow explicitly
  declared compatible optimizer, step, grid or regularization alternatives.
  Start a new attempt from the exact last/best acceptable composed map,
  with fresh optimizer state and input images, not from the rejected map.
  No recursive retry, unbounded search, implicit threshold changes, stale
  line-search state, swallowed unexpected failures or silently dropped terms.
  Include a total attempt/evaluation/time/resource budget across stages,
  directions, retries and calibration as applicable; check remaining budget
  before retries, account for setup/QC/history, enforce supported limits and
  disclose non-enforceable limits/observed memory rather than claiming guarantees.
- Preserve independent T-to-S and S-to-T and existing joint symmetric modes.
  Support paired stage transactions for independent bidirectional plans:
  both maps must pass, both restore on rejection, and consistency may be
  checked on fixed physical probes. Joint symmetric runs remain atomic within
  their existing supported scope; unsupported combinations fail preflight
  (including paired ROI-surface plans until genuinely supported). Do not
  confuse separately optimized backward maps with numerical inverses.
- Report each attempt, resolved settings, actual backend, quality, stop and
  classified rejection/fallback reasons, budget accounting, and the exact
  returned map(s). If no acceptable map, report failure. If only a linear
  map/initializer survives, report fallback, not deformable success. Keep
  guidance-label scores distinct from independent accuracy. Positive sampled
  Jacobians are not global topology proof. Retain complete-map rollback events
  in offline history. Add targeted tests only for new policy behavior:
  rejection/retry/skip/exhaustion, stage override, missing required input,
  paired atomic restore, and returned-map identity. For the anatomical initializer,
  reuse the existing two-structure opposite-motion tiny phantom: verify proper
  per-label rigid maps and global fit, known physical-map recovery and composed
  B-spline seed handoff, rejection/optional missing-ROI fallback and exact restore.
  Extend existing native/JSON/Python integration checks only as needed. Do not
  rerun the whole optimizer/metric matrix or add a new cohort.

### R3 — intelligent stopping and adaptive stage progression

Extend `ConvergenceMonitor` and the accepted-step native hooks, not the
optimizer internals or runtime image renderer. Implement the following
finite, configurable policy for supported independent paths first; paired
execution must preserve atomic acceptance and unsupported hooks reject clearly.

- Record rolling objective progress/variance, physical RMS motion on fixed
  probes, step reversals/cosines and cached appropriately scaled gradient
  norms when they correspond to accepted parameters. Use explicit minimum
  accepted steps, window, tolerance and patience; unavailable observations stay
  unavailable, not invented values. Do not observe line-search trials as
  accepted steps. Keep sampling/objective/weights fixed within an attempt.
  No extra objective calls for inexpensive report-only diagnostics. Reset
  stability windows at level/stage, objective, sampling or weight changes;
  do not mix directions or incompatible parameter spaces. Reuse ITK's window
  convergence monitor when compatible with the existing accepted-step hook.
  Keep the inexpensive online stop controller independent of offline diagnostics.
- Add optional per-label Dice and surface/ROI change observations at bounded
  accepted-step cadence or level boundaries using the same physical domain;
  cache fixed ROI geometry. Keep cost explicit. A constant Dice can hide
  subvoxel movement; a plateau, step reversal or iteration cap alone is not
  anatomy acceptance or proof of convergence. Separate hard numerical/QC
  rejection from stopping. No-ROI workflows use available image/deformation
  observations and do not fabricate Dice.
- Expose off/report-only and opt-in combined stop rules with explicit all/any
  semantics and supported hooks. Distinguish native convergence, policy
  plateau/oscillation stop, resource cap, failure, and QC rejection. After
  an acceptable plateau, stop the level or advance to the next configured
  level/stage as requested; ensure map carry-over and optimizer state reset.
  If quality is insufficient, try a bounded declared recovery action from
  the last acceptable map or return/fail clearly. Recheck final QC.
- Implement a small stage controller over an explicit finite user/profile
  schedule, e.g. anatomical global initialization -> rigid -> similarity ->
  rigid/similarity corrections -> affine -> ROI-derived B-spline seed ->
  coarse -> intermediate -> fine image B-spline (optional final supported SVF).
  This is an illustrative finite schedule; omit unnecessary stages and choose
  knot spacing/level counts from the validated profile and anatomy/budget.
  Permit skip/advance/end/retry only for declared compatible transitions,
  based on measurements and remaining budgets. Preserve existing transform
  composition/direction, spacing and ordering restrictions (no unsupported
  linear-after-deformation or repeated SVF). Do not infer an arbitrary new
  transform from a scalar plateau. Report why each transition was chosen.
  This is bounded adaptive selection, not unrestricted pipeline synthesis.
- Call this **attractor-inspired trajectory/stability monitoring**, not a
  Lyapunov exponent or a strange-attractor proof. Genuine Lyapunov estimation
  or control (including history-dependent optimizer state and perturbation
  trajectories) is post-release research; if already available, report-only
  and explicitly experimental, never an unvalidated stop/switch condition.
  Do not delay v2.1 to implement it.
- Reuse existing tiny phantoms and trajectory recordings for policy tests.
  Exercise report-only invariance, plateau/oscillation/no-ROI/unavailable
  observations, actual stop/advance, budget exhaustion, exact handoff and
  rollback. Validate no extra objective evaluations for passive diagnostics.
  Verify enabled-policy usefulness on the final affected owner comparison,
  not a separate test matrix.

### R4 — one guided/expert registration workflow

- Consolidate the existing bounded autoconfigurator. Two images, optional paired
  ROIs, understandable speed/quality or time/resource request. Reuse named
  validated compatible profiles and the same native R2/R3 controller; finite
  predeclared candidates, no Cartesian tuning grid. Prefer compatible,
  trustworthy useful deformation when requested; rank using comparable QC
  evidence, distinguish fallback-only candidates, and account for calibration
  overhead/failed attempts separately from final registration. A fallback can
  be returned explicitly but may not certify a nonrigid profile. Keep CPU
  conservative and experimental CUDA NGF/new adapters out of automatic choices
  without relevant evidence. No changes to explicit defaults.
- Share capability/preflight validation and resolved configuration across
  native API/CLI/JSON, Nanobind, Pyable and HTML guided/expert configuration.
  Show only supported decisions, missing inputs, policy reasons and resource
  limits. Reuse existing helpers/schema; update wrappers as needed rather than
  duplicating controller logic. Persist resolved plan, attempted decisions,
  selected initialization, returned transforms and input provenance for replay.
  Document that a wall-time-limited search may vary with machine load.
- Finish offline BMP/GIF/PNG installation and replay. Reuse the saved Oxford
  history to offer separate display windows and explain/reserve history
  checkpoint budgets; no patient registration for visualization changes.
  Keep runtime free of image rendering and mark incomplete histories honestly.
  Complete the bounded asynchronous recorder and offline parameter analysis below.
  Verify the common workflow in current package(s), including Mplus integration
  branch of Pyable, label application/geometry and ordinary image-only use.
- Integrate the required scoped per-ROI rigid/global/ROI-B-spline initializer
  above through expert choices and guided profiles using existing typed API,
  JSON/CLI/Nanobind/Pyable/HTML. Promote only after affected validation; preserve
  image-only use and explicit overrides. Keep ROI input generic so an external
  TotalSegmentator-driven application can supply corresponding segmentation
  masks with explicit label matching/QC; no model installation, segmentation
  runtime or cohort application in Mplus core. Per-label rigid maps are not
  a globally exact piecewise-rigid deformation; exact regional enforcement,
  polyrigid/polyaffine blends and articulated models remain later work.

#### Offline diagnostics and bounded asynchronous history (required R4 scope)

Keep the registration hot path independent of visualization. Extend the existing
RegistrationHistory and standalone mplus-debug; do not create a second renderer
or a second optimizer. Preserve the complete composed-map story across repeated
linear/nonrigid stages, levels, retries, rollback and both registration directions.

- With history disabled, incur no new copying, diagnostic evaluation or I/O.
  With history enabled, record selected accepted optimizer states, existing
  cached scalar telemetry and checkpoint metadata only. Preserve transform
  type, native parameters and fixed parameters/domain, direction, composition,
  stage/level/attempt/iteration IDs, accepted/rejected and rollback events,
  timestamps and stop reason. Reuse existing event selection and capture
  initial/level/stage transitions and exact returned-map checkpoints. Record
  unavailable observations as missing; do not evaluate objectives, gradients,
  dense image warps or Jacobians solely for debugging during optimization.
- Move synchronous checkpoint serialization, hashing and manifest updates
  off the optimizer thread using one optional bounded background writer,
  with immutable owned snapshots of selected states (no references to mutable
  optimizer/transform buffers). Avoid per-iteration deep copies and repeated
  input hashing; snapshot inputs only once when requested. Reserve memory and
  artifact capacity for essential boundary/returned-map records, including
  both maps when paired. Bound queue bytes and frame count as well as total
  history bytes/frames. If saturated, coalesce/drop optional intermediate
  records explicitly with sequence gaps and reasons; never silently lose
  required records or block each optimizer iteration. If a required record
  cannot be saved, mark history incomplete without changing registration.
  Flush/join at completion or controlled failure and report actual drain time.
  Use atomic manifests and safe serialized ITK/HDF5 access; verify thread
  safety and ownership, and retain synchronous recording as a safe fallback.
  Writer failures must not corrupt the returned map or masquerade as complete
  replay. No detached workers, GPU transfers or background image rendering
  during registration. Enable async by default only if safety and measured
  resource/latency evidence warrant it; keep history opt-in.
- In mplus-debug, reconstruct BMP/PNG frames, animations, overlays and
  parameter/trajectory plots offline from the saved history. Show all stages
  and directions with true saved cadence, timestamps and explicit gaps.
  For rigid maps show translation (mm) and rotation (degrees); for similarity
  also scale; for affine use a documented rotation/scale/shear decomposition
  and flag reflection/degenerate cases. For B-splines show coefficient-change
  RMS/max and optional spatial heatmaps within compatible lattices; for SVF
  distinguish velocity changes from integrated physical map motion. Across
  transform types or lattice changes compare composed maps on common fixed
  physical probes in mm, never raw heterogeneous parameter vectors. Show
  available metric values, weights, scaled gradient norms, step cosines and
  stability/plateau events with explicit semantics; compute optional ROI/Dice,
  Jacobian and other expensive visual diagnostics from saved maps offline.
  Distinguish guidance-label QC from independent evidence, and do not label
  trajectory heuristics as Lyapunov estimates.
- Minimal gate: extend one existing tiny history fixture to check disabled,
  synchronous and asynchronous map/evaluation invariance, bounded saturation,
  writer failure and flush/final-map replay; reuse the existing renderer test
  and saved mixed-stage history where compatible. Compare capture overhead,
  queue/RAM and total wall time including drain in one short matched check
  (no promised speedup). Do not regenerate patient registrations for debug.
  Keep online policy QC costs separately accounted in the global budget.

#### Low-cost speed and robustness improvements (within R2–R4, not new gates)

Use the following toolbox-inspired improvements to make the existing automatic
workflow useful and efficient. Inspect current features first: adapters/options
that already exist need only integration, not duplicate implementations. Keep
all explicit presets unchanged, activate only validated compatible auto choices,
and account for setup, probing, recovery, QC and final warp in the same budgets.

| Priority | Improvement | Scope / reuse decision |
| --- | --- | --- |
| High | Overlap-aware preflight and sampling recovery | Estimate valid mapped coverage at coarse resolution, detect low overlap/empty eligible masks and use bounded reseeding/denser sampling or accepted initializer recovery (elastix inspiration). Stable support/normalization within each objective attempt; never improve a score merely by excluding poorly aligned points. Report failure or fallback if no feasible candidate. |
| High | Safe foreground/ROI cropping | Reuse ITK region, mask and physical geometry utilities to crop padded anatomical/foreground regions only when adequate support is retained. Include expected motion, interpolation and regularization margins and relevant structures; preserve original origins/directions and full-map coordinate semantics. Do not shrink transform domain or extrapolate silently; validate coverage/deformation on declared original domain and retain full-grid outputs or explicit supported outside behavior. Fall back to uncropped path when unsafe. |
| High | Physical step/scale estimation | Reuse ITK physical-shift scales, native optimizer facilities and bounded coarse probes (elastix ASGD inspiration), selecting optimizer-appropriate step/scale/bounds from image spacing, physical displacements and matching gradients. Do not apply one universal step size or mislabel LBFGSB bounds as step lengths. No new optimizer or unvalidated automatic preference. |
| High | Short multistart initialization | ANTs antsAI-inspired finite seeded coarse rigid/similarity starts using existing Mplus optimizers, reliable ROI proposals first, explicit budget and common QC/scoring sites; prune poor candidates before deformation and reuse accepted initializers. Only if initial overlap/quality warrants it. No population-wide tuning sweep. |
| Medium | Robust intensity preparation | Reuse ITK intensity/percentile operations for optional robust foreground clipping/normalization on metric-evaluation images, not final output data; record per-channel ranges and modality-specific settings. Histogram matching only when explicitly appropriate (no automatic cross-modality matching). |
| Medium | Soft anatomical metric weights | Reuse existing supported fixed/moving/channel weight-map and mask infrastructure for optional ROI boundary emphasis or pathology/uncertain-region downweighting (FSL FLIRT inspiration); separate direction-specific geometry, normalized weighting and fixed semantics, no artificial zero-intensity edges or hidden exclusion of required QC. |
| Optional reuse only | Robust block-matching or boundary-based alignment | NiftyReg trimmed block matching and FSL BBR are references for robust initial correspondences/actual image boundary contrast. Use the existing ROI-surface/landmark provider first; only evaluate a readily compatible maintained component if it materially solves a demonstrated blocker. No new bespoke block matcher, BBR metric or dependency required for v2.1. |

References: [ANTs registration and antsAI](https://github.com/ANTsX/ANTs/wiki/Anatomy-of-an-antsRegistration-call),
[elastix parameter estimation/sampling](https://elastix.dev/doxygen/parameter.html),
[FSL FLIRT weighting and BBR](https://fsl.fmrib.ox.ac.uk/fsl/docs/registration/flirt/user_guide.html),
[NiftyReg initialization](https://github.com/KCL-BMEIS/niftyreg/blob/master/README.md).
These are design references, not claims of integration or speed gains.

Integrate high-priority items with the existing recovery/calibration logic where
safe and practical; prioritize overlap, crop and physical-scale reuse over
speculative new algorithms. Record an explicit skip/defer reason for items with
no compatible implementation or demonstrated benefit. These are bounded
improvements inside R2–R4, not independent release milestones. One affected tiny
geometry/coverage/seed/config/metric-value check per change suffices; reuse the
same existing phantom and saved maps. If performance is material, at most one
matched short comparison (up to three repeats only for noise) or the existing
owner-run affected comparison; no additional patient tests or full suites.

### R5 — minimal owner validation and actual release decision

- Review existing frozen corrective/optimizer, compute-history, anatomical,
  safeguards and ROI-surface outputs first, including reported failures.
  Reuse compatible successful tests/results. Reconcile any mismatched source
  or binary evidence before new owner validation. Do not relaunch unchanged
  expensive jobs to obtain a green report.
- Prepare one final affected-only, resumable integrated owner validation:
  matched Dixon C-5/C-6 image-only/water-fat and ROI-first/fallback/automatic
  cases as needed; include one affected comparison of scoped anatomical
  initialization/ROI-derived B-spline seed versus the available compatible
  simpler baseline, with accepted nonrigid output, anatomy/strain/Jacobians,
  initialization/total time, iterations and memory. Reuse existing runs; Oxford limited to FT1025 and FT1054, using retained cached
  references and distinguishing from-scratch and refinement. Reuse passing
  cases and evaluate only new policies/settings and missing gates. No full
  dataset. Define quality/acceptance criteria before running; report actual
  useful nonrigid output separately from rollback, stop reason, independent
  accuracy when available, Dice/surface, sampled topology, time/evaluations,
  RAM/VRAM (scope and unavailable measurements), and offline image review.
  Do not loosen thresholds, inflate budgets repeatedly or use guidance as
  independent accuracy to pass. If advertised automatic or image/ROI
  deformable workflows fail, fix demonstrated defects within this scope or
  explicitly narrow supported release scope for owner approval; do not conceal
  failure under a successful fallback.
- Final once-per-frozen-release-candidate owner gate: matching CPU and
  supported CUDA builds/tests, relevant regression suite, wheel installation
  in isolated environment, CLI/Nanobind/Pyable/HTML config and history replay,
  examples, docs, attribution and declared support/limitations. Do not merge,
  tag, publish or promote the default installation before owner approval.
  Mark each R1–R5 gate implemented/validated/blocked with commit, evidence
  path and next action. Report a release-ready candidate or precise blocker;
  no indefinite feature expansion.

### Post-release only (not v2.1 blockers)

True Lyapunov/chaos research, unconstrained adaptive pipeline synthesis,
per-iteration metric weight/optimizer changes or residual resampling, extra
metrics (including SSIM) and optimizers, globally exact piecewise rigidity,
polyrigid/polyaffine and articulated/mesh registration, external TotalSegmentator
application integration, broader CUDA/SVF
coverage, mixed precision and ITK 6/framework migration are separate
extensions. Retain existing experimental implementations and research notes.
The next scientific priority remains v2.2 longitudinal anatomical interpolation
and virtual patients (motion vs appearance, temporal consistency/uncertainty,
held-out time points; later pathology/biophysical models). Do not postpone
that work until all experimental infrastructure has been built.

### Testing and execution constraints

One or a few affected tiny deterministic checks per component, targeting about
30 seconds of local test execution; build affected targets only when practical.
Inspect manifests first, reuse compatible evidence, and time an optimization
only if a measured issue warrants it (one paired run; at most three short
repeats). No routine full builds/suites, patient runs, polling, waiting or
exhaustive calibration by the agent. Expensive work gets an immutable,
fingerprinted, resumable owner-run batch with one command, per-job limits,
status/logs and structured review results. Keep old artifacts intact; resume
successful jobs only when relevant source/config/input/artifact provenance
matches. Continue independent required development while owner gates are
pending, and stop only for a real blocker or final release approval.

## Historical progress and prior instructions (superseded where conflicting)

### Consolidated status audit — 2026-12-28

`docs/status_2026-12-28.md` and `docs/validation/v21_status_20261228.json` consolidate
metrics, optimizer scope, strategies, fallback/stopping limits, ITK/environment,
source provenance and release quality. Source has 15 terms, 11 linear/3 nonrigid
optimizer choices; newer linear/paired/surface integration remains owner-pending.
Native ITK is 5.4.8; default able Mplus is older 2.0.0.dev0. The safeguard handoff
now differs from current source in 16/258 files; ROI-surface frozen files are intact
267/267 but no terminal acceptance summary is present. Historical full suites and
local derivatives are not current-source/recovery approval. No new tests/builds,
patient jobs, calibration, benchmark or owner-run polling performed. Corrected the
stale RC-O soft-Dice claim and marked its optimizer table historical. Continue to
preserve existing handoffs; do not treat this docs-only audit as release approval.


### Remaining application audit / cohort wrapper moved — 2026-12-28

Tracked C/P shape/radiomics application source is absent. Additional audit found
atlas cohort discovery/label contracts/reporting and cached refinement/retry
orchestration. That wrapper, its tests and six method/evidence files now live in
`/data/PROJECTS/cartilage_hip/atlas_registration`. Reusable native safeguards,
metrics, transforms, debug tools, benchmarks, examples and validation stay here.
External wrapper references remain in the safeguard design docs; shared native retry
policy/UI/API work is still pending. Historical source/result evidence and frozen
runs remain immutable. Four pre-existing tracked P04 sample images are unchanged;
no history rewrite, native build, patient run or completed registration repeat.
See `docs/application_boundary.md` for the audit classification and scope.


### C/P research application moved out — 2026-12-28

Owner clarified that C/P shape modelling and radiomics are downstream
applications. Their live code, HTML, tests, methods and validation records
now belong to `/data/PROJECTS/cartilage_hip/cp_bone_shape`, outside this repo.
Keep registrationSuite focused on reusable registration APIs and tools.
Historical ignored `runs/cp_*` artifacts stay immutable at their original
paths so sealed manifests/reports and owner commands remain valid. No
patient run, registration or fitting was repeated during relocation.

### ROI-surface stage candidate / focused geometry pass — 2026-12-27

Added explicit `method: roi_surface` B-spline provider: per-label rigid surface
ICP using ITK components, smooth whole-map fitting with exterior soft anchors,
missing-ROI policy, bounded corrections and native rollback/continuation. Shared
CLI/JSON/Nanobind implementation, Python dictionary helper and HTML stage controls
are coded. Tiny translation/opposite-piece-motion geometry checks, UI controls
and wrapper isolation pass. Separate frozen owner handoff `roi-surface-01` builds
only affected CPU targets and checks stage recovery, Python arrays and defaults;
matching passed UI evidence is reused. Optimized integration and real-data quality/
total runtime remain pending. This initializer is not exact PRR, an articulated
model or a diffeomorphic polyrigid transform. Keep automatic calibration, paired
surface stages and sampling-retry composition disabled until implemented and
validated. No patient runs, cached-result changes or speed claims. See
`docs/roi_surface_stage.md`; remaining anatomical/release gates stay open.

### Oxford owner refinement completed / scoped pass — 2026-12-27

`oxford-ft1025-02` completed: all 304 frozen fingerprints and eight artifact hashes
match. Rigid, similarity and final B-spline accepted without fallback; guidance
Dice improves 0.6091/0.6609 → 0.6666/0.7200, saved-grid minimum J 0.792546 with zero
nonpositive samples. Saved labels replay exactly and the termination map matches
the saved result at 27 probes. CPU registration/output time 7.60 s, peak RSS
111.95 MiB. This is a scoped 2 mm coarse-map refinement pass, not independent
accuracy or release acceptance. Both B-spline levels hit iteration caps. History
omits ten intermediate states but retains the final map; shared display scaling
makes native moving panels dark. Supplemental contrast-aware review uses existing
artifacts only. See `docs/oxford_smoke_owner_review.md`; next debug work should reuse
these artifacts for separate display windows and budget handling. No patient reruns.

### Oxford initialization failure reviewed / refinement handoff — 2026-12-27

Owner `oxford-ft1025-01` built successfully and passed both selected native tests.
Required ROI initialization rejected all candidates before the requested stages;
no final map was written. Read-only centroid screening reproduces HD95 32/40 mm
against the unchanged 30 mm bound. Preserve that failure. Prepared `-02` with the
frozen historical coarse map and unchanged registration safeguards, reporting its
coarse baseline separately. Native source/artifact hashes match, so reuse the
passed build/tests rather than rebuilding or repeating them. New JSON dry-run
and 304 frozen-file checks pass; no registration launched. See
`docs/oxford_smoke_test.md`. From-scratch ROI recovery and useful final deformation
are not accepted by this preparation.

### Oxford owner smoke handoff — 2026-12-27

Prepared one new FT1025 2 mm CPU test at
`build-v21-validation/oxford-ft1025-01`: frozen independent sources/build, cache
fingerprints, targeted native gates, ROI initialization, rigid → similarity →
30 mm B-spline, safeguards, history/PNG overlays and guidance/Jacobian summary.
Preparation/dry-run checks pass; no build or registration launched. Run under owner
control after other validation jobs finish. This does not validate the earlier
manifest mismatch or implement planned anatomical providers. See
`docs/oxford_smoke_test.md`; retain all prior patient results and release gates.

### Owner anatomical scope and ITK 5 reuse — 2026-12-27

Owner requested one expert configuration layer plus guided task profiles, PRR,
locally rigid deformation, polyrigid/polyaffine and articulated models before
declaring the intended feature set complete. Track these as requested anatomical
candidate milestones rather than silently treating their earlier post-release
classification below as final. They are not implemented/accepted by this entry.
Retain all existing numerical, useful real-data recovery, resource, installation
and usability gates. Prefer maintained ITK 5 facilities and reviewed optional
packages; do not rewrite available algorithms without a demonstrated missing piece.

Reviewed the vector-valued optimizer question: the current consistent scalar
multi-metric objective is appropriate for nonrigid line searches.
`MultipleValuedNonLinearOptimizer` is not a replacement based on the number of
metrics, and `ObjectToObjectMultiMetricv4` changes derivative combination semantics.
Identified Polaffini and elastix rigidity components as evaluation candidates,
not integrated features. Keep the active `stage-safeguards-02` source fingerprint
unchanged while owner compilation runs; this pass updates documentation only.
See `docs/anatomical_registration_and_itk5_plan.md` for evidence, interface contract,
dependency review, implementation order and affected-only data acceptance.

Integrity follow-up: 250/258 source fingerprints match the owner manifest; eight
differ from committed HEAD with no working-tree source edits. Exact-current-source
runtime acceptance is blocked by provenance, independently of eventual test results.
Preserve the existing batch; reconcile sources/artifacts before preparing a fresh
owner-controlled validation output. This documentation pass launches nothing.


### Optimizer catalog and repeated linear corrections — 2026-12-27

User requested ITK optimizer coverage and repeated transform stages. Added eight
native optimizer families for linear stages, transform-specific restrictions,
private stochastic seeds, bounded exhaustive grids/best-point return and explicit
unknown reporting. Added compose handoff retaining upstream scale/shear through
rigid/similarity corrections, positive per-axis scale stages, HTML controls and
Python `configure_sequence`. Defaults for existing explicit requests remain intact.
Five browser workflows pass; native rebuild/runtime/quality gates remain pending.
Updated owner handoff defaults to `build-v21-validation/stage-safeguards-02` and adds
two targeted native tests. No owner or patient run launched. See
`docs/optimizer_and_sequence_expansion.md` for exclusions, full example, validation
scope and bounded variable-selection/Lyapunov research order. Optimizer availability
is not a demonstrated speed/recovery improvement or automatic preference.


### Stage safeguard implementation and usability — 2026-12-27

User authorized implementation with owner-run validation. Added opt-in independent
bidirectional `checkpoint_scope: stage_pairs`, preserving both accepted maps across
rejection/continuation, plus backward-stage optimizer preflight. Added native
forced-backward-rejection regression, Python configure/explain helpers and visible
HTML stopping/fallback controls. Four browser and five prior-extension Python
helper checks pass; current native rebuild, paired tests and combined CPU/GPU
acceptance remain pending. Run `python3 run_safeguard_validation.py --execute
--gpu-build build-v21-gpu` as one shell line. No owner batch was launched.
See `docs/stage_safeguard_execution.md` for the complete phased plan, usability
gates, smart-stopping sequence and saved-result review. General per-stage policies,
ordered retries and in-loop Dice/attractor stopping are not yet implemented.


### Proposed composable stage safeguards — 2026-12-27

Plan a shared native policy layer for explicit observations, acceptance and bounded
recovery, with independent bidirectional stage-pair checkpoints before broader
optimizer hooks. CPU/GPU placement, required terms and anatomical criteria must
remain explicit through every retry. HTML/Python/CLI share capability validation
and returned-map provenance. This is a proposal, not implemented functionality or
release acceptance; existing defaults and owner gates remain unchanged. See
`docs/stage_safeguard_plan.md` for delivery order and acceptance checks.

### Release stabilization pass — 2026-12-27

Confirmed Python defects are corrected: primary ROIs retain in-memory channels,
and config resolution preserves paired ROI file references. Calibration validates
accepted map artifacts/fingerprints, explicit Dice guidance and integer caps;
unsupported landmark initializer probes reject clearly. The HTML now exports
separate automatic/expert calibration requests and commands with metric-specific
controls. One sparse-probe export comparison preserved values exactly while
avoiding a discarded dense field; no whole-registration speed claim. A fresh
isolated CPU Python installation passes 33 config-parity checks and 20 targeted
Python/Pyable tests; 3 browser checks pass. The default environment remains older.
Core numerical/owner evidence is retained. Supported real-image recovery/resources,
matching GPU/final wheel acceptance and owner usability remain release gates.
See `docs/pre_release_completion.md`; no release approval or patient reruns.


### Optional continuation after a rejected stage — targeted native check

Owner requested that a rejected stage be skipped so subsequent independent stages
can try the last acceptable map. `continue_after_rejection` is opt-in and leaves
the default stop policy intact. Every later stage is checked against the same
quality criteria; rejection/rollback reports and attempted-stage diagnostics remain
visible. Joint symmetric/bidirectional runs remain atomic. The tiny native test
verifies rejection, exact restoration, later acceptance and report retention; no
patient registration was run. `real_simple.json` explicitly enables the option.
The GPU-enabled CLI was rebuilt and the updated JSON passed a dry run. The
Python extension requires a rebuild to use this option. No GPU/patient run was
performed. See `docs/anatomical_safeguards.md`.


### Full-resolution Dixon owner review — rollback pass, deformable quality pending

All four jobs completed and 21 frozen fingerprints match. Every returned map was
an earlier checkpoint: image/ROI-init B-splines were rejected for 1.6855%/1.6484%
sampled folding; ROI-guided and automatic stages rolled back to the same rigid
initializer after ROI regression. Thus reported zero folding is for fallback maps,
not a deformable-registration pass. Automatic three probes selected equivalent
initializers; the fixed scaled-similarity/B-spline path was not reached on this
pair. Real-image useful deformable output/release scope and installed packaging
remain owner gates. No tests or registrations were repeated. See
`docs/dixon_anatomical_final_review.md` and
`docs/validation/v21_dixon_anatomical_owner_review.json`.


### Owner anatomical results reviewed — corrective profile fix; Dixon prepared

The four-job synthetic batch is complete with frozen hashes verified. The 0.536/
0.620 mm results are final B-spline maps, not initializer-only errors. Automatic ROI
returned its 0.78756 mm initializer after correctly rejecting a worse-ROI similarity
stage; mapping equality was verified from saved maps. Automatic image had no map:
its candidate and two ROI probes hit the same confirmed incompatible residual
B-spline/regularization error. Automatic profiles now use the existing approximate
initializer; a scaled-similarity targeted check passes. No successful jobs were rerun.

The final full-resolution affected Dixon batch is prepared, not run:
`/data/PROJECTS/mplus-regression/runs/handoffs/v21-dixon-anatomical-final-01/run.sh`.
See `docs/anatomical_auto_owner_review.md` for ranking, rollback, exact settings,
limitations and validation status. Freeze features; complete owner quality and
installed-package release review. Do not merge, tag or publish without approval.


### Anatomical integration handoff — prepared for final owner review

ROI-first selection, best-acceptable returned-state safeguards and bounded simple
calibration are implemented and targeted-tested across native/JSON/CLI/Nanobind/
Pyable and offline history. The new four-job affected-only synthetic owner batch is
`v21-anatomical-auto-01`, pinned to `4e90280` with 24 verified frozen files. Run only
under owner control: `/data/PROJECTS/mplus-regression/runs/handoffs/v21-anatomical-auto-01/run.sh`.
It has not been executed. Existing successful batches/results are preserved.
See `docs/anatomical_workflow_integration.md` for changed-path review, evidence,
exact commands and limitations. Required implementation is ready for owner
validation, not release acceptance: integrated recovery/resources, focused new
real-image paths and final installed packaging/build checks remain owner gates.
Do not restart completed audits, add experiments or merge/tag/publish.


### ROI-first automatic workflow — targeted integration pass

Native finite fast/balanced/accurate profiles now share one deadline/RSS-controlled
physical ROI initializer and normalized guidance across all probes. Expert explicit
pipelines retain precedence. Exact returned-checkpoint QC, best anatomical rollback,
resolved settings and transform/input hashes are retained for replay and resumption.
CPU auto preference remains conservative; no experimental sampling/stopping promotion.
Affected native module/CLI/renderer builds pass, plus tiny Pyable/history/label-path
replay and coordinator checks. One 8³ actual workflow completed in 1.1085 s with
8.9e-16 mm known-translation probe error; this is orchestration evidence, not patient
recovery or a general speed claim. See `docs/calibration.md` and
`docs/validation/v21_roi_autoconfiguration.json`. Continue affected-only owner handoff
preparation; final patient quality, installed packaging and release remain owner gates.


### Anatomical returned-state safeguards — targeted native pass

All-attempt and exact returned-checkpoint QC are now separate. Optional unchanged-
default guards reject optimizer failures and ROI-score regression, preserving the
best accepted anatomical map and atomic directional fallback. The saved native cap
text is correctly distinguished from real failure; caps are not convergence. A
short positive-J deformation is rejected specifically for worse ROI quality and
rolls back exactly (1e-12 mm), with both accepted/rejected provenance retained.
No previous successful rollback tests were repeated. Continue budgeted automatic
workflow integration and affected interfaces/owner validation. See
`docs/anatomical_safeguards.md` and
`docs/validation/v21_anatomical_safeguards.json`.


### ROI-first native initializer — targeted physical checks pass

The shared native selector compares an image-geometry reference, equal-label
centroid translation, reliable proper centroid rotation and bounded existing
label-distance rigid refinement. Different ROI/image grids normalize once; missing
or unreliable guidance reports image fallback, while explicit transforms/strategies
take precedence. Legacy explicit defaults remain unchanged. A tiny known .3-radian
rotation and [4,-2,2] mm translation is recovered within 1e-8 mm with differing
image/label grids; ambiguous/missing/mismatched and JSON checks pass. This is coarse
guidance evidence, not patient accuracy. Interface build/owner quality gates remain
pending. Continue anatomical returned-state safeguards and shared time-budgeted
autoconfiguration. See `docs/anatomical_initialization.md` and
`docs/validation/v21_roi_initialization.json`.


### Computational owner batch reviewed — six completed, scoped partial pass

`v21-compute-history-01` completed all six jobs; immutable hashes match. Monitoring
and history preserve the reference map exactly. Frozen anatomical sampling improves
known-flow mapping RMS 0.5552 -> 0.4934 mm with zero sampled folds; hybrid matches
CPU within 9.15e-12 mm but is slower and uses more RAM. No automatic preference.
Early stopping never triggered, and all levels hit iteration caps; do not claim
convergence or early-stop recovery acceptance. Offline history/BMP/GIF passes.
No registrations were rerun during review. See `docs/computational_owner_review.md`
and `docs/validation/v21_compute_history_owner_review.json`. Preserve incoming
stable-release priorities: ROI-first automatic initialization, bounded calibration
and anatomical fallback remain required, alongside final owner validation. Earlier
completion notes describe their scoped work, not completion of the revised release.


### Frozen computational owner handoff — prepared, not executed

`v21-compute-history-01` contains six affected-only synthetic profiles and 26
verified immutable files, pinned to implementation commit `30e2156`. It compares
reference, report-only motion, optional stopping, anatomical sampling, optional
hybrid sampling and history/offline rendering. Completed jobs resume without a
registration subprocess; comparison JSON/CSV/Markdown preserve caps and failures.
Owner command: `/data/PROJECTS/mplus-regression/runs/handoffs/v21-compute-history-01/run.sh`.
Both earlier frozen protocols remain untouched. No owner batch, patient registration
or full suite was executed. Changed-policy quality/GPU integration and final
current-source packaging remain owner release gates; do not merge/tag/publish.
See `docs/computational_owner_validation.md` and
`docs/validation/v21_compute_history_handoff.json`. Independent scoped implementation
is complete; retain optional transformation experiments as deferred and do not
restart accepted numerical work or performance repetitions while owner gates pend.


### Offline/efficiency integration — targeted interfaces pass; owner gates pending

Affected CUDA-enabled module, modern CLI and native renderer builds pass. Tiny
CLI/JSON and Nanobind/Pyable history/provenance/BMP/GIF checks pass; the separately
installed renderer matches its build artifact. Explicit bounded calibration probes
for experimental sampling/stopping preserve candidate/time/memory caps and QC-first
ranking. No automatic preference or patient recovery acceptance is granted.

Confirmed integration fixes: defer root backend context validation until inheritance,
keep invalid CPU placement rejection, remove an unused reserve before anatomical
memory checks, reject invalid unsigned byte budgets, and leave unproven matching
RSGD/VNL boundary/final objective values null in history without extra evaluations.
Existing report values and registration defaults are preserved. Targeted resource,
provenance and completed-job reporting checks pass. See
`docs/validation/v21_offline_efficiency_interfaces.json` and
`docs/v21_continuation_review.md`. Optional transformation experiments remain deferred
outside release gates; do not start another optimization campaign. Prepare the new
affected-only computational handoff, retain both existing frozen protocols, and
leave full suites/wheel and changed-policy recovery to the owner.


### Accepted-step convergence monitoring — targeted native pass

Optional bounded motion/progress/reversal reporting shares offline history and
cached diagnostics, with no extra objective calls. Native independent LBFGSB/RSGD
can stop on explicit motion patience; defaults remain disabled. A tiny known-flow
check preserves report-only values, evaluations and mappings and verifies two-level
LBFGSB stopping/budget restoration. Joint/SVF/LBFGS/CG accepted physical monitoring
is explicitly unavailable; unsupported early stopping rejects. This heuristic does
not replace anatomical QC. Owner recovery/performance acceptance remains pending.
See `docs/convergence_monitoring.md` and `docs/validation/v21_convergence.json`.


### Optional frozen anatomical sampling — targeted CPU check

MI/NMI accept `sampler: "anatomical"` with gradient, fixed-label boundary, residual
and >=5% uniform quotas, frozen at each resolution initialization. Defaults and
legacy mask semantics remain unchanged. This new mode uses hard fixed-mask
eligibility and an explicitly biased objective; no recovery/speedup acceptance.
Native fixed-list MI value/gradient parity passes (1e-12); its inherited directional
derivative error is 0.0318004 on this fixture, not an exactness pass. Negative and
insufficient auxiliary memory budgets reject clearly. CUDA/new-policy recovery
remain pending; exclude this sampler from automatic preference. See
`docs/anatomical_sampling.md` and `docs/validation/v21_anatomical_sampling.json`.


### Milestone 0 implementation — 2026-12-22

Native lightweight history and the separately installed `mplus-debug` renderer are
implemented. Debug callbacks no longer warp/export/render volumes or reintegrate SVF.
Complete native maps and velocity/grid/squaring state replay offline; original input
fingerprints/references or one-time optional snapshots cover in-memory inputs.
Chronology distinguishes repeated stages, levels, accepted native iterations,
quality rejection/rollback and the returned map. Count/byte exhaustion is explicit.

Tiny targeted native checks pass for repeated rigid/affine/rigid/similarity/B-spline,
multiresolution, on/off metric/evaluation/mapping invariance, composed and directional
replay, SVF coefficients, native symmetry, actual QC rollback and budget exhaustion.
The fixture added ~47.5 ms recording wall time and 213,074 bytes; 30 offline BMP frames
rendered in ~0.277 s and animated successfully. These are not patient-scale claims.
See `docs/offline_debug.md` and `docs/validation/v21_offline_history.json`.
Affected native CLI/JSON, Nanobind and Pyable interface validation now passes;
full current-source package/suite acceptance remains owner-run (see integration evidence).

Both existing owner handoffs are available and their frozen hashes validate:
`v21-corrective-rc-02` (7 jobs), `v21-metric-optimizer-01` (14 jobs). Neither was rebuilt,
executed or polled. RC-O is complete; do not repeat its successful tests/audit.
Continue with measured computational bottlenecks; retain all prior evidence.

### First measured efficiency component — sparse label Jacobians

The tiny fixed MI/MSE/NGF/label profile found label derivative evaluation dominant
(152.5 ms). Native local cubic support and the existing sparse-transform interface
replace per-sample dense Jacobians; general transforms retain their dense fallback.
Rotated/anisotropic B-spline and dense-flow gradients agree exactly with that fallback;
nonzero directional checks pass. Physical terms reuse the same support primitive.
One before/after registration improved 0.713 s to 0.254 s with identical mapping,
quality, evaluation counts and capped termination. Peak RSS stayed 29,276 KiB.
Do not generalize this speedup or claim measured RAM/VRAM reduction. See
`docs/computational_profile.md` and `docs/validation/v21_sparse_labels.json`.
Continue equivalent shared evaluation work from measurements; no RC-O re-audit,
patient run or optimizer tuning is authorized by this performance result.

### Shared evaluation-local B-spline support

Label map evaluation and its sparse derivative now reuse the same native cubic
support within one sample; there is no cross-evaluation cache to invalidate. Dense
reference/FD checks pass. The third/final local profile measured 17.4 ms label work,
0.170 s capped registration and 0.309 s complete native work, with baseline-exact
values, label gradients and mapping probes. Peak RSS 29,404 KiB does not establish
RAM improvement. Three short profile executions total; prepare owner-run timing for
further changes. Evidence: `docs/validation/v21_shared_support.json`.

## Prior release scope and longitudinal pilot (historical; R1–R5 supersede ordering and scope)

### Release objective

Deliver a reliable, fast and easy-to-use medical image registration package that a
new researcher can install and use with two images, without expert parameter tuning.
The autoconfigurator, ROI-first anatomical initialization and anatomical
registration/fallback are central release capabilities. Preserve frozen v2.0, existing explicit configurations and
scientific defaults. Expose one shared implementation through CLI/JSON, Nanobind
and Pyable. The new automatic workflow may select documented, validated presets
and safeguards explicitly.

Completed continuation evidence: offline history, sparse/shared support, optional
frozen sampling, accepted-step monitoring and bounded expert calibration probes
are preserved. Their owner synthetic batch has now completed; see
`docs/computational_owner_review.md`. The subsequent ROI-first, anatomical fallback
and automatic workflow implementation now has targeted integration evidence; see
`docs/anatomical_workflow_integration.md`. Reuse passing evidence. Remaining release
work is owner recovery/resource and installed-package validation, not a repeat of
completed implementation.


This section defines current release scope and scheduling. Earlier milestone
descriptions and evidence below are historical records. Do not restart completed
RC-O, offline history or sparse-support work. Reuse recorded tests and frozen
owner batches. Keep unresolved limitations visible and experimental paths out of
automatic selection.

### Required for the stable v2.1 release

| Priority | Capability | Acceptance for v2.1 |
| --- | --- | --- |
| P0 | Autoconfigurator | Simple image-only and optional ROI-guided workflow; bounded time/memory; useful compatible configuration and replayable JSON; explain outcome and failures |
| P0 | ROI-first initialization, anatomical registration and fallback | Prefer validated paired-ROI initialization in automatic mode; use current label/distance objectives, explicit anatomical and deformation checks, and return the best acceptable checkpoint or clear failure |
| P0 | Numerical and execution reliability | Correct physical composition, compatible metrics/derivatives/optimizers, repeatable sampling, trustworthy status; validated CPU and selected CUDA/hybrid paths |
| P1 | Speed and memory | Reuse shared computations where measured benefit warrants it; sparse local-support and implicit derivatives where needed; conservative automatic backend placement |
| P1 | Usable visualization | Installed offline mplus-debug, complete composed history, historical BMP export and animation, no debug rendering in optimization |
| P1 | Community adoption | Simple CLI and Python examples, reproducible configuration, installable builds, clear supported-feature and limitation documentation |
| P0 | Final owner validation | Focused real-image comparisons and one final build/package/interface review; no cohort-wide testing |

All required capabilities must work together in an ordinary user workflow.
Unsupported experimental configurations may remain explicit options with warnings.
Their separate limitations do not block independent release work if the supported
default and automatic paths exclude them. Do not declare unacceptable folding,
failed line searches or an unsupported backend to be successful registration.

### Required workflow scope — implemented; owner acceptance pending

The two capabilities below now share the implementation described in the opening
integration evidence. Preserve their scope and existing results; address confirmed
defects from owner review without reopening completed work. Reuse the shared registration
library, calibration engine, label-distance metrics, physical transforms, ROI
acceptance/rollback and offline history. Avoid creating another independent
registration engine or tuning framework.

#### 1. Reliable ROI-to-ROI registration and anatomical fallback

- Support ordinary image-only registration without masks. When corresponding fixed
  and moving label maps are supplied, validate label identity, nonempty support,
  physical geometry and image/mask association. Do not infer anatomical identities
  from integer labels. Handle missing labels explicitly. For the known Dixon pair,
  label 1 is acetabulum and label 2 femur.
- **ROI-first initialization is required in automatic mode.** If valid corresponding
  fixed/moving ROIs are available, prefer an anatomical initializer over image-only
  initialization. Respect an explicitly supplied initial transform or initialization
  strategy; retain existing explicit configuration defaults. With no usable paired
  ROIs, or if the anatomical candidate fails its checks, use the documented
  image-based geometry/intensity initializer and report why. Do not silently trust
  inconsistent masks or confusing anatomical orientations.
- Start cheaply in physical coordinates: use corresponding per-label centroids and
  suitably weighted moments to propose translation and, only when sufficiently
  constrained, proper rigid orientation. Avoid treating ambiguous or degenerate
  principal axes as reliable rotations, reflections or unsupported scaling; use
  conservative candidates and compare their anatomical quality. Use the existing
  signed-distance/label objective for a bounded coarse ROI-only rigid refinement
  (similarity/affine only where justified). Keep label correspondence explicit;
  avoid unintentional dominance by large labels. Reuse native geometry and transform
  APIs rather than implementing a second registration engine.
- Validate the proposed initializer against an appropriate simpler/image-based
  reference using overlap, surface distances and plausible physical motion. Compose
  the accepted initializer before image or image-plus-label refinement in the
  correct fixed-to-moving physical mapping convention; do not repeatedly resample
  the original moving image. Retain the evaluated anatomical state as a possible
  fallback checkpoint if it passes the acceptance policy. Allow existing tissue-aware
  priors during subsequent refinement. An initialization score is not proof of
  registration accuracy.
- Establish an explicitly evaluated acceptable checkpoint before risky refinement
  where feasible. Compare accepted and proposed stages with consistent quality
  criteria, including per-ROI Dice and surface distances in mm (ASSD/HD95), shape,
  volume, tissue strain and sampled Jacobians as appropriate. Preserve existing
  thresholds and explicit configuration behavior. Document the policy enabled by
  automatic presets; do not silently relax safeguards.
- Reject unacceptable refinements, return the exact last/best accepted composed
  transformation in the correct physical direction, and resample original data.
  For symmetric stages keep both directions consistent with the selected checkpoint.
  If no state qualifies, report a clear failure or an explicitly labeled
  unacceptable result; do not silently treat an unchecked initialization as success.
- Record attempted stages, backend, stop reasons, available quality measures,
  acceptance decisions and rollback events in the result and history. Keep
  guidance-label overlap distinct from independent validation. Intersubject bone
  shape differences and absent or unreliable ROIs must not imply exact rigidity.
  Sampled positive Jacobians do not establish global topology.
- Verify the existing native rollback evidence first. Add only missing small
  tests for ROI-first initialization with known physical motion and differing image
  grids, ambiguous or invalid ROI fallback, explicit initial-transform precedence,
  ROI-only recovery, mixed guidance and rejection returning the accepted composed
  map. Reuse existing checks and combine cases in a tiny phantom rather than
  creating a large matrix. Include the ordinary image-only workflow.

#### 2. Autoconfigurator as the main user entry point

- Consolidate the existing hardware-aware bounded calibration into a simple
  documented workflow. Required inputs are fixed/moving images, with an optional
  preset or time budget and optional corresponding ROIs. Prefer a small set of
  understandable speed/quality presets (fast, balanced, accurate) and retain
  existing expert JSON overrides. Reuse existing parameter names and interfaces
  wherever possible. Avoid exposing many new flags.
- Use finite seeded low-resolution probes and progressive refinement within a
  stated total calibration budget, including candidate setup, evaluation and
  failed attempts. Include ROI-first initialization and any fallback probe in
  the same budget; reuse an accepted initializer across calibration candidates
  with matching inputs and settings. Preserve bounded candidate counts and conservative memory
  accounting. Clearly distinguish the calibration budget from the subsequent
  full registration runtime; do not promise an unmeasured execution time or
  global optimum.
- Select meaningful combinations of validated metrics and weights, fixed
  balancing, optimizer and step/scale settings, pyramid, sampling density,
  B-spline knot spacing, regularization and CPU/CUDA/hybrid placement. Search only
  feasible profiles and parameters that matter for the chosen stages. Use hardware
  capability and observed workload costs. This does not require a Cartesian grid
  or an unrestricted per-parameter search. Automatic pipeline synthesis is deferred.
- Rank acceptable candidates on comparable independent evaluation sites and
  available anatomical/deformation QC, then cost. ROI-derived scores may guide
  selection when supplied but are not independent accuracy evidence. With no
  ROIs, use appropriate image and deformation diagnostics and report unavailable
  anatomical measures. Reject failed or anatomically unacceptable candidates
  before ranking. Use the robust accepted simpler/ROI-guided state if a refinement
  fails. Keep CUDA NGF and unvalidated optimizer/metric combinations out of auto.
- Return a reusable resolved JSON configuration, original input geometry and
  provenance, selected initialization strategy and actual initial transform (or
  reproducible transform reference), reasons for any initialization fallback,
  selected and rejected candidates, actual backend, quality, stop
  reasons, time/memory evidence and fallback outcome. Record failure explicitly
  if no candidate passes the documented criteria. Keep normal registration
  and direct expert configuration available without calibration.
- Demonstrate the same documented calibration and registration path through the
  installed CLI and native Python/Pyable interfaces, with and without ROIs.
  Verify deterministic selection for fixed seeds and fixed probe budgets where
  feasible; wall-time-limited selection may vary with hardware and load. Add
  short targeted budget, invalid-input, rejection and config replay checks.
  Prepare larger quality/performance comparisons for owner execution only.

### 3. Computational efficiency — measured gains and bounded scope

The existing profile and sparse label/local-support improvements are accepted
targeted evidence. Reuse them; do not repeat their three short timing executions.

- Audit remaining shared interpolation, transformed points, spatial derivatives,
  B-spline support and Jacobian work across compatible metrics/channels. Implement
  reuse when evaluation semantics are equivalent. Keep state, image, geometry,
  sampling, interpolation, derivative convention and boundary treatment in cache
  identity. Preserve warp-then-gradient NGF semantics and independently sampled
  metrics. Invalidate correctly across optimizer trials, levels and rollback.
- Shared interpolation is a release requirement when profiling demonstrates
  substantial opportunity for end-to-end speedup. A roughly 20% reduction from
  the matched current mixed-metric baseline at equivalent mapping and quality
  is a practical screening target, not a guaranteed speedup or a hard universal
  threshold. If profiling shows little remaining gain, document the cost and
  retain the already validated optimizations. Do not delay release for speculative
  kernel rewrites.
- Preserve sparse B-spline support, implicit histogram derivatives where validated,
  conservative memory budgets and existing CPU/CUDA/hybrid selection. Avoid
  dense parameter-by-histogram allocations when a compatible implicit or sparse
  implementation is available. Use memory-aware fallback and report actual
  execution. Full GPU coverage is not required.
- Reuse the current multiresolution pipeline and seeded gradient/stratified
  sampling. Keep samples and weights fixed during line searches. Basic stopping
  criteria and truthful termination reporting are required. Residual-driven
  resampling and dynamic optimizer/metric adaptation are post-release extensions.
- Measure complete registration time including setup, transfers, cleanup and
  final warp, memory scope, accepted/evaluated steps, recovery and sampled
  topology at matched configuration and quality. Compare equivalent objectives
  with numerical parity checks; compare changed objectives on independent sites.
  Prepare any further substantial timing comparisons as an owner-run handoff.

### 4. Stabilize, simplify and validate existing implementation

- RC-O implementation is complete at the targeted-check level. Preserve named
  derivative strategies, bounded fixed balancing, native optimizer compatibility
  checks and current defaults. Use existing evidence. Address only confirmed
  release-critical defects or incompatibilities revealed by relevant new tests or
  owner results. Keep approximate MI/NMI/GD/NGF derivatives and experimental paths
  accurately documented. Do not substitute numerical parity for recovery.
- Preserve the common physical multistage pipeline and verified complete-map
  composition, normal final output, symmetric/SVF safeguards and transform reuse.
  Consolidate redundant multilevel affine code only if equivalence is established
  with a small targeted test; otherwise leave it as a compatibility path.
- Milestone 0 offline history and the native mplus-debug executable are already
  implemented. Preserve complete-map chronological replay, byte/count budgets,
  original input provenance, rollback events, optional annotations/NIfTI output,
  historical BMPs and deterministic rendering. Finish the remaining installation
  and native Python/Pyable integration validation. Do not reimplement the renderer
  or move image generation back into optimization.
- Deliver concise examples of a two-image registration, automatic calibration
  and JSON replay, ROI-only and image-plus-ROI registration with fallback, label
  propagation and offline BMP animation. Use supported API/CLI syntax verified
  from installed software. Document supported settings, approximate derivatives,
  backend limits, failures, budget semantics and reproducible installation.

### 5. Final owner validation and release

- Reuse frozen owner handoffs v21-corrective-rc-02 and v21-metric-optimizer-01.
  They are prepared, and the owner runs/reviews their pending results independently.
  Never repeat compatible completed jobs.
- Prepare one final resumable owner batch covering affected components and the
  integrated workflow. Reuse cached references. Use a Dixon C-5/C-6 multilevel
  example with water-only control, water/fat channels, optional ROI guidance,
  rollback/quality decisions, bounded autoconfiguration, resolved config replay
  and BMP review. Include image-only and ROI-guided paths without claiming the
  guidance masks are independent ground truth. Final Oxford checks are limited
  to FT1025 and FT1054. No full cohort or repeated successful patient runs.
- Review full CPU/GPU builds, relevant CTest and Pyable tests, installed wheel,
  CLI/JSON/transform/history interoperability, user documentation and attribution
  once at the final release gate. Document available quality, performance,
  convergence, resource measurements and limitations separately. Use appropriately
  validated automatic profiles; withhold release approval when required workflows
  fail. Do not merge, tag or publish without owner approval.
- During development, use only affected short native tests and tiny synthetic
  fixtures, targeting approximately 30 seconds per local check. No polling,
  exhaustive searches, repeated full-suite builds or patient registration by the
  agent. Prepare expensive tests as immutable resumable owner handoffs and
  continue independent work.

### Post-release development — optional and nonblocking

These are valuable extensions, but none are required for stable v2.1:

- **Attractor-inspired registration stability monitoring and optional pyramid
  advancement.** BioLearner's `AttractorMonitor` / `StabilityMonitor`
  ([source](https://github.com/erosmontin/biolerner/tree/main/training)) classify
  rolling training-loss variance, gradient norm, parameter velocity and validation
  trend; they do not calculate a Lyapunov exponent or establish a strange attractor.
  Adapt only the transferable signals to registration: rolling objective progress
  or variance, accepted physical transform motion and step reversal, plus cached
  gradient diagnostics when already available. Registration has no independent
  validation-loss stream, so do not synthesize or label one as validation loss.
  First deliver an opt-in stability/plateau report and stop rule for supported
  independent optimizers. A stable plateau may end the current level early and
  proceed to the next already configured finer pyramid level; preserve current
  defaults, optimizer state rules, QC/rollback and unsupported-mode rejection.
  Treat oscillatory/unstable classifications as diagnostics initially; defer
  step-size, metric-weight and optimizer changes until separately bounded and
  validated. Call this attractor-inspired stability monitoring, not a Lyapunov
  test. Existing `ConvergenceMonitor` and accepted-step observer are the C++ base;
  the rolling monitor is cheap on CPU and does not require new GPU kernels.

  Available algorithm references are [TISEAN](https://www.pks.mpg.de/tisean/Tisean_3.0.1/docs/contents.html),
  which estimates Lyapunov exponents from time series; [ChaosTools](https://juliadynamics.github.io/DynamicalSystemsDocs.jl/chaostools/stable/lyapunovs/),
  which documents tangent-space exponent calculations; and [UVaFTLE](https://link.springer.com/article/10.1007/s11227-022-05017-x),
  whose C/OpenMP/CUDA implementation computes finite-time Lyapunov fields from flow
  maps. These are research references, not drop-in optimizer stop rules: their
  state/flow-map assumptions differ from Mplus's optimizer trajectory and pyramid.
  A genuine optimizer Lyapunov estimate would require a defined update-map tangent
  or controlled nearby optimizer trajectories, including optimizer history, and
  must be evaluated separately for cost and usefulness.
- Adaptive residual/ROI sampling throughout optimization; dynamic metric weights,
  step-size and optimizer switching at safe checkpoints. Reuse registration history
  and preserve accepted anatomy and objective consistency.
- Budgeted automatic transformation-sequence selection, including rotation-only,
  translation-only, scaling and repeated stage probes.
- ROI-driven polyrigid and articulated initialization, mesh/point-set registration
  using maintained ITK facilities where appropriate, smooth velocity blending and
  joint-interface safety checks. Validate local rigidity, clearance, inverse error
  and topology on a two-structure known-motion phantom before patient use.
- Optional TotalSegmentator integration through Pyable or an external workflow,
  with explicit paired-label mapping, provenance, segmentation quality control and
  modality-appropriate segmentation. Keep model dependencies out of the Mplus core.
- Further metric/GPU/optimizer expansion, more SVF acceleration, mixed precision
  and ITK6 migration in independent, evidence-driven iterations.
- The next scientific milestone is v2.2 longitudinal anatomical interpolation:
  known intermediate synthetic state and held-out real time point where available,
  uncertainty and temporal consistency, separating motion from appearance change.
  Pathology-aware modeling, foundation-model features, ADC-informed biophysics and
  reaction-diffusion/FEM can evolve afterward. Do not defer this scientific work
  until every experimental infrastructure idea is implemented.

---

## RC-O — metric composition and optimizer interoperability

Owner-authorized final scope (2026-12-22). This supersedes earlier feature-freeze
restrictions only for the work below; no unrelated algorithms/features are authorized.
Preserve frozen v2.0, existing defaults, accepted implementations and saved results.
Continue sequentially through independent components, commit locally, and do not
merge, tag or publish. A preparation/documentation step is not a completion gate.

1. Complete GD/Huber/Charbonnier/MIND diagnosis. Audit every existing metric's
   normalization, signs, physical geometry/units, interpolation, sampling and boundary
   conditions. Check individual and composed derivatives at nonzero deformation.
   Review existing soft-Dice/label/surface functionality before adding anything;
   avoid duplicate metrics and distinguish QC surfaces from differentiable costs.
2. Audit all three derivative modes and their mathematical assumptions. Use descriptive
   C++/JSON/CLI/Nanobind/Pyable names with numeric backward compatibility. Add opt-in
   fixed per-resolution metric balancing, bounded factors and near-zero protection.
   Investigate native ITK MultiGradientOptimizerv4; reuse maintained functionality
   where appropriate. Hold the objective and derivative weights fixed through separate
   calls, line-search trials and rejected iterations. Include physical priors,
   multimodal channels and actual CPU/CUDA placement in composition checks.
3. Review maintained ITK5 optimizers before custom work. Extend linear and nonrigid
   selection, preserving defaults. Enforce/document a compatibility matrix covering
   optimizers, combination strategies and fixed/reproducible sampling. Distinguish
   nonconservative direction heuristics from derivatives of scalar objectives.
4. Optional diagnostics: individual values, raw/effective gradient norms and weights,
   pairwise gradient cosines with undefined zero-norm cases explicit. Extend the
   existing finite-budget/hardware-aware calibration to consider optimizer and
   balancing choices without unrestricted searches or hidden default changes.
5. Short known-deformation synthetic checks only during development, including
   nonzero finite differences, split/joint call order, rejected trials, convergence,
   mapping error, Jacobians, runtime and memory. Reuse prior successes. Prepare one
   immutable resumable owner batch for affected configurations; no Oxford cohort,
   completed Dixon registrations, patient runs or exhaustive parameter tuning.

Completion requires implementation, mathematical/API audit, short targeted evidence,
documented limitations/compatibility, and a prepared owner handoff. Expensive tests
remain owner-run; do not launch/poll them. Existing corrective handoffs/results are
preserved and not silently replaced or assumed completed.

### RC-O implementation evidence — 2026-12-22

Descriptive modes and legacy numeric input compatibility are implemented. Optional
bounded fixed per-resolution balancing, effective-weight/cosine diagnostics, native
ITK optimizer dispatch and finite optimizer/balance calibration profiles are in place.
Defaults and frozen v2.0 are preserved. The compatibility matrix and metric audit
are in `docs/metric_optimizer_interoperability.md`; numerical evidence is in
`docs/validation/v21_metric_optimizer.json`.

Short nonzero checks pass for balanced composition/split calls/trials/priors and
legacy fixed-reference scaling. Actual M1200 mixed CPU/CUDA parity is 3.55e-15 in
value and 1.20e-14 in derivatives, with 1.87 MiB tracked owned device buffers (not
process peak VRAM). Inherited MI/NMI/GD and NGF derivative approximations remain
explicit limitations, distinct from composition/parity. Optional consistent NC/label
interpolation derivatives preserve legacy defaults. Soft Dice is not an existing
objective; reuse hard-Dice/surface QC and signed-distance costs without duplication.

Do not describe identity dispatch checks as recovery or completed owner validation.
The new affected-only resumable synthetic protocol is `--interop` in
`examples/validation/v21_framework_handoff.py`. No patient/Oxford/Dixon run or full
suite was repeated. Existing `v21-corrective-rc-02` is still pending and preserved.
Final optimizer/balancing convergence, resource comparisons, packaging and release
approval remain owner gates. Keep experimental paths out of automatic preference.
Do not merge, tag or publish.


Current owner-directed feature-completion sequence (authoritative; supersedes
older order, routine approval gates and v2.2 deferrals below):

| Order | Component | Current status |
| --- | --- | --- |
| 1 / RC-S | Symmetric/SVF robustness, memory efficiency, practical GPU acceleration | Compact SVF caches and targeted derivatives/interfaces PASS; real-image quality/resource limits remain; GPU work only where practical |
| 2 / RC-Q | ROI-aware anatomical/surface acceptance and automatic rollback | Implemented: tissue Dice/HD95/ASSD/shape/volume/strain/Jacobians; stage rollback and atomic pair rollback; native/CLI/NB/Pyable PASS, patient thresholds deferred |
| 3 / RC-D | Historical debug visualization, adaptive snapshots, animation | Implemented; targeted B-spline/symmetric/SVF/Pyable/animation PASS; LBFGS level-only |
| 4 / RC-M | LNCC; MIND or MIND-SSC; Huber/Charbonnier SSD; physical landmarks | Implemented independently: targeted derivatives and shared interfaces PASS; CPU terms in hybrid objectives |
| 5 / RC-X | Multi-image shared transform, independent geometries, per-channel metrics/masks/weights/spatial contributions | Implemented: independent geometries/masks/weights; targeted derivatives/Pyable PASS; weighted legacy estimators unsupported |
| 6 / RC-C | Hardware/time-budget calibration, optional ROIs, reusable JSON and quality reports | Implemented: native bounded plan, isolated worker budgets/QC/provenance/resume; targeted workflow PASS, owner registration validation pending |
| Final / RC-I | Dedicated mathematical/API/resource audit and resumable owner benchmark covering all supported metrics/transform families | After feature implementation; no release approval granted |

Prioritize feature completion before comprehensive optimization and validation.
Do not reopen completed milestones unless a confirmed defect affects subsequent
implementation. Preserve validated v2.0, defaults and completed CUDA components.
The existing RC-Q implementation remains complete in code; do not rebuild it merely
to satisfy the revised order. Commit each completed component independently and
continue sequentially without routine owner approval, stopping only for a genuine
blocking issue. Retain limitations honestly; full GPU coverage is not required.

Owner evidence: real-image Dixon runs at multiple resolutions are complete. All 18
registration configurations in the latest 2.5 mm `runs/dixon-lowres-05` batch executed
successfully. Saved timings demonstrate CUDA acceleration on the tested workload.
Folding, NGF trajectory parity, memory costs and other limitations remain open;
process completion is not anatomical/topology acceptance. These are exploratory
single runs, not universal speedup claims. Do not repeat completed patient runs or
reopen completed CUDA development gates for another tuning/validation campaign.
See [previous NGF/spatial review](docs/ngf_spatial_review.md) and
[compact SVF resource review](docs/symmetric_svf_resources.md) for preserved evidence.

Shared requirements: mathematically consistent physical-space objectives/derivatives,
composition and sampling; consistent value/gradient weights; CPU/GPU/hybrid support
and honest component placement; simple C++/JSON/CLI/Nanobind/Pyable interfaces.
Prefer maintained ITK5 where suitable; avoid new dependencies/duplicated paths.
Preserve topology guards and optional anatomical rejection. Calibration uses fixed/
moving images, optional corresponding ROIs, hardware/resources and a user time
budget, and returns reusable settings, quality reports and complete provenance.

Development testing is short and targeted, with analytical-vs-finite-difference
checks on the same small phantom. Expensive tests/registrations go to the owner as
immutable resumable scripts. No extensive tuning or repeated completed patient runs.
No automatic GPU preference for unresolved experimental paths without evidence.

After feature completion audit objectives/derivatives, metric normalization and
combined gradient scaling; transform/coordinate conventions; interpolation/boundary/
sampling behavior; multiresolution/B-spline refinement; CPU/GPU consistency and
memory; symmetric/SVF integration/Jacobians; ROI rollback/calibration methodology;
and API consistency/usability/documentation. Then prepare a final resumable owner-run
benchmark spanning **all supported metrics and transformation families**, with
structured quality, runtime, memory, Jacobian/inverse-consistency and termination
results and immutable provenance. Do not launch expensive registrations yourself.
No merge, tag or publication without owner approval.

## Historical development record

The current sequence above controls; retain the following evidence without
restarting completed milestones or reinstating superseded approval gates.

Owner scope: CUDA performance and memory improvement, authorized 2026-12-20.
Preserve the v2.0 scientific feature set, numerical definitions, defaults and
C++/JSON/CLI/Nanobind/Pyable interfaces. The current strategy explicitly adds the
listed metrics and multi-image features; other research expansion remains out of scope.

The accepted 00–10 history and separate v2 release evidence remain in the testing
workspace's `prompts/ROADMAP.md` and [v2 readiness](docs/release_readiness.md).
`v2-integration` at `58a998b` is preserved; work continues on `v2.1-dev`.
Historical `1.3` and `v2-dev` are unchanged. Release approval, merging, tagging
and publication remain owner-controlled.

| Gate | Scope | Status |
| --- | --- | --- |
| 21.0 | Existing CUDA audit, small CPU profile, architecture and test plan | Accepted by owner 2026-12-21 |
| 21.1 | Shared device/stream/memory/capability infrastructure; B-spline evaluation, interpolation and sparse derivatives | Accepted by owner 2026-12-21; recovery limitation and RAM increase retained |
| 21.2 | MI/NMI histograms and CPU-compatible derivatives | Owner-accepted parity/interfaces; M1200 workload speed/RAM FAIL retained; auto selects CPU |
| 21.3 | NGF, automatic eta and explicit precomputed mode | Component parity PASS; final mapping parity FAIL; experimental, auto CPU |
| 21.3h | Four execution modes, combined CPU/GPU derivatives and optional diagnostics | Targeted mixed objective, CPU-only and interfaces PASS; real-image mixed objective not tested |
| 21.3r | Dixon cubic-cache robustness and regularization memory | Owner accepts PARTIAL PASS; NGF trajectory and anatomical quality unresolved |
| 21.4 | Label distance metrics and spatial bending/rigidity | 21.4s unidirectional spatial CUDA targeted/phantom PASS; real performance pending; label objective work remains |
| 21.5 | SVF scaling/squaring, actual integration derivatives and inverse consistency | Pending |
| 21.6 | Historical debug visualization and adaptive snapshots / animation | Pending after SVF |
| 21.6a | Resampling, Gaussian smoothing and image pyramids | Retained integration work; no new scientific objective |
| 21.6c | Optional automatic time-budgeted calibration, provenance and diagnostics | Pending, opt-in; preserve defaults |
| 21.7 | Complete registration parity/performance, interfaces, CPU-only build and owner-run frozen cases | Pending |
| Release | Owner approval before merge/tag/publication | Not requested / not granted |

## Follow-up metric expansion (after the v2.1 feature freeze)

Owner-approved direction: expose selected maintained ITKv4 metrics as CPU Mplus
terms, starting with ANTS neighborhood correlation and joint-histogram mutual
information. ITK 5.4.8 is already the project dependency. Mplus currently composes
legacy metric interfaces, so add thin adapters that preserve its transform,
sampling, mask, derivative-sign, and objective conventions; do not bypass the
composite or silently change defaults. Keep these terms CPU-only initially and
report their execution placement explicitly.

Working-tree prototype now wires ANTS neighborhood correlation (radius default2)
and joint-histogram MI (20 bins default) through C++/JSON/CLI/Nanobind/Pyable metric
configuration, image channels, masks and the composite objective. Targeted CPU
build and phantom/config tests pass. Finite differences expose approximate ITK
derivatives (about0.008 ANTS and0.27 joint-MI on the current small B-spline fixture);
these options are restricted to RSGD and remain experimental. Spatial weight maps,
residual upstream chains, SVF and line-search optimizers are rejected. Compare with
NC/Mattes MI for runtime and alignment before broader use; no patient runs, GPU
claim, or default changes. ITK Demons is a later separate decision because its
documented local-support transform requirement does not match all current Mplus
transform families. Revisit GPU support only after CPU correctness and measured
benefit are established.

Work sequentially; commit each completed component independently and continue
unless a genuine blocking issue exists. New math requires CPU/GPU values/derivatives and finite differences
on the shared small phantom, actual GPU execution, whole-registration timing,
transfer overhead and peak RAM/VRAM; at most three short repetitions. Existing
regression suite at component milestone gates. Kernel timing alone is insufficient.
Keep the CPU optimizer unless measurements justify changing it. Retain device data
between evaluations; no dense parameter-Jacobian transfers. Device and mixed CPU
execution must be reported honestly. `auto`, memory limits and device selection
are implemented for eligible operations; limitations are documented at gate 21.1.

Gate 21.0 evidence, compatibility contracts, limitations and exact reproduction
commands: [CUDA audit and design](docs/v21_cuda_development.md),
[synthetic numerical results](docs/validation/v21_cuda_audit.json).
One small known-flow phantom, three CPU registrations; existing CUDA seeded-distance
parity test passed. A benchmark-only grid selection mismatch was corrected;
registration mathematics and defaults are unchanged. No GPU registration speedup
or VRAM measurement is claimed. No patient registration ran.

At the final gate prepare an immutable owner-run comparison on original Dixon
and FT1025/FT1054 only, preserving frozen evaluation methods. No full Oxford
dataset, extensive tuning or large matrices. Keep partial CUDA/SVF restrictions
explicit until their respective gates pass.

Gate 21.1 implementation `71beb27` uses a per-metric resident context and the
unchanged MSE objective to exercise B-spline evaluation, linear interpolation and
deterministic sparse derivatives on Quadro M1200. No dense parameter Jacobians or
application buffer allocations during optimization. Existing validated distance
kernels also use the shared context, with their original entry point preserved.
CPU defaults and v2.0 remain intact; interfaces report actual mixed execution.

Three matched CPU/GPU runs on the same 16³ flow: median registration+warp
1.61834→0.13009 s (observed 12.44×); whole process 2.15280→0.66272 s (3.25×).
Peak RAM 80.84→127.27 MiB (+57.4%), sampled process VRAM maximum 34 MiB observed
(lower bound), exact owned device peak 6.481 MiB. Mapping discrepancy 3.18e-10 mm;
derivative parity 1.38e-18, finite differences at most 2.19e-14. CPU CTest 2/2,
GPU CTest 4/4, targeted JSON/Nanobind/Pyable 2/2, installed C++ consumer and GPU
memory-access check pass. Only targeted tests; no patient registration.

**Gate FAIL:** both CPU and GPU mean mapping error 0.849597 mm exceeds identity
0.759830 mm. The predeclared improvement condition failed; results and failed exit
are preserved. Both hit the iteration cap, not convergence; no sampled folds.
This is shared baseline quality failure, not an observed GPU parity regression.
Owner subsequently accepted the CUDA implementation with separate criteria: parity
and acceleration PASS, absolute recovery FAIL for this configuration, memory
efficiency requires improvement. Configuration/source review identified no new CPU
regression; see the gate report addendum. No tuning or baseline rerun. MI/NMI is
now authorized. Overall RAM reduction is not achieved.
See [gate report](docs/cuda_bspline.md) and
[structured measurements](docs/validation/v21_bspline_cuda.json).


Owner recovery directive (2026-12-21): finish MI/NMI first, then NGF → hybrid →
spatial regularization → SVF/inverse consistency → adaptive debugging → final
integration. Requirements are in [AGENTS.md](AGENTS.md). Four backend modes,
runtime capabilities/free VRAM, configurable build architectures, conservative
allocation, optional metric diagnostics, combined regularized derivatives and
historical debug outputs are required upcoming work, **not implemented claims**.
Match consistent-mode value/derivative weights; preserve independent weights and
approximate modes explicitly. Hardware choice normally needs one option.
Document central-difference parity separately from exact derivatives. Recover
snapshots from 1.3 with accepted-iteration/level/motion/objective/time/start/end
triggers, configurable size/path/frame cap, animation utility and trajectory
invariance. No untested hardware claims; larger HPC benchmarks owner-run.
Preserve successful evidence after shutdown; local checks remain bounded to one
phantom and at most three timing repeats. Earlier LNCC/MIND/multi-image deferrals are superseded by the current v2.1 sequence.


Gate21.2 evidence: [MI/NMI report](docs/cuda_mattes.md),
[structured results](docs/validation/v21_mattes_cuda.json). Three matched pairs:
registration+warp CPU1.72255s / CUDA1.83685s (0.938×, 6.6% slower), RAM105.13 /
118.46MiB (+12.7%), sampled process VRAM32MiB lower bound, owned3.448MiB.
Mapping parity3.61e-9mm, component derivative parity3.10e-16, combined regularized
parity1.12e-16. Exact-cell FD8.41e-11; general inherited spatial-stencil error
remains (combined directional FD discrepancy2.31e-4). Absolute recovery fails
at0.923062mm versus identity0.759830mm; both stop at40-iteration cap, not convergence.
Sampled Jacobians0.515769–2.026062 positive, no global topology claim.
GPU compute1.614s dominates transfers~0.04s. Serial histogram entropy/force
reduction and binwise rescans are suspected, not separately profiled. No tuning,
patients, extra timing runs or NGF work. Implementation is experimental and
committed for review, **not accepted as a performance improvement**. Stop at this
failed gate; next work remains GPU histogram reduction under a new bounded plan.
Recovery preserved old results, repaired damaged build artifacts and saved new
logs persistently. Native/interface and CPU-only targeted checks pass; full suite
not repeated. Newly documented portability/hybrid/debug requirements remain pending.


Owner acceptance/continuation 2026-12-21 supersedes the earlier21.2 stop: numerical
parity/interfaces accepted, speed/RAM failure retained for this hardware/workload.
Explicit CUDA MI/NMI remains available; auto uses CPU until matching speed evidence
exists. Saved GPU phases measure aggregate compute (~1.614s), upload14.79ms and
download21.54ms. Histogram construction, entropy/force reduction, sparse transpose
and synchronization have no individual measurements; source suspects are not
measured attributions. No additional MI/NMI campaign. Prepare an owner-run standalone
larger-image/modern-GPU benchmark; proceed NGF → hybrid/hardware selection → combined
diagnostics and later features. Automatic time-budgeted calibration is opt-in,
separate from correctness/performance validation; no benchmark parameter tuning.


Gate21.3 implementation: resident CUDA NGF dynamic eta/physical-gradient adjoint
and precomputed vector interpolation; all five kernels. Component parity max
value9.40e-10/gradient5.49e-11; FD, resource/cache/knot, CPU-only, CLI/JSON/NB/Pyable
checks pass. One timing pair: reg+warp1.87058/.770359s (2.428×), RAM80.80/122.23MiB,
owned6.719MiB, sampledVRAM35MiB lower bound. **Final mapping parity FAIL** max
.0423055mm >1e-5, warped-image .00585458 >1e-6; no acceptance claimed. Recovery both
improves identity (.46442/.46643 vs .75983mm), no sampled folds, both cap81eval.
Saved-solution fixed-parameter values/gradients agree2.02e-9/7.70e-11, supporting
float/line-search sensitivity without proving a unique cause. No tuning or repeat.
Auto stays CPU; explicit NGF experimental. Hybrid infrastructure may proceed with
this unresolved gate disclosed; no silent automatic NGF preference. See core
`docs/cuda_ngf.md`, `docs/validation/v21_ngf_cuda.json`.


Dixon owner priority (C-5/C-6, completed lowres +4-thread timeout retry): read-only
review; no completed registrations repeated. New sub-gate21.3r: cubic-cache
robustness/VRAM footprint and hybrid combined derivatives before advanced CUDA.
Both labels bone (1 acetabulum,2 femur). Correct MI tissue/control pair uses
approximate initialization. Symmetric21.08% sampled folds/38.27mm RT/6.61GiB and
SVF guard failure require correctness/resource diagnosis; guard retained.
Agent checks <30s normally; longer registrations/tests immutable, resumable,
owner-run only. Pending owner validation blocks advanced acceleration. Calibration
must consider anatomical overlap, deformation plausibility, runtime and memory.

21.3r cache correction: synthetic native ITK near-knot weights min−1.18e-16
reproduce strict-sign rejection. Bounded signed roundoff retained with tensor,
partition/index/finite validation; malformed supports rejected.12-factor separable
cache and implicit transpose weights replace duplicated64-weight/index caches.
Targeted support/MSE/MI/NMI/NGF tests PASS <30s each; no Dixon registration rerun.
Real-image validation WAITING_FOR_OWNER_RUN; see docs/dixon_v21_robustness.md and
validation/v21_cubic_support.json. Symmetric/SVF acceleration remains blocked on
correctness/resource review, not an accepted gate.

21.3r resource correction: CPU regularizer now caches36 axis factors/base instead
of64 complete derivative records (312 vs6656 bytes/sample payload). Quadrature and
objective unchanged; no Dixon RSS claim until owner-run. Regularization/IC/joint
symmetric/integrated SVF native derivatives PASS, each check capped30s. SVF guard
preserved, rejection gains determinant/location diagnostics. Poor real symmetric
trajectory and SVF rejection remain correctness limitations; no acceleration yet.

Hybrid sub-gate: CPU MI/NMI + CUDA MSE/NGF + CPU bending/rigidity parity value
4.02e-10/gradient1.82e-11; inherited directional FD discrepancy2.24e-4 remains.
CPU-only hybrid exact parity, CLI/JSON/Nanobind/Pyable PASS, <30s/check; no timing
claim. Optional last-joint-evaluation diagnostics with parameter provenance and
runtime CC/free VRAM reporting. Auto CPU conservative, explicit mixed placement
available. Owner validation pending; advanced acceleration/debug/calibration not
started across this gate. See docs/hybrid_execution.md / validation/v21_hybrid.json.


Owner handoff prepared and verified (no registration execution):
`runs/handoffs/v21-dixon-robustness-01/run.sh` in the testing workspace.
State WAITING_FOR_OWNER_RUN. Five sequential immutable jobs: previously failed
CUDA MI/MSE/NGF at unchanged256MiB cap, plus matched MI approximate-control/bone-
rigidity pair. Bone labels1 acetabulum/2 femur; original tissue initializer fixed
locally to approximate. Candidate/native/ELF dependencies, inputs, CPU references,
configs and worker are snapshotted; missing jobs/QC resume, completed results skip.
Includes Dice/surfaces, physical Green strain, bone/domain Jacobians, actual backend,
termination, runtime/RSS and owned VRAM, with no automatic quality PASS. Generator/
verification and exact command: core docs/dixon_owner_validation.md. Preserve
symmetric21.08% folds/38.27mm RT and SVF guard failure; advanced acceleration,
debug snapshots and calibration remain gated on owner validation. No completed
Dixon registration repeated; v2.0 reference58a998b unchanged.


Owner batch v21-dixon-robustness-01 completed and read-only reviewed2026-12-21.
Frozen hashes/matched pair verified; no agent registration reruns. Three selected
CUDA cases fit unchanged256MiB cap. MI/MSE mapping parity PASS (max1.46e-12 /
1.56e-7mm); NGF FAIL (max7.349mm, RMS1.6875mm). Cached-CPU/new-CUDA registration
ratios1.48×/3.77×/2.07× are single observations, not accepted repeated performance
or auto-selection evidence. Host RSS increases38.7%/84.9%/124.3%. All five jobs hit
iteration caps. Approximate bone-pair initialization verified; rigidity lowers
mean strain9.9%/19.8% but domain folding2.9623→3.0030%, femur severe compression
slightly worsens. No anatomical-quality acceptance. Symmetric/SVF excluded and
remain unresolved. Detailed report: core docs/dixon_robustness_review.md; private
structured extraction in runs/reviews/v21-dixon-robustness-01/review.json.
Status PARTIAL PASS / OWNER REVIEW; no automatic advance, no tuning or reruns.


Owner accepts Dixon robustness as PARTIAL PASS and authorizes continuation.
NGF fixed-solution diagnosis and physical regularization scaling/optional quality
safeguards next; preserve MI/MSE/hybrid/cache successes. Continue spatial CUDA,
symmetric/SVF correctness/resources before acceleration, adaptive snapshots and
quality-constrained time-budget calibration; unresolved experimental features do
not indefinitely block independent development. No registration repetitions.

NGF fixed-solution diagnosis: initial/CPU/CUDA saved states share bitwise warped
intensities/raw physical gradients, matching noise and eta to6.3e-18. Confirmed
CUDA dot-product accumulation precision differs from ITK; corrected to double
accumulation of float products, then float result. Synthetic precision improves
value1.31e-9→3.44e-15 / gradient2.60e-11→5.21e-18; five built-in kernels in both
modes PASS. Real saved CPU-endpoint gradient agreement1.63e-19 after correction.
No optimization rerun;7.35mm end-to-end failure not waived, NGF experimental and
auto CPU. See docs/cuda_ngf.md / validation/v21_ngf_precision.json. Remaining work
continues under owner partial acceptance without claiming trajectory correctness.

Optional deformation-quality gate implemented in shared PairRegistration/JSON/CLI/
Nanobind/Pyable path, default disabled. Streams total physical Jacobians/Green
strain; can reject final forward/backward outputs on folds, bone compression or
strain thresholds; report-only mode explicit. It changes no optimizer steps and
is not topology preservation. Native rigid-motion/compression/fold/label checks
PASS; two JSON/Nanobind/Pyable tests PASS2.13s including unchanged maps/eval counts;
CLI config roundtrip PASS. No new real registration. Saved prior/image gradient
norm ratio.001285(control)/.1501(bone), normalized by all domain samples. Physical
units/occupancy/defaults documented in docs/deformation_quality.md. No tuning.

21.4s unidirectional spatial CUDA: resident bending/finite-strain rigidity and
sparse derivative transpose implemented, CPU basis cache released after successful
setup.1536 physical weighted samples: value5.29e-19/gradient4.86e-16, FD≤5.66e-16.
Combined CPU MI/MSE+GPU prior parity4.52e-17; inherited MI FD1.91e-4 remains.
CPU-only cap/fallback and JSON/CLI/NB/Pyable PASS. One paired16³ registration:
CPU/hybrid reg+warp2.145/2.002s, mapdiff8.08e-13mm, recovery.6523vsidentity.7598,
no sampled folds, both iteration caps. RSS81.8→119.9MiB; owned.285MiB, processVRAM29MiB
sampled lower bound. Performance provisional, RAM goal unmet, auto CPU. See
core docs/cuda_spatial.md / validation/v21_cuda_spatial.json. Owner intermediate
commit373eb70 preserved; completed tests and non-patient evidence not rerun.
Symmetric/SVF remain CPU pending correctness/resource work; debug/calibration pending.

Frozen changed-component owner batch prepared, hash/config verified without
registration: runs/handoffs/v21-ngf-spatial-01/run.sh (testing workspace), source
b0f18cf. Exactly3jobs: corrected NGF +two new CPU MI/CUDA prior counterparts to
cached CPU anatomical pair. No CPU/MI/MSE registrations repeated, same256MiB cap,
no changed scientific settings. Mapping tolerance1e-5mm and sampled topology
reported separately; old anatomical folds remain unacceptable even if parity PASS.
Status WAITING_FOR_OWNER_RUN; exact command/limitations in core
[docs/ngf_spatial_owner_validation.md](docs/ngf_spatial_owner_validation.md).
Next remains symmetric/SVF CPU correctness/resources before acceleration, adaptive
debugging and quality-constrained calibration. No completion/release claims for
those pending features, no v2.0 changes or publication. No agent polling.

Completed NGF/spatial owner gate reviewed (core docs/ngf_spatial_review.md).
Frozen hashes verified, no reruns. Accept CUDA spatial implementation: CPU/GPU map
max7.04e-13/1.03e-11mm, Dice/folds identical, observed3.63×/3.84× vs cached CPU,
owned220.46MiB below256 cap; RAM~17.8% higher and anatomical folds~3% remain.
NGF final mapping FAIL1.3876mm/RMS.24155mm despite improved precision; experimental,
auto CPU. All hit iteration caps. No further tuning or full GPU completion gate.


RC-Q implemented: optional per-tissue Dice, HD95/ASSD in mm, physical volume,
rotation-invariant shape, sampled strain/Jacobian criteria; explicit stage rollback
only to a checkpoint that passed. Symmetric pairs checked atomically at init/final.
All failed work retained in audit; no accepted checkpoint is an error, not a silent
fallback. Defaults unchanged. CPU-only native regression PASS; CUDA-enabled CLI/NB
build and three Python/CLI/Pyable tests PASS (3.033s), including quiet fallback and
report-only trajectory invariance. No patient reruns or clinical threshold claims.
See core docs/deformation_quality.md and docs/validation/v21_roi_quality.json.
Next RC-S compact SVF caches with integration/adjoint/guard math unchanged.

RC-D: adaptive native snapshots and Python GIF utility implemented. Original1.3 behavior reviewed; physical artifacts and total composed maps retained. Targeted trajectory/evaluation invariance and frame budget PASS; shared B-spline/symmetric/SVF/Pyable/animation test7.224s. No patient runs. See core docs/adaptive_debug.md. Continue RC-M without routine approval.

RC-M/RC-X targeted gates pass: Huber/Charbonnier, full-patch LNCC, native six-neighbor MIND and physical landmark terms implemented; finite-difference final-step errors ≤9.12e-9, combined with MSE/priors5.40e-11. Multi-image shared transform with independent oblique geometry, masks and spatial weights FD3.87e-11; NB/Pyable configuration/provenance tests pass2.044s. Spatial weighting of legacy estimators explicitly unsupported; new terms CPU. No patient runs or tuning. Continue bounded calibration, then final audit. See core docs/physical_metrics.md and docs/image_channels.md.

RC-C implemented: native bounded hardware-aware plan and shared native evaluations, rejection-first multi-criterion ranking, optional ROI policy, hard worker deadline/RSS watchdog, reusable settings and immutable/resumable artifacts. Auto GPU screening requires measured speed and CPU trajectory parity; NGF/SVF excluded, fine refinement CPU. Four short workflow tests0.769s and native planner checks PASS; calibration registrations are owner-run, not mocked evidence of quality. Additional global sampled min-J/mean-strain acceptance criteria preserve disabled defaults. Next dedicated final audit/integration; no routine approval pause.


## v2.1 final implementation/audit status — owner review pending

All approved feature components implemented and independently committed: compact
SVF/prior caches; tissue-aware acceptance/rollback; adaptive snapshots/GIF; robust
SSD, LNCC, MIND and landmarks; shared physical multimodal channels; bounded
hardware-aware calibration. Final source audit corrected composed new-metric
sources/chain rules, joint typed channels/diagnostics, coverage rejection, explicit
fallback/IO reporting and calibration recovery/reusable paths. Defaults and v2.0
remain unchanged. Targeted finite differences, actual mixed CPU/CUDA objective,
QC/debug/API checks pass; calibration registrations are owner validation, not
claimed by mocked orchestration tests. See core docs/v21_release_candidate.md.

Remaining release gate: owner all-target CPU/GPU CTest/wheel and frozen34-case
framework handoffs, then owner review. Scripts prepared at
runs/handoffs/v21-regression-rc-01/run.sh and v21-framework-rc-01/run.sh. Do not
execute/poll patient registrations, repeat successful cases or tune parameters.
Open declared limitations: NGF trajectory parity, inherited MI/NMI approximation,
folding/compression in old Dixon outputs, dense CPU SVF tape, partial CUDA,
per-context resource caps, finite primary domains, weighted legacy-estimator
restriction and deferred advanced patient/multimodal/calibration validation.
Successful process exits are not anatomy/topology acceptance. No merge/tag/publish
until final owner approval; feature completion is not an unconditional release.


## Completed owner RC review — 2026-12-22

Owner all-target CPU/GPU builds, CTest36/36 and38/38, isolated wheel build/install/
import PASS. Frozen framework33/34 original process successes, artifact hashes
verified; no successful registration repeated. Failed rollback fixture omitted
refine on its second regularized B-spline stage; generator corrected,0.452s
targeted phantom check PASS with explicit audited fallback. Legacy GD quality
FAIL (42.33% folds,19.776mm RMS,2251.7s); report-only QC correctly flags rejection.
Huber/Charbonnier/MIND line-search failure at iteration0 leaves recovery unvalidated;
passing derivatives and process exit must not be presented as quality acceptance.
Small-phantom CUDA mapping parity PASS; MI slower and host RAM higher. NGF remains
experimental due prior real-image failures. Debug maps bitwise invariant,8 frames;
calibration real workflow completed but selected coarse result is not clinical
accuracy validation. See core docs/v21_owner_validation_review.md and structured
review under runs/reviews/v21-framework-rc-01. No new tuning campaign, GD reruns or
patient experiments. New-metric recovery is an unresolved release-scope/quality
gate: diagnose confirmed defects with short tests or retain as explicitly
experimental by owner decision. No unrestricted release approval or publication.
This completed review supersedes older owner-run-pending status.


## Final corrective gate — 2026-12-22

Feature freeze remains in force. Confirmed GD sign defect corrected in shared
ConfigureMetric: negate both ITK maximization similarity and its derivative. Raw
legacy class/frozen v2.0 unchanged. Retain and disclose GD central differences and
O(P*N) cost (1536 parameters =>3073 full image values per gradient); no new GD
algorithm or normalization retuning. New physical metrics now honor already-
configured overlap_padding_mm, which was ignored and caused boundary cost jumps.
Default0, optimizer settings and quality thresholds unchanged. Nonzero directional
FD≤9.83e-14; capped descent steps PASS; combined priors/metrics FD5.40e-11. ROI
rollback27-probe exact returned-map/quality/audit/no-accepted-checkpoint test PASS.
See core docs/v21_corrective_iteration.md. Prepare/run only affected seven-job
owner handoff v21-corrective-rc-02; agent does not launch/poll it.120s/job wall
deadline; GD timeout is a performance failure, not accepted quality. Preserve all
original successes; no full suite/patient repeats, tuning, new features or release.
Corrected registration recovery/topology remains owner validation.

Corrective configuration provenance: the two saved hybrid profiles used0mm inset,
not the ignored explicit2mm of Huber/Charbonnier/MIND. The new owner batch labels
a single explicit2mm diagnostic for both hybrids; global defaults remain0 and
no original-margin trajectory acceptance is claimed. Before/after configs are
in comparison.json. VRAM queries are bounded to1s for deadline handling.
