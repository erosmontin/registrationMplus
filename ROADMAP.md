# Mplus v2.1 — final development roadmap

## Goal and starting point

Release a fast, reliable, maintainable registration package built on ITK, easy to
install and use from C++, CLI, Python/Pyable and the graphical configurator.
Registration strategies are composable; numerical correctness, useful anatomical
alignment, resource efficiency and usability matter more than feature count.

**This is the active owner-approved plan.** It supersedes earlier R1–R5 development
instructions and old milestone documents. Do not restart completed implementation.
v2.0 and prior source/evidence remain preserved in Git; **compatibility with old
Mplus executables, development JSON, Python signatures and BMP outputs is not
required for v2.1**. Coordinate interface changes, document changed semantics and
freeze the public contract at release. Preserve interoperability with external
ITK transforms and the scientific meaning of retained results.

### Baseline — inspect once, then continue

Reviewed `v2.1-dev` at `916c12127b7233444127f1804155c5bd22c4b294`.
The prior R1–R5 implementation is substantially complete, not release-approved:

| Area | Existing source / evidence | Remaining concern |
| --- | --- | --- |
| ITK 5.4.8, C++17, native API, CLI/JSON, Nanobind/Pyable, HTML | One shared registration core; 15 metric terms, 11 linear and 3 nonrigid optimizer choices in baseline inventory | Dense headers, scattered capability checks, development/installed package drift |
| Transforms and directions | Rigid, similarity, positive-axis scale, affine, B-spline, SVF; pyramids, compatible composed stages; forward, independent bidirectional, joint symmetric; optional directional inverse consistency | Joint/SVF restrictions remain; no universal transform/strategy compatibility |
| Anatomy and recovery | Per-ROI proper rigid proposals, label-balanced global initialization, ROI-derived B-spline seed, per-stage QC, finite retries, atomic paired rollback | Real-image useful deformation, not just returning a safe linear map; ROI-surface provider scoped independent forward CPU |
| Adaptive optimization | Accepted-state objective/gradient/motion/oscillation/ROI monitoring, configured stops/advance/retry; ITK window monitor | Joint/SVF accepted-step hooks unavailable; usefulness and speed not yet established on real images |
| Computation | CPU, selective CUDA, hybrid, shared/sparse B-spline evaluation; frozen random/stratified/gradient/anatomical sampling | Auto is conservative CPU; per-context GPU memory caps; partial acceleration; CUDA NGF experimental |
| Calibration and debug | Bounded single-pair calibration, offline PNG/GIF replay, parameter plots, optional bounded asynchronous history | Improve workflow, dataset-level profile selection and simplify artifacts; async overhead was not beneficial on tiny fixture |
| Packaging and release evidence | Matching CPU CLI and targeted tests; final frozen owner handoff prepared | Matching full CPU/GPU packages and relevant real-image acceptance remain owner-run |

Source of detailed current evidence:
[completion report](docs/v21_completion.md),
[structured validation](docs/validation/v21_completion.json),
[ITK reuse decisions](docs/v21_itk_reuse.md).
The [earlier status audit](docs/status_2026-12-28.md) is historical, not an
updated source inventory. Older historical full-suite passes (36 CPU / 38 CUDA)
do not certify this revision. Default `able` was still importing 2.0.0.dev0.

Existing frozen owner candidate `69d2d6988a243a9b17901a974598b0c637e36069`,
Pyable `067e8cdc9aee54378499515029be7a971922573b`, 742 verified fingerprints:
`/data/PROJECTS/mplus-regression/runs/handoffs/v21-final-r1r5-01/run.sh`
(optional `--optional-bidirectional`). It was prepared, not executed by that
agent. Read any completed results once when supplied; never assume success or
rerun unchanged jobs. Preserve this batch at its original paths. The new final
candidate will need its own affected-only provenance after source changes.
Previous long roadmaps/instructions are available in the parent Git revision,
not copied into this file.

## F1 — Consolidate the architecture and remove obsolete code (required)

- One typed native configuration, one resolver/default source, one registration
  engine. CLI, Nanobind, Pyable, HTML, calibration and schema/command generation
  use the same native capability registry and resolved configuration. A single
  engine may dispatch specialized transform solvers and CPU/CUDA kernels; do not
  create separate algorithms for every interface or combination.
- Centralize transform/metric/optimizer/backend/strategy compatibility, required
  inputs, experimental status, transition constraints and validation messages.
  Generate the configurator choices and schema/help/defaults from the same
  definitions. Expose capabilities from instance/build/runtime discovery.
  Fail preflight for unsupported explicit combinations; never silently omit a
  metric, substitute another algorithm or misreport backend placement. Auto may
  choose a supported alternative and must explain why.
- **ITK is the backbone.** Use the pinned ITK 5.4.8/C++17 toolchain. Prefer
  maintained native transforms, composition, interpolation, pyramids, standard
  metrics, optimizers, physical scales, convergence and transform I/O where
  correctness, recovery quality, speed and memory are competitive. Retain Mplus
  implementations only for unavailable functionality, compatible custom objective
  contracts, or demonstrated accuracy/performance/resource benefit (e.g. NGF,
  shared computation, accelerated kernels). Do one focused comparison when
  deciding; document derivative conventions and measured tradeoffs. Inspect ITK6
  availability for new work; isolate version-specific adapters, no migration now.
  Do not replace efficient verified code simply because a class name exists.
- Remove `3DRegAffineMultiLevel` once one tiny equivalent native multilevel
  affine configuration demonstrates the same functionality; remove its CMake
  target, flags and docs. Consolidate `3DRegCalibrate` into the existing
  `mplus calibrate` workflow (F4). Retire other superseded standalone
  3DRegSimilarity/Affine/Bsplines executables, redundant code, aliases, old
  patches and development wrappers after mapping any unique required
  functionality to the native engine. No sustained dual implementations.
  Preserve external users' data/config artifacts; provide clear new examples,
  not a legacy runtime or automatic conversion promise.
- Refactor affected dense code into focused responsibilities (configuration,
  capabilities, objective, native optimizer, transform, execution, stage
  controller, recovery, history). Separate headers/implementation where useful;
  avoid a wholesale rewrite or speculative abstraction. Eliminate unused code
  and unnecessary dependencies only after checking build/install/reference use.
  Preserve mathematical and physical-coordinate correctness and meaningful
  supported features; review the confirmed legacy derivative/quality issues.
- Start by pinning actual source, ITK, binary/wheel/Pyable imports and previous
  manifests. Keep current source/build installation isolated until final approval.
  Synchronize downstream Pyable and regression-workspace instructions as needed.

## F2 — Composable registration strategies and reliable anatomy (required)

The public configuration describes a **pipeline**, its **stages**, and
**strategies**. Global defaults may be overridden by a stage; individual metrics
can override sampling/resolution/backend only where supported. Use one clear
schema, not duplicate flags/numbered modes or a proliferation of entry points.

| Strategy category | Choices / scope |
| --- | --- |
| Direction | Forward, independent bidirectional, joint symmetric; optional inverse consistency in correct physical domains |
| Resolution | Single scale, sequential pyramid, optional simultaneous multiscale within each pyramid level |
| Sampling | Full, frozen seeded uniform/stratified/gradient/anatomical, bounded adaptive |
| Initialization | Image, ROI-first, external transform, regional rigid proposals, ROI-derived B-spline |
| Objective | Single/multimetric/multichannel, named gradient combination |
| Regularization | Compatible bending, rigidity/tissue weights, SVF smoothness, optional inverse consistency/folding penalties |
| Convergence | Native optimizer, optional physical-motion/trajectory/ROI stability rules |
| Quality and recovery | Per-label Dice/surface, coverage, strain, sampled topology, bounded retries and rollback |
| Execution | CPU, CUDA, hybrid, auto (F3) |

The transform and full configuration determine valid choices, not an unrestricted
Cartesian product. Keep direction changes subject to pipeline/pair semantics;
global direction with optional compatible stage overrides, never half a paired
transaction. Preserve currently supported independent/joint symmetry, direction
specific priors and existing supported stage transitions. A numerical inverse is
distinct from independently optimized backward registration. Fail clearly for
unsupported combinations (e.g. joint ROI-surface, repeated SVF, linear-after-
deformation, new in-loop joint/SVF stops) until actually supported.

### Metrics, optimizers and resolution

- Default to a named **consistent weighted objective**: one set of fixed
  weights for scalar energy and its derivative (including priors and both
  directional terms), shared physical parameter order, signs and normalization.
  Exact or approximate term derivatives must be described honestly; consistent
  weights alone do not make approximate derivatives exact. Preserve validated
  fixed balancing where the weights remain fixed for the attempt.
- Name other strategies by mathematical behavior, not numbers. Retain
  normalized-gradient direction only with appropriate descent methods; no
  inconsistent scalar/gradient contract for line searches or LBFGS/B. Remove
  numeric compatibility aliases and obsolete separate derivative-weight/legacy
  reference modes after confirming no required unique behavior. If an independent
  weighting is kept for research, explicitly classify it as a descent-direction
  strategy and restrict compatible optimizers, not a conventional derivative.
- Inspect ITK `ObjectToObjectMultiMetricv4` and
  `MultiGradientOptimizerv4` (per-term scale/learning rate) in 5.4.8. The former
  combines normalized gradients and ordinarily returns the first metric's
  value; **not** a drop-in replacement for a conservative weighted-sum
  LBFGSB objective. Use native multimetric/multigradient classes through thin
  compatible adapters if they preserve shared computations, objective semantics,
  meaningful reporting and memory/performance. Otherwise retain the smaller
  existing composition layer and document why. One focused implementation/
  comparison if ready; do not invent a competing multigradient optimizer or
  block release on an incompatible experimental strategy. Existing native
  optimizer families must be exposed only in their supported scopes.
- Add optional **simultaneous multiscale** using the existing pyramid and
  image-channel/metric machinery: evaluate e.g. 2 and 4 mm prefiltered images
  with one shared physical transformation, fixed scale-specific weights and
  sample support during an attempt. Cache scale preparation per level, handle
  label/mask geometry and normalization, do not duplicate regularization or
  implicitly resample the final output. Sequential pyramids remain the normal
  default; no new transform or duplicate engine. Start with two scales and
  supported independent forward/bidirectional B-spline/linear configurations.
  Verify bidirectional + multiscale with matching direction-specific inputs;
  allow joint symmetric + multiscale only when existing joint objective and
  derivatives correctly support it. If a combination needs a second solver,
  reject/defer it instead. A supported multiscale option, not every permutation,
  is the target. Use a tiny matched quality/time comparison; no default promotion
  without benefit.
- Consolidate existing sampling selection. Adaptive density/edge/ROI/residual
  proposals at safe level/attempt boundaries, not resampling inside line searches:
  bound density, protect spatial and anatomical coverage, retain frozen seeded
  sample sets within attempts, reset optimizer state on objective changes.
  Per-metric override only with correct sample/weight semantics. Reuse overlap
  preflight, padded physical cropping, physical step/scales, short coarse
  multistart, robust intensity preparation and soft ROI weights where compatible;
  prefer demonstrated low-cost fixes over new algorithms. Preserve coverage and
  full-grid map/quality semantics; no score improvement by excluding bad sites.

### Transform initialization and recovery

- Keep existing ROI-first initialization when valid corresponding paired masks
  exist, explicit external map/strategy takes precedence, otherwise image
  fallback. Reuse per-label proper rigid maps, balanced global fit, ROI-derived
  B-spline seed and physical correspondences, with fit error, quality and
  provenance. Distinguish local correction from full rigid map after scale/shear.
  Use the same accepted initialization in later image refinement and rollback.
  This is **piecewise-rigid initialization**, not full exact piecewise rigidity.
- Complete external ITK/SimpleITK map initialization and standalone
  `mplus transform` inspect/convert/apply workflow using ITK I/O. Reuse existing
  inputs/outputs, composite and fitting utilities. Support compatible rigid,
  similarity, affine, B-spline, composite and physical displacement transforms;
  use an SVF representation only where genuinely supported. Require explicit
  physical domain, units, direction, upstream ordering and fitting tolerance
  as appropriate. Preserve exact maps when possible; fit onto a new B-spline
  lattice with reported mapping error and sampled topology, reject incompatible
  or unsafe conversion. Never infer a numerical inverse by negating arbitrary
  displacements or coefficients. Do not silently interpret arbitrary ANTs/elastix
  files; adapters only where their convention is identified. No proprietary
  format or cross-tool compatibility claims without verification.
- Preserve native finite anatomical recovery: per-stage inherited/overridden QC,
  label-wise Dice/ASSD/HD95, coverage, tissue strain/volume and sampled topology;
  rollback to exact accepted composed map(s), retry with declared compatible
  sample density/step/optimizer/grid/prior alternatives and fresh optimizer
  state. Do not relax criteria or seed from rejected map. Pairwise acceptance/
  restoration is atomic; optional inverse consistency and per-direction priors
  stay in own physical domains. Shared attempt/evaluation/time/memory budget,
  including initialization/QC and both directions. Positive sampled Jacobians
  are not a global injectivity proof. Returning a linear/ROI-only fallback is
  explicitly different from accepted useful nonrigid registration.
- Keep finite adaptive schedules (e.g. global ROI -> rigid -> similarity ->
  repeated compatible linear correction -> affine -> ROI seed -> coarse/fine
  B-spline -> optional supported final SVF). Native convergence first; existing
  inexpensive accepted-state rolling objective/gradient/motion/cosine/ROI rules
  may stop/advance/retry/terminate only at declared valid transitions. Reset
  optimizer/monitor on changes, never invent unavailable observations or evaluate
  a metric solely for reporting. Optional Dice observations at bounded cadence,
  record costs; plateau is not anatomical success. Retain stability signals
  as attractor-inspired, not true Lyapunov estimates. Do not implement chaos
  estimator/control or unbounded metric reweighting during v2.1.

## F3 — Speed and reliable hybrid execution (required)

- The CPU/CUDA/hybrid/auto distinction belongs in Mplus, not Pyable or downstream
  applications. Retain one objective/derivative and optimizer contract; ITK
  optimizer normally on CPU. Consolidate existing per-component placement and
  runtime capabilities. Explicit CUDA restrictions/fallbacks and auto decisions
  visible in the resolved plan and result (device, actual metric/prior placement,
  time, evaluations, RAM/VRAM scope). Never silently claim GPU acceleration.
- Prioritize shared interpolation/transformed points, sparse B-spline support,
  reuse of images/gradients/basis and device-resident buffers **only when sample
  sets, geometry, precision, transform state and actual discrete objective match**.
  Reduce redundant resampling, allocation and CPU-GPU transfers. Aggregate
  memory/queue/context accounting, safe headroom and portable CUDA architecture
  detection/CPU-only build. Enforce what is enforceable, label cooperative/
  sampled budgets; do not claim whole-process hard limits from per-context caps.
- Optimize placement for hardware, workload and resource budget; bounded
  CPU/CUDA probes or measured cached profiles, not a hardcoded answer or tuning
  campaign. MSE/B-spline/spatial kernels have useful evidence; MI/NMI may prefer
  CPU, CUDA NGF stays experimental/out of auto until relevant parity/recovery
  acceptance. Run independent compatible CPU/GPU components concurrently only
  if beneficial, with owned buffers, deterministic reductions, safe thread/
  stream limits and no oversubscription or stale parameters. Sequential hybrid
  is valid if concurrency costs more. Do not schedule unsupported GPU work.
- Use one matched short workload/representative mixed gradient check to
  establish actual invariance, quality, time including setup/transfers/output,
  RAM/VRAM and backend choice. No broad kernel campaign, GPU guarantee or speedup
  claim without evidence. Reuse existing evidence for unchanged components.
  Maintain CPU-only operation and conservative behavior on limited GPUs.

## F4 — Usable autoconfiguration, calibration, offline debug and repository (required)

### Installation and configuration

- Beginner: one documented installation route and one command for automatic
  registration of two images, optional paired ROIs, quality/time/memory budget.
  Expert: editable concise JSON; a graphical configurator exposing only supported
  settings/strategies and printing the exact resolved plan. Use the existing
  native planner and CLI rather than separate installer/configurator algorithms.
  Native build/Docker and optional GPU requirements clear; verify actual package
  name, current installed version/paths and dependencies. Keep install isolated
  until final approval. Do not claim an unpublished pip distribution works.
- Maintain one native `mplus calibrate` framework, existing isolated runner
  and reusable profile JSON. Patient-specific bounded calibration selects a
  small set of compatible profiles and one refinement, ROI-first when valid,
  quality before speed, explicit resource/attempt budget. Scientific quality
  and throughput separate; rank actual useful accepted maps over fallback-only.
- Extend that same calibration coordinator with a **dataset profile mode**:
  explicit manifest of paired images, optional corresponding guiding/evaluation
  ROIs, calibration vs held-out case IDs, candidate configurations and total/
  per-job budgets. Reuse the same native validation/registration, cached
  initializers and immutable resumable jobs, finite screening at lower
  resolution and bounded finalist refinement. Aggregate label-wise overlap,
  surfaces, map/strain/topology/coverage, acceptance/failure fraction, runtime
  and memory using comparable evaluation geometry; don't average away failed
  cases. Publish reusable winning configuration(s), resolved settings,
  evidence, tradeoffs and seed/hardware provenance; validate held-out once,
  distinguish guidance ROI QC from independent accuracy, no overfit claim.
  No dataset discovery, large search or distributed solver in the core.
  Explicit owner/application job orchestration (SLURM etc.) may distribute
  independent registrations or calibration jobs. Tiny manifest/fixture test
  only by the development agent; a larger scientific calibration is optional
  owner work, not the release gate.

### Offline debugging

- Keep existing standalone `mplus-debug`, **PNG only for rendered image
  frames/overlays**; remove BMP writer/options and obsolete compatibility. Reuse
  existing optional animation tooling (GIF/MP4 where available, no new required
  dependency), SVG/PNG plots, CSV/JSON and NIfTI/HDF5 map outputs as appropriate.
  No runtime debug image rendering, compression, dense debug warp/Jacobian,
  metric calls or GPU work. Online QC is distinct and budgeted.
- Reuse implemented bounded history capture. History off means no new copy/
  I/O/diagnostics. Opt-in background writer owns selected immutable checkpoint
  states, safe serialized ITK/HDF5 I/O, limits queue bytes/frames and disk,
  reserves boundary/returned-map records for both directions, reports optional
  dropped/coalesced frames and incomplete history on failures. Flush/join and
  measure drain; no detached renderer, mutable shared optimizer state, or
  unbounded queues. Keep synchronous safe option; async was slower in the tiny
  previous benchmark, so do not promote without real evidence.
- Offline replay the entire saved composed-map story (all types, stages, levels,
  retries, directions and final rollback). Parameter/metric plots: rigid mm/deg,
  similarity scale, affine decomposition and reflection checks, B-spline
  compatible-lattice coefficient motion/heatmaps, SVF velocity versus physical
  flow, common physical probe displacement across parameter spaces, cached
  metric/gradient/weight/cosine and stop events, optional ROI/Dice/Jacobian.
  Explicit gaps/timing/missing observations. Separate image windows; no new
  patient registration for visualizations. Reuse existing history tests.

### Cleanup (no backward-compatibility burden)

- Replace the long overlapping README and documentation (105 tracked Markdown
  paths at reviewed revision) with one concise root `README.md`, this roadmap,
  concise `AGENTS.md`, `CHANGELOG.md` and a small set of authoritative docs:
  configuration/capabilities, Python, architecture/execution, calibration and
  transform I/O, debug, validation/limitations. Consolidate as sensible; remove
  obsolete milestone/status/README files, stale flags, examples and indexes
  after carrying forward unique live contracts, citations, license/attribution,
  current performance/quality limitations and validation provenance. Git history
  preserves old source reports; keep structured scientific evidence required
  to interpret frozen runs. Do not reintroduce huge historical appendices.
  Fix internal links and current command examples. No unrelated license deletion.
- Root README: verified install (Python first, native/Docker alternatives),
  quick registration command, auto with/without ROIs, example JSON + graphical
  configurator, tiny Python/Pyable example, offline PNG/debug and docs links.
  Simple by default, powerful when requested. No stale CLI paths/commands,
  duplicate flags or unverified distribution/accuracy claims.
- All **new generated** builds, tests outputs, runs, logs, benchmarks, caches
  and temporary artifacts go under one repo-local `workspace/` with clear
  `builds/`, `runs/`, `cache/`, `logs/` etc. Add anchored
  `/workspace/` to .gitignore and update generation scripts and documentation.
  Keep maintained test code/fixtures tracked in a single logical test area
  (native and Python organized under it or their established package test
  directories), never ignore actual test sources. Consolidate obsolete duplicate
  scripts. Keep private patient validation and handoffs in external
  `mplus-regression`; do not copy patient data into Git.
  Inventory old generated directories by ownership/references; remove only
  confirmed disposable duplicate build/cache outputs, preserve/migrate needed
  evidence safely. Never delete source, owner data, unique results or frozen
  manifests/artifacts, or move paths required for resume; ask owner about
  ambiguous/irreplaceable files. Do not use broad `git clean -fdx`.
  Keep old ignore protections until old artifacts are safely handled. New work
  uses a single ignored output root; a forced migration of all frozen results
  is neither required nor desirable.

## F5 — Final validation, release decision and next science

- Read saved owner results, assess failures and reuse relevant matching evidence.
  Real-image release gates: useful accepted nonrigid image-only and ROI-guided
  deformation, not just safe rollback; compare against frozen references,
  label-wise QC/shape/topology, convergence and total time/memory; optional
  representative bidirectional/multiscale only if it affects advertised support.
  Limit real cases to affected Dixon C-5/C-6 and Oxford FT1025/FT1054 only.
  No full cohort. Define thresholds before launch; if useful deformation fails,
  correct a demonstrated defect or propose explicitly narrower release scope.
- Prepare one fingerprinted, immutable, resumable **owner-run** final batch
  from the actual final source: matching CPU and supported CUDA builds and
  tests, wheel and Pyable installation/version checks, CLI/native/Python/HTML
  configuration parity, transform I/O, history replay and affected real-image
  comparisons. Reuse unchanged compatible subresults, document mismatches
  rather than pretending an older pass certified new code. Report command,
  results/limitations and actual approval blockers; do not run/poll expensive
  jobs. No merge/tag/publication or promotion of the default install before
  owner approval. Ship a supported scope, not an unvalidated strategy matrix.

### Test/agent budget (applies to every gate)

Read existing evidence first. One or a few affected tiny deterministic native/
interface tests per change (target ~30 s local test execution; build affected
targets only where practical). For removed old affine code, one equivalent
pyramid fixture; for composed objective, finite difference and backend/optimizer
contract; for topology/recovery, existing two-structure/paired rollback fixture;
for multiscale, one shared-map known phantom; for calibration, a tiny manifest;
for debug, reuse saved history. Only time a demonstrated bottleneck, one short
matched comparison (at most three brief repeats for noise). Never sweep every
combination, rerun completed patient jobs, poll owner runs or make a new report
for every tiny change. Expensive work gets one exact owner command and structured
status, logs, limits and fingerprinted resume. Continue independent work until
real blocker or final owner decision. Update gate status and evidence in this
file compactly.

### Explicitly post-release

Exact regional rigidity, piecewise-affine/polyrigid/polyaffine and articulated
deformation (including diffeomorphic polyaffine), distributed optimization of a
single registration, broader GPU/SVF acceleration and ITK6 migration, SSIM/new
metric or optimizer families, genuine Lyapunov/chaos control, arbitrary adaptive
pipeline/weight synthesis, model-dependent pathology/uncertainty/foundation
features and TotalSegmentator-driven cohort application. Use external
application-level distribution/segmentation; no solver dependency now.
**v2.2 scientific priority: longitudinal interpolation and virtual patients**,
using existing SVF/diffeomorphic and anatomical priors, temporal consistency,
intensity/appearance change, held-out time points and later tissue-specific
biophysical models. Do not delay this research indefinitely for infrastructure.
