# Mplus v2.1 development roadmap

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

## Final sequence for v2.1 and the longitudinal pilot

This section sets the working order. Earlier status entries below preserve evidence and historical decisions. The immediate priority is milestone 0 below. Preserve completed RC-O work and resume any outstanding numerical validation after the visualization separation. Preserve v2.0, current defaults, CLI/JSON, Nanobind and Pyable behavior. Keep the simple two-image path.

**Current continuation** — Milestone 0 and scoped measured efficiency, optional frozen
sampling, accepted-step monitoring/stopping and explicit bounded calibration probes
are implemented. Reuse their targeted evidence. The affected-only handoff is prepared; proceed to
final owner release review; do not restart accepted RC-O work or local timing.
Changed-policy recovery/GPU integration and current-source full packaging/suites
remain owner validation. Optional transformation experiments are deferred. The
requirements below retain the implementation and acceptance specifications.

### 0. Immediate milestone — offline registration history and visualization

Implement this before further performance optimization. If an RC-O change is already in progress, finish that small change safely, then proceed here. Separate the existing `DebugSnapshots.h` functionality into a lightweight recorder in the registration core and a standalone installed native executable, proposed name `mplus-debug`. Keep the recorder common to CLI, Nanobind and Pyable; use the existing native transform and resampling API for playback. Preserve debug-disabled behavior and existing registration outputs.

- During registration, capture a versioned chronological manifest and immutable transformation checkpoints only. Each checkpoint must reconstruct the complete fixed-to-moving physical map, including upstream stages, local parameters, fixed parameters, centers, grid geometry and composition order. For SVF use replayable native state including integration settings when available; otherwise document the representation and bounded cost. Never substitute the final map for intermediate states.
- Record stage and level IDs, transformation family, direction, accepted-iteration ID where exposed, elapsed time, event, objective and available per-metric scalar diagnostics. Record initial state, stage/level transitions, rollback, termination and the final accepted map. Distinguish rejected previews, trials and accepted states. Use unique chronological IDs across repeated transformation types. Keep adaptive cadence and physical-motion triggers lightweight, with no extra objective/gradient evaluations. Where an optimizer exposes only level events, label them honestly. Bound checkpoint count and bytes, reserving space for stage boundaries and final state or reporting an insufficient budget explicitly.
- Store input image/label references, fingerprints and physical geometry once. Support in-memory Python inputs through an explicit replayable input snapshot or later input supply with validation. Do not copy large input volumes for every frame. Make the history self-describing, portable and usable after registration exits. Write checkpoint and manifest records safely, report interrupted/incomplete histories, and never represent missing state as replayable.
- Remove debug-only image/label resampling, dense displacement/Jacobian export, grid construction, image compression and BMP rendering from optimizer callbacks. Do not remove QC computations needed to accept a registration or its normal final output. No live-rendering code in the core. Rendering must never change registration behavior or trigger another optimization.
- The separate native executable reads history and original inputs after the run, replays the full map at each checkpoint and produces a numbered BMP sequence, consistent physical planes, intensity windows and grids, with optional annotations and NIfTI warped images, labels, Jacobians and displacement fields. Use linear image and nearest-neighbor label interpolation as configured. Preserve the historical visualization style after inspecting 1.3. Render requested slices directly where appropriate; compute full volumes only when requested. Keep the existing GIF utility compatible with old snapshot directories and new offline exports. Offer a simple documented command and build/install target; do not require Pyable for the native executable. Example proposed interface: `mplus-debug HISTORY_DIR --out FRAMES_DIR`.
- Verify with one tiny deterministic multistage phantom (rigid, affine, rigid, similarity/scale, B-spline; use actual supported stages and enable scale-only tests where available). Demonstrate composition order, mapping equality for recorded checkpoints and final map, on/off trajectory invariance, deterministic offline playback, frame ordering and rollback. Cover SVF and symmetric histories with short targeted serialization/replay checks where supported. Generate a short BMP sequence and optional GIF locally. Report recorder time/bytes, offline render time and remaining limitations separately. No patient registrations or full suite reruns. Commit the working recorder and executable before continuing the speed roadmap.

### 1. Numerical reliability and stage composition

- Reconcile GD runtime/folding, Huber, Charbonnier and MIND line-search failures with saved boundary fixes. Separate targeted derivative passes from recovery and topology evidence. Keep unresolved configurations experimental and out of automatic selection.
- Finish the RC-O compatibility matrix. Distinguish weighted sum, normalized gradient, adaptive reference and fixed per-level balancing. Freeze scales for value and gradient calls. Keep independent derivative overrides explicitly approximate. Prefer native ITK where compatible.
- Use the common stage pipeline for repeated rigid, similarity, affine and residual B-spline or SVF steps. Treat symmetry as a strategy on supported stages. Verify transform order with noncommuting transforms, fixed-to-moving physical coordinates, inverse behavior and rollback. Resample original data for output. Consolidate multilevel affine only after matching its initialization, pyramid, optimizer settings and outputs. Keep a thin compatibility entry point if needed.

### 2. Four speed improvements, measured separately

1. **Shared evaluation.** Reuse transformed points, basis weights, interpolation and gradients only for equivalent geometry, image, samples, transform state, interpolation, derivative and boundary rules. Preserve warp-then-gradient NGF. Invalidate on trial changes, rollback and level transitions. Reuse device buffers and measure transfer overhead.
2. **Sparse derivatives.** Prefer local B-spline support and implicit histogram accumulation where validated. Estimate allocations before work, including thread copies and concurrent GPU contexts. Keep the selected MI estimator unchanged when comparing implementations.
3. **Adaptive sampling.** Extend existing stratified and gradient sampling with optional ROI boundaries and residuals from the previous accepted stage. Retain whole-domain coverage. Separate pyramid spacing, knot spacing and sample count. Freeze seeded points during each optimization phase. Document objective changes or apply appropriate sampling corrections. Compare on a common independent evaluation grid. Check dense metrics separately for actual savings.
4. **Adaptive stopping.** Track per-term progress, gradient norms and conflicts, physical motion and repeated reversals on accepted steps. Start in report-only mode. Test opt-in early stopping against the same quality criteria. Change weights or samples only at explicit checkpoints with fresh optimizer history and comparable validation scores. Preserve anatomical safeguards. Defer Lyapunov experiments.

For equivalent optimizations require value, derivative and mapping parity within established tolerances. For changed objectives require independent recovery and anatomy checks. Compare time to matched quality including setup and retries. Keep gains specific to the measured hardware. CUDA NGF remains experimental until trajectory parity passes.

### 3. Integrate convergence monitoring with offline visualization

Extend the recorder from milestone 0 with accepted-iteration convergence diagnostics and event triggers produced by the shared registration pipeline. Keep rendering in the separate executable. Confirm chronological, complete transformation replay across resolution levels, optimizer switches, repeated stage types and rollback. Reuse the same history for calibration reporting and optional adaptation, maintaining the frame/byte budget and trajectory invariance. Review numbered BMPs and the animation in the final integrated owner benchmark.

### 4. Bounded transformation experiments

- **Automatic stage choice.** At coarse resolution compare stopping with short translation, rotation about a defined center, rigid and similarity probes. Allow scale only when appropriate. Use the same validation points, physical scales, quality guards and total budget. Prefer the simplest meaningful gain. Escalate to affine or nonrigid only with supporting evidence. Log rejected candidates and return a replayable plan.
- **ROI-driven polyrigid initialization.** First test two synthetic structures with different known rigid motions. Fit independent residual poses using matched masks after global alignment. Compare with global-only initialization. Evaluate smooth velocity blending with the existing SVF pathway, checking interior rigidity, joint clearance, interface folding and inverse error. Reject unsafe blends. Handle missing labels explicitly. For Dixon C-5/C-6, 1 is acetabulum and 2 femur. Allow intersubject shape differences. Report guidance-label overlap separately from independent accuracy.
- Keep both experiments opt-in and outside the required v2.1 release gates. Promote only after evidence of benefit. Avoid delaying the longitudinal pilot.

### 5. Calibration, owner validation and release

Reuse the bounded calibrator. Compare only validated optimizer, metric, sampling, stage and backend combinations under explicit time and memory limits. Include probing cost. Save resolved JSON, actual execution, quality, rejected attempts and the best accepted checkpoint. Report failure if none qualifies.

- Agent uses only affected short native tests and tiny synthetic fixtures. Reuse compatible evidence. No patient runs, polling or routine full builds by the agent.
- Prepare one resumable owner handoff with immutable inputs and configuration hashes, per-job status, logs, JSON/CSV and a concise report. Run affected comparisons separately and together. Include one Dixon C-5/C-6 multilevel example with a water-only control, water/fat channels, rollback and BMP review. Limit final Oxford checks to FT1025 and FT1054. Skip unchanged completed jobs. Identify unavailable historical comparisons explicitly.
- Review full builds, CPU/GPU tests, wheel, Pyable, transform replay, documentation, attribution and known limitations once at release. Distinguish completion, convergence, accuracy and topology. No automatic merge, tag or publication.
- Next scientific milestone is longitudinal interpolation with a known intermediate phantom and a held-out real time point where available. Separate anatomical motion from appearance change.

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
