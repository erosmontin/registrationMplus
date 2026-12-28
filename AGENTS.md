# Mplus v2.1 development instructions

## Active owner directive — complete v2.1 (2026-12-28)

Read the **Active release plan (R1–R5)** at the top of ROADMAP.md first.
Use docs/status_2026-12-28.md for the baseline capability/evidence inventory;
do not repeat it. Read historical sections only when relevant.
This section supersedes all earlier milestone ordering, feature additions,
stop-at-gate and testing instructions. Earlier content is preserved as
implementation history and technical context, not permission to restart old
work or expand release scope. Keep v2.0, explicit defaults, accepted artifacts
and patient privacy intact. Work only on the required release gates.

### Permanent ITK reuse rule

Before implementing a new pending primitive, compare current Mplus code with
ITK 5.4.8 and ITK 6 documentation/headers and relevant maintained modules. Reuse
native classes or thin adapters where mathematically compatible, with correct
physical map, derivative, coefficient/field, license and memory contracts. Do one
focused read-only check, record a concise class/version/decision, and continue.
Do not repeat broad audits, rewrite working code for its own sake, install new
packages or migrate to ITK 6 mid-release. Keep ITK 5.4.8/C++17; isolate version-specific
interfaces and avoid deprecated APIs in new work where practical. See the R1
reuse candidates and R4 toolbox-inspired improvements in ROADMAP.md.

### Execute in this order

1. **R1: consolidate and pin evidence.** Inspect current commit/working tree,
   actual imported Mplus version and paths, native artifacts, Pyable revision,
   ITK/build flags and previous manifests. The status audit records source 2.1.0.dev0 vs
   installed 2.0.0.dev0 and 16/258 changed safeguard manifest files; verify,
   reconcile and preserve history. Pin the revision for each validation batch
   and use a matching isolated install. Review existing paired-stage/optimizer/
   ROI-surface handoffs; reuse only relevant matching evidence. Finish affected
   native/CLI/Python/GPU compatibility tests, preserving unsupported restrictions.
   Do not run broad builds or replace the default environment automatically.
2. **R2: anatomical initialization and native bounded recovery.** Implement stage-inherited/overridden QC
   and explicit required/optional input behavior using native registration and
   existing ROI/Jacobian checks. Preserve ROI-first automatic initialization
   with validated physical geometry, explicit-map precedence and reasoned
   image fallback. Required: extend the existing ROI-surface stage, ITK rigid
   surface/landmark alignment and B-spline fitter to return validated per-label
   proper rigid maps, a label-balanced global rigid/similarity initializer and
   a smooth ROI-derived B-spline initializer. Use known physical correspondences;
   distinguish rigid increments from full rigid maps with scaled/sheared upstream
   transforms. Reject unreliable labels and unsafe fits; preserve simpler accepted
   checkpoints, explicit overrides and image fallback. Fit the complete or residual
   map once, seed subsequent image B-splines without double composition, keep
   optional tissue rigidity priors. Prefer the supported ROI seed before image
   deformation in guided profiles when it passes QC, not automatically at any
   cost. Account for initialization, QC and retries within the same finite budget.
   Required initial scope is supported independent forward CPU anatomical work
   plus CPU/GPU image refinement; retain unsupported paired/symmetric surface
   restrictions. Use anatomical Dice/surfaces/strain/volume and sampled
   topology when appropriate, not a single average. Implement finite ordered
   denser-sampling retry and explicit compatible optimizer/step/grid/prior
   alternatives from last/best acceptable composed map, with fresh optimizer
   state. Keep required acceptance fixed. Global attempts/evaluations/time/
   memory and history bounds cover retries and directions; account for costs
   and disclose enforcement gaps. Independent forward/backward paired stages
   accept/reject and restore both maps together; retain joint symmetric atomic
   constraints and reject unsupported combinations. Classify recoverable
   failures explicitly, propagate unexpected failures, report the actual
   returned map and fallback. A surviving initializer/linear map is not a
   successful deformable result. Do not import cohort workflow code into core.
3. **R3: intelligent stopping and switching.** Extend existing native accepted-
   step monitoring with time-window/step-window objective progress, scaled
   cached gradient diagnostics, physical motion and reversal; add bounded
   per-label Dice/surface observations at safe cadence. Respect actual accepted
   states and missing observations, fixed samples/objective within attempts,
   minimum accepted steps/window/patience, no extra objective calls for passive
   diagnostics, optional all/any stop rules and unchanged defaults. Reuse ITK's
   compatible window convergence monitor; reset histories on objective/level/
   stage changes and separate directions. Keep online stopping independent of
   offline diagnostics. Keep quality
   rejection distinct from stagnation and native failure/caps. Implement safe
   stop-level, advance-level/stage, retry or terminate actions in one finite
   declared compatible sequence (e.g. global anatomy -> repeated linear
   corrections -> ROI B-spline seed -> coarse/intermediate/fine B-spline);
   omit needless stages. Preserve map composition, reset optimizer
   state and recheck QC. Plateau alone is not success. Unsupported hooks
   must reject explicitly. Call the simple signals attractor-inspired
   stability monitoring; do not implement or promote true Lyapunov control.
   New unvalidated modes may be report-only or opt-in; never auto-select
   unvalidated combinations.
4. **R4: integrate, do not duplicate.** Guide users through one bounded
   autoconfigurator workflow with two images, optional paired ROIs, presets
   or resource/time budget and expert overrides. Use verified compatible
   candidates, native R2/R3 decisions and the same CLI/JSON/Nanobind/Pyable/
   HTML schema and preflight. Rank acceptable comparable quality and cost;
   distinguish useful nonrigid results from fallback-only maps. Save resolved
   JSON, initializer, attempt actions, actual backend, returned map(s),
   quality and resource provenance. Preserve CPU/CUDA/hybrid/sparse math,
   no automatic experimental CUDA NGF. Finish package/interface and offline
   renderer integration, expose separate display windows/checkpoint-budget
   explanations using saved histories; never re-register to make BMPs.
   Complete the R4 offline/asynchronous history design: no runtime BMP/PNG/GIF,
   warps, Jacobian/parameter plots or extra metric evaluations for debug. Extend
   RegistrationHistory with one bounded optional writer for immutable selected
   checkpoint payloads, serialized safe ITK/HDF5 I/O, hashes and atomic manifests.
   Bound queue RAM, frames and disk; reserve essential boundary/final records
   (both directions), drop/coalesce only optional frames with explicit gaps,
   mark incomplete on failure, flush/join safely and account for drain time.
   Keep synchronous fallback, history opt-in and optimization invariant; no
   extra work when disabled. Never pass mutable optimizer/transform state to
   the writer or launch a concurrent renderer/GPU job. In standalone mplus-debug
   produce offline parameter plots (rigid translation/rotation, similarity scale,
   affine decomposition, compatible-grid B-spline coefficient RMS/max/heatmaps,
   SVF velocity versus physical flow), common physical probe motion across
   stages, cached metric/weight/gradient/step diagnostics and optional anatomy
   visualizations. Preserve exact returned maps, stage/level/attempt/direction,
   rollback and real saved cadence. No fabricated missing values or Lyapunov
   claims. Use the existing tiny history fixture for invariance, saturation,
   writer failure, final flush/replay and one short overhead check including
   peak queue RAM and drain time; no new patient tests. Async default only if
   safe and demonstrably helpful. See R4 for detailed scope.
   Expose generic paired-label inputs and the scoped anatomical initializer
   through the same interfaces. Keep TotalSegmentator/model dependencies and
   domain-specific cartilage/cohort applications external. Apply the bounded
   low-cost toolbox improvements from R4: overlap/eligible-sample preflight and
   recovery, safe padded physical ROI/foreground crops with full-map/original-grid
   QC, optimizer-appropriate physical step/scale estimation, short seeded
   multistart only when warranted, optional robust intensity preprocessing and
   compatible soft anatomical weight maps. Reuse existing ITK and Mplus code;
   budget initialization/probes/QC and keep explicit defaults unchanged. Start
   with overlap/crop/scale improvements, avoid new metrics/optimizers. Robust
   block matching/BBR are optional reuse candidates only, no new algorithm or
   release gate. Record a short reason to skip/defer incompatible or unhelpful
   ideas; prioritize R1–R5 completion.
5. **R5: final owner validation/release.** Review and reuse all compatible
   frozen evidence. Prepare just the affected missing Dixon/Oxford comparisons
   and one current frozen build/package/interface gate. Demonstrate actual
   accepted deformable results for advertised workflows, not merely returned
   safe fallbacks. If failures remain, correct confirmed defects or propose
   explicitly narrowed supported scope for approval; do not relax QC or repeat
   tuning campaigns. Report every gate with commit, evidence and limitations.
   Stop for owner decision before release merge/tag/publication or promotion
   of the default installation.

### Mandatory directional preservation

Preserve v2.0 forward/backward, independent bidirectional, joint symmetric
B-spline and SVF capabilities. Keep inverse consistency optional and directional
priors in their own physical domains. Paired QC/recovery commits/restores both
maps atomically. New unavailable accepted-step hooks and CPU/GPU combinations
must reject or report their explicit scope, never silently alias another mode.
Current implementation/contracts and owner gate: `docs/v21_completion.md`.

### Strict test/time/token policy

- Read existing tests, manifests, logs and cached output first; reuse exact
  compatible evidence. Do not rerun successful patient registrations.
- One or a few affected tiny deterministic checks per change, roughly 30 s
  local test execution target. Build affected targets only when practical.
  Preserve meaningful assertions (e.g. exact map/pair restore, stop-action
  correctness, budget exhaustion, value/gradient or config parity as relevant).
  Reuse the existing tiny two-structure opposite-motion ROI-surface phantom
  for per-label rigid maps/global fit, seed handoff and failure rollback;
  do not add a duplicate phantom or separate test campaign. Avoid a growing
  matrix of every metric/optimizer/stage; test representative
  supported cases and rejection of unsupported ones. Reuse existing fixtures.
- No routine full suite/rebuild, large sweeps, patient runs, repeated timings,
  polling, waiting or monitoring of owner jobs by the agent. Profile only a
  demonstrated remaining bottleneck; one matched short comparison (at most
  three brief repeats for noise), with quality and resource reporting.
- Prepare expensive checks as **owner-run, resumable, fingerprinted handoffs**:
  immutable pinned source/configuration/input/artifact manifest, per-job limits,
  status, logs, structured result summaries and one exact command. No overwrite
  or false resume on changed provenance; prepare affected-only new directories.
  Agent reads completed saved results when owner provides them. Continue
  independent required work without waiting at each handoff.
- Final owner gate once per frozen candidate: CPU/GPU supported builds/suites,
  matching wheel + Pyable installation, CLI/JSON/HTML/native replay, readiness
  docs and attribution. Limit real-image validation to affected C-5/C-6 and
  FT1025/FT1054 only. No cohort or independent new benchmarks. Use fixed
  criteria, saved references and explicit unknowns; report convergence, useful
  deformation, anatomical QC, timing and memory separately.
- Keep work compact: mark R1–R5 implemented/validated/pending/blocked in
  ROADMAP.md with evidence links and commit each cohesive change. Do not
  create lengthy duplicate reports or restart old audits. Keep all completed
  history and frozen outputs. Stop only at genuine dependency/blocker or
  final owner release gate, not after each small task.

### Scope freeze

No new metrics (SSIM included), optimizer families, wholesale ITK migration,
speculative GPU campaigns or duplicate engines. Defer genuine Lyapunov research,
unbounded adaptive transforms/metric weights/optimizer internals, globally exact
piecewise rigidity beyond the required scoped per-ROI initializer, polyrigid/
articulated/mesh models, external TotalSegmentator application, wider CUDA/SVF and ITK6
to independent post-release work. Existing optional providers remain honestly
scoped; unvalidated choices stay outside guided automatic profiles.
Focus on supported reliable image/ROI registrations, then v2.2 longitudinal
virtual patients. Synchronize the older copied instructions in the local non-Git mplus-regression
workspace and relevant Pyable guidance when working there; do not commit patient data or generated patient images.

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

### Optional ROI surface stage implemented / owner integration pending — 2026-12-27

Owner authorized ROI-surface alignment as an explicit stage. `method: roi_surface`
with `transform: bspline` now uses ITK contours/k-d trees/rigid landmark ICP and
the existing coefficient fitter; it hands one candidate map to native QC and
later image stages. CPU independent forward only; explicit missing error/skip,
bounded fitting and classified rollback. HTML editor and Python helper/schema
are implemented, requiring rebuilt native artifacts. Tiny geometric checks pass,
including two opposite ROI motions, physical geometry and positive sampled J;
browser and wrapper checks pass. Full optimized/native-stage/Nanobind/default
parity remains owner-run at `build-v21-validation/roi-surface-01/run.py --execute`.
Do not launch/poll this handoff, rebuild broadly or run patient data. Preserve
all earlier frozen batches, especially sampling retry v4. No speedup or patient
recovery/release acceptance; surface+sampling-retry orchestration and paired
surface plans remain unsupported. See `docs/roi_surface_stage.md` and structured
validation evidence. This explicit owner request extends earlier planned scope.

### Oxford owner refinement reviewed — 2026-12-27

`oxford-ft1025-02` completed and all frozen/artifact hashes match. All stages accepted
and the returned B-spline improves guidance Dice to 0.6666/0.7200 with zero saved-grid
fold samples. This is a scoped 2 mm CPU coarse-map refinement pass; no independent
accuracy/full-resolution/release acceptance. Both B-spline levels hit their cap.
History lacks ten intermediate states; final checkpoint/replay is intact. Shared
image windowing makes the moving image dark; a supplemental local HTML/PNG review
uses separate display windows without changing artifacts. Reuse saved maps/history
for next debug-window/budget work; do not repeat the registration or passed tests.
See `docs/oxford_smoke_owner_review.md` and structured validation evidence.

### Oxford owner failure reviewed / corrected handoff — 2026-12-27

Owner `oxford-ft1025-01` passed build and the two selected native tests, then failed
required ROI initialization before requested stages. Preserve its manifest/status/
history/logs. Prepared `oxford-ft1025-02` with a fingerprint-verified cached Oxford
coarse transform and verified reuse of the identical-source build/test evidence.
No core changes, threshold relaxation or patient rerun by agent. See
`docs/oxford_smoke_test.md` for the owner command, diagnostic distances and scope.
This is a coarse-map refinement test, not from-scratch ROI acceptance. Review saved
results when supplied; do not launch/poll the registration.

### Oxford smoke requested / prepared — 2026-12-27

Owner asked to test their Oxford data. One new FT1025 2 mm CPU handoff is prepared
at `build-v21-validation/oxford-ft1025-01`, with private frozen sources/build and
verified input hashes. See `docs/oxford_smoke_test.md` for the owner command and
scope. No build/patient registration launched; do not launch or poll it. Review
saved results on owner completion/failure. Preparation dry-run is not runtime
or recovery acceptance; planned anatomical providers are excluded.

### Owner anatomical direction / active validation — 2026-12-27

Owner requested guided and expert configuration over one shared implementation,
PRR/local rigidity/polyrigid-articulated extensions, reviewed ITK 5/package reuse
and data-based release gates. See `docs/anatomical_registration_and_itk5_plan.md`.
These are requested milestones, not completed functionality. The vector-valued
optimizer base does not replace the scalar weighted objective. At the read-only
status check the owner `stage-safeguards-02` batch was compiling; preserve its
fingerprinted sources/UI/scripts. This pass changes docs only. Do not launch/poll
owner jobs or install/downgrade dependencies in the active environment. Review
saved results when the owner supplies completion/failure, then continue affected
implementation and validation. Earlier post-release scope is superseded where
the owner explicitly requested the new anatomical candidate milestones.

Final integrity review found 250/258 manifest source hashes match; eight differ
from HEAD, while each affected working file equals HEAD. This docs-only pass did
not change them. Do not accept `stage-safeguards-02` as exact-current-source evidence
or infer which revision each artifact used. Preserve its records; reconcile the
fingerprint mismatch before a new owner-controlled validation output is prepared.

### Optimizer/sequence expansion — 2026-12-27

User authorized additional ITK optimizers and repeated stage handoff. Eight linear
optimizer families, composed linear corrections, positive scale stages and shared
HTML/Python options are implemented pending owner runtime validation. Five browser
workflows pass. The owner command remains `python3 run_safeguard_validation.py
--execute --gpu-build build-v21-gpu` (one line); default output now ends in
`stage-safeguards-02` and includes two new native tests. Preserve old manifests and
results; do not launch/poll owner jobs. Review `docs/optimizer_and_sequence_expansion.md`
for limitations and evidence. Lyapunov-driven switching and optimizer/long-sequence
recovery remain unvalidated; do not claim acceleration or full ITK interchangeability.

### User-authorized safeguard implementation — 2026-12-27

Opt-in independent bidirectional stage-pair checkpoints, current Python safeguard
helpers and visible HTML stopping/fallback controls are implemented pending native
owner validation. Four browser and five prior-extension helper checks pass; no
native/GPU acceptance is claimed. Owner handoff: `python3 run_safeguard_validation.py
--execute --gpu-build build-v21-gpu` (one line). Do not launch or poll it; review
saved manifests/reports when supplied. Follow `docs/stage_safeguard_execution.md`
and the staged design; generalized policies/retries and new Dice/attractor stopping
remain pending. Preserve existing defaults, patient results and release gates.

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

## Prior instructions — superseded by active R1–R5 directive

Follow the opening "Final sequence for v2.1 and the longitudinal pilot" in
`ROADMAP.md`. This section overrides conflicting earlier milestone ordering,
test budgets and feature-scope rules. Preserve the recorded history below.
The objective is a reliable, fast, easy-to-use registration package for other
researchers, with automatic configuration and anatomical fallback at its center.

### Required scope and work order

1. **Autoconfigurator and anatomical fallback are the top priority.** Preserve
   completed RC-O, offline history and sparse-support work. Finish a small
   in-progress change safely, then investigate the current calibration, ROI
   label-distance, quality and rollback implementations. Enable a simple image-only
   workflow and optional paired-ROI guidance. Make ROI-first initialization the
   preferred automatic strategy whenever valid corresponding fixed/moving ROIs
   exist. Explicit initial transforms and strategy overrides take precedence;
   unchanged explicit configurations retain their defaults. Validate paired
   labels, support, physical geometry and correspondence. Propose cheap physical
   centroid/moment alignment, constrain orientation to proper reliable rotations,
   and use bounded coarse ROI-only rigid refinement through existing label-distance
   metrics. Do not trust ambiguous axes or allow large labels to dominate by
   accident. Compare with a simpler/image-based reference and use the validated
   ROI candidate if acceptable; otherwise fall back to documented image-based
   initialization with a reason. Compose the chosen initializer before subsequent
   image or image-plus-ROI refinement without repeatedly resampling the original
   moving image. Keep an accepted ROI state as a rollback candidate. Evaluate candidate quality
   using documented ROI/anatomical and deformation criteria when available.
   Restore the exact last/best accepted composed map after rejection, including
   both directions for symmetric registration. If no state is acceptable, report
   failure, never a silent success. Keep guidance-label scores distinct from
   independent accuracy. Add only missing targeted tiny-phantom checks for known
   physical alignment and different grids, missing/ambiguous ROI fallback, and
   explicit override precedence. Reuse prior rollback tests.
2. **Consolidate the existing bounded calibrator as the main user workflow.**
   Expose a small number of understandable speed/quality presets or a time budget,
   optional ROIs, and expert overrides. Select from validated metric/weight,
   balancing, optimizer, pyramid, sampling, grid, regularization and backend
   profiles within finite time, candidate and memory budgets. Avoid exhaustive
   searches. Screen acceptance before ranking. Report unavailable ROI measures,
   rejected candidates, actual backend, stop reasons and fallback. Return reusable
   resolved JSON and quality/resource evidence, including initializer selection,
   actual transform or reproducible reference, QC and reasons for fallback. Charge
   initialization to the calibration budget and reuse valid initializers across
   compatible candidates. Include probe overhead and distinguish calibration from
   full registration time. Do not claim the global
   optimum. Keep explicit registration defaults unchanged and experimental
   configurations out of automatic selection.
3. **Measured computational efficiency.** Preserve existing profile evidence,
   sparse label Jacobians and shared local-support improvements. Profile/audit
   remaining redundant interpolation, transformed coordinates, gradients and
   Jacobians across compatible metrics. Implement shared interpolation where
   measurements establish substantial opportunity; around 20% end-to-end
   improvement at matched quality is a practical screening target, not a hard
   universal threshold. Document negligible remaining gains rather than starting
   speculative rewrites. Preserve mathematical semantics, trial/cache invalidation,
   sparse/implicit derivative strategies, actual CPU/CUDA/hybrid placement and
   memory safety. Use current pyramid/sampling and stopping infrastructure.
4. **Stabilize existing numerical and user interfaces.** Reuse RC-O tests and
   corrective evidence; fix confirmed release-critical defects only. Preserve
   native optimizer compatibility, physical transform composition, ROI quality
   checks, normal outputs, common CLI/JSON/Nanobind/Pyable and frozen v2.0.
   Offline complete-map history and native `mplus-debug` are implemented; finish
   installation and native/Python integration validation. Preserve BMP/GIF
   rendering outside optimization and bounded recorder behavior. Simplify
   duplicated code only where brief equivalence checks justify it. Document
   two-image registration, calibration, ROI-guided fallback, configuration replay
   and offline BMP generation using verified installed interfaces.
5. **Final validation and release.** Prepare affected-only resumable owner batches
   and one final integrated Dixon/Oxford validation. Reuse pending frozen
   corrective/optimizer handoffs and compatible results. Perform final installed
   wheel, CPU/GPU builds and tests, documentation and attribution review once
   under owner control. Report quality, convergence, resource use and limitations
   separately. Stop for owner release approval before merging, tagging or
   publishing.

### Explicitly deferred extensions

Dynamic residual-driven sampling, adaptive metric weights and optimizer control,
advanced Lyapunov analysis, automatic transformation-sequence selection, polyrigid
and articulated transforms, mesh/point-set registration, TotalSegmentator
integration through Pyable, wider CUDA/SVF support, extra metrics/optimizers,
mixed precision and ITK6 migration are post-release extensions. Do not treat their
implementation or validation as v2.1 gates. Keep experimental paths optional.
The next scientific priority is longitudinal virtual patients (v2.2), while
incremental improvements can be developed independently.

Continue automatically through independent required work after targeted checks.
If expensive validation is pending, prepare the owner handoff, mark the gate
pending and continue independent work without waiting or polling. Fix genuine
release-critical defects and record evidence and limitations. Commit completed
components locally. Never describe an unvalidated feature or rejected deformation
as accepted. Stop for a genuine blocker or final owner release decision. Do not
introduce unrelated algorithms, dependencies, tuning campaigns or duplicate engines.

### Minimal testing and owner handoffs

- Inspect saved manifests, logs, result files and existing native tests before
  running anything. Reuse successful evidence whenever the tested implementation
  and relevant configuration are unchanged. Do not repeat successful patient runs.
- After a code change, build only the affected targets if practical and select
  only the tests exercising that change. Use the existing tiny deterministic
  synthetic phantom and relevant directional finite differences, transform
  replay or interface checks. A roughly 30-second local test budget is the
  normal target, not a reason to remove essential numerical assertions.
- One short paired timing experiment is sufficient to screen an optimization.
  Use at most three short repeats when variability warrants them. Record
  evaluation counts, elapsed time and memory alongside recovery and Jacobians.
  Do not claim a general speedup from a single workload.
- No routine full CTest/Pyable suites, full rebuilds, exhaustive sweeps,
  long stress tests, patient registrations or repeated Oxford validation.
  If a necessary build or test is expensive, prepare it for owner execution
  and continue independent work. Use existing builds and fixtures when valid.
- Expensive validation belongs in resumable owner-run batches containing only
  affected jobs, immutable resolved configurations and input fingerprints,
  per-job deadlines/status, structured results and logs. Supply one copyable
  command. Completed jobs resume/skip only when provenance matches. Do not
  launch those batches, wait for them or poll them.
- Final release validation runs the full CPU/GPU builds, relevant test suites,
  wheel and installed Pyable checks once under owner control. Reuse prior
  compatible results. Prepare one comprehensive Dixon C-5/C-6 multilevel
  comparison including water/fat channels, automatic configuration, ROI fallback
  and offline BMP review.
  Limit final Oxford checks to FT1025 and FT1054. No cohort-wide registration.
  Report actual quality, performance, convergence and limitations separately.
  Unresolved experimental configurations cannot count as release passes.
- Keep regression-workspace and Pyable instructions aligned with these rules
  when working in those checkouts. Preserve patient privacy and do not commit
  data or generated patient images.

---

## RC-O details — metric composition and optimizer interoperability

Owner directive (2026-12-22) for the first phase of the final sequence.
The scope of subsequent phases is defined in the opening instructions.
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


## Historical owner strategy — feature completion before final audit

This section records the earlier feature-completion strategy. The opening
instructions now govern sequencing and testing. Preserve the validated v2.0 branch and accepted work. Complete
features before comprehensive optimization/validation. Do not reopen a completed
development milestone unless a confirmed defect affects subsequent implementation.
Keep unresolved limitations explicit; successful process exit is not anatomical,
derivative, trajectory-parity or topology acceptance.

The owner completed real-image Dixon benchmarks at multiple resolutions. The latest
2.5 mm batch, `runs/dixon-lowres-05`, completed all 18 registration configurations
successfully. Saved results demonstrate CUDA acceleration for this hardware and
workload; folding, NGF trajectory parity, memory and other limitations remain open.
These are single-run exploratory results, not general performance or quality claims.
Preserve all cached runs; never repeat completed patient registrations.

Complete the following **sequentially**, preserving implementations already complete:

1. Symmetric/SVF robustness and memory efficiency, with GPU acceleration where
   practical. Preserve integration derivatives, inverse consistency and mandatory
   discrete topology guards. Complete GPU coverage is not a release requirement.
2. ROI-aware acceptance and automatic last-acceptable rollback, including configurable
   tissue-specific anatomical and surface criteria: overlap, HD95/ASSD in mm, shape,
   volume, strain and Jacobians. Preserve existing passing code and audit every
   rejection/fallback; do not silently return an unacceptable initialization.
3. Historical debug visualization, adaptive accepted-iteration/anatomical-motion/
   multiresolution snapshots and animation generation. Support warped images/labels,
   displacement, Jacobians and deformed grids; preserve the optimization trajectory
   and negligible disabled overhead, with configurable resolution/path/frame budget.
4. Additional metrics, implemented and committed independently: LNCC; MIND or
   MIND-SSC; robust SSD with Huber and Charbonnier losses; physical landmark distance.
   These are now authorized v2.1 work, superseding the previous v2.2 reservation.
5. Multi-image registration with one shared transformation, independent image
   geometries, per-channel metrics, masks, metric weights and spatially varying
   contributions. Keep physical-space correspondence, normalization and derivatives
   explicit; avoid resampling assumptions that require identical channel grids.
6. Hardware-aware automatic calibration from fixed/moving images, optional
   corresponding ROIs, available compute/memory and a user-defined time budget.
   Use bounded low-resolution screening/progressive refinement; reject unacceptable
   deformation rather than maximize Dice alone. Return reusable JSON configurations,
   quality reports and full provenance; report unavailable ROI measures explicitly.

Maintain mathematical consistency, physical coordinates, composed transforms,
minimization signs, parameter ordering, value/derivative weighting and existing
scientific defaults. Preserve simple C++, JSON, CLI, Nanobind and Pyable interfaces,
CPU-only builds and honest cpu/cuda/hybrid/auto placement. Unsupported GPU components
must be reported as CPU fallback or explicit failure, never claimed accelerated.
Prefer maintained ITK5 implementations when suitable; avoid unnecessary dependencies
and duplicated computational paths. Hardware portability and conservative memory
management remain required; experimental CUDA NGF stays excluded from automatic
preference until matching evidence supports acceptance.

Testing during implementation: add short targeted correctness tests per feature,
check analytical derivatives with finite differences, and reuse one small synthetic
phantom. Agent tests/registrations expected to exceed 30 seconds normally become immutable,
resumable owner-run scripts with structured results/logs/provenance. No repeated
patient registrations, extensive tuning, exhaustive matrices or prolonged GPU tests.
Commit each completed component independently. Continue to the next milestone
without waiting for approval unless a genuine blocking issue is encountered;
unresolved experimental paths do not indefinitely block independent feature work.
Do not wait or poll while the owner runs expensive validation.

After implementation, perform a dedicated final audit of:

- Mathematical objectives and derivative correctness; metric normalization and
  combined gradient scaling.
- Transform composition/coordinate conventions; interpolation, boundary conditions
  and sampling; multiresolution and B-spline refinement.
- CPU/GPU numerical consistency, actual execution placement and memory management.
- Symmetric registration, SVF integration and Jacobians/topology guards.
- ROI rollback correctness and calibration methodology.
- API consistency, usability and documentation across all interfaces.

Prepare a final **resumable owner-run benchmark covering all supported metrics and
transformation families**, with immutable configurations, structured quality/runtime/
memory/Jacobian/termination reports and reused historical evidence where applicable.
Preparing this benchmark does not authorize the agent to execute patient runs.
Stop for owner approval before merging, tagging or publishing.

Read `readme.md`, `ROADMAP.md` and the canonical testing-workspace instructions
at `/data/PROJECTS/mplus-regression/AGENTS.md`. These owner requirements apply
across the Mplus, regression and Pyable workspaces. Preserve frozen v2.0 and
historical branches, results and patient inputs. Never merge, tag or publish
without owner approval.

## Recovery and milestone sequence

After interruption inspect Git, working files, fingerprints and saved results.
Preserve successful evidence; repeat a check only when relevant source changed
or evidence is missing. Persist new logs under `build-v21-validation`, not `/tmp`.
MI/NMI parity/interfaces are owner-accepted; its M1200 speed/RAM gate failed.
Retain explicit CUDA MI/NMI, but auto must prefer CPU without matching performance
evidence. Review saved phases only; no new MI/NMI optimization campaign.
Follow the current feature sequence above; retain completed CUDA/NGF/hybrid/spatial
work instead of restarting it. Commit each component, update the roadmap and disclose
failed/deferred validation. No optimizer tuning campaigns.
Earlier LNCC/MIND/multi-image deferral is superseded by the current v2.1 strategy.

## GPU portability and resources

Detect runtime capabilities, available VRAM and operation support. Do not hardcode
Quadro M1200 assumptions. Retain configurable CUDA build architectures and device
selection. Allocate conservatively, bound caches and handle allocation failures
with explicit failure or reported `auto` fallback. Preserve CPU-only builds.
Document tested CUDA/hardware versions separately from build requirements; never
claim compatibility or speed on untested devices. Keep local measurements short;
prepare immutable owner-run scripts for larger HPC benchmarks.

## Execution and mathematics

Implement `cpu`, `cuda`, `hybrid` and `auto` through the shared C++ implementation
and existing JSON/CLI/Nanobind/Pyable interfaces. Hardware selection should normally
require one configuration option. Combine CPU and GPU metric contributions in the
same objective and parameter derivative. Minimize transfers/synchronization and
report the actual backend per component, including unsupported operations.

Maintain one minimization convention, physical geometry and parameter ordering.
Validate combined values/derivatives including regularization. Consistent mode
uses matching value and derivative weights; retain independent derivative weights
and approximations as explicit, documented modes. Add optional per-metric value
and gradient diagnostics. CPU/GPU derivative agreement is not proof of an exact
objective derivative: preserve and document inherited MI/NMI central-difference
approximations and measure finite-difference discrepancy separately.

## Debug visualization milestone

Recover historical debug image generation from `1.3` without modifying that branch.
Support warped images/labels, displacement, Jacobians and deformed grids. Adaptive
snapshots may trigger at initialization/termination, accepted optimizer iterations,
multiresolution transitions, RMS physical motion since the previous frame,
objective improvement and maximum elapsed time. Configure resolution, directory
and frame budget; provide a simple animation utility. Debugging must not change
the optimization trajectory and disabled overhead must be negligible. Expose
controls through existing JSON/CLI/Pyable paths.

## Bounded validation

Use existing small phantom and targeted tests; at most three short timing repeats.
Check CPU/GPU/hybrid parity, combined derivatives, allocation failure and snapshot
correctness at the relevant milestones. Measure whole registration, transfer
cost, peak RAM/VRAM, accuracy and termination; separate CUDA acceptance from
absolute recovery. No patients, exhaustive searches, long stress tests or broad
benchmark matrices. Existing regression suite only at milestone gates.


## Owner continuation directive (2026-12-21)

Accept MI/NMI numerical/interface validation separately from its failed workload/
hardware performance gate. Do not let that accepted limitation block NGF and later
authorized milestones. Existing phase data does not isolate histogram construction,
synchronization or sparse accumulation; report that gap without rerunning completed
measurements. Prepare a standalone owner-run larger-image/modern-GPU benchmark.

Proceed NGF (automatic eta, dynamic derivatives, precomputed modes), then hybrid,
hardware-aware per-component selection, combined derivative checks/diagnostics,
and remaining roadmap work including adaptive debug and **optional automatic
time-budgeted calibration**. Calibration is a separate opt-in milestone, with an
explicit wall-time/evaluation budget, provenance and reports; preserve scientific
defaults and do not tune registration parameters to pass tests. Hardware/workload
speed evidence is required for automatic GPU preference. Preserve simple existing
JSON/CLI/Nanobind/Pyable paths, physical units and CPU-only builds. Targeted small
phantom checks only; local timing at most three repetitions per new gate, no laptop
stress, patients, repeated successful tests or exhaustive tuning.


NGF gate21.3: component parity/interfaces passed, but the single paired optimizer
run failed declared final-mapping parity (.0423mm). Preserve this unresolved result;
no tuning/repeated timing to hide it, no claim of acceptance, no automatic NGF
preference. Explicit CUDA NGF remains experimental; report CPU initialization,
float numerical sensitivity and RAM increase. Hybrid work must retain this limit.


## Dixon robustness priority and owner-run limit (owner directive 2026-12-21)

Resume committed v2.1-dev; preserve v2.0 and all completed C-5/C-6 evidence under
runs/dixon-lowres-01 and runs/dixon-timeout-retry-4threads. Label 1 is acetabulum,
label 2 femur; both are bone. Do not repeat their registrations. Prioritize invalid
cubic support caches and configured VRAM failures using tiny numerical reproducers,
then hybrid placement and conservative auto selection / combined derivatives.
Never increase memory limits or suppress validation to pass. Correct anatomical
comparison initialization to approximate when absorbing nonrigid similarity; match
MI/init/grid/optimizer in control and tissue-rigidity comparison. Evaluate Dice,
surface distances, physical bone strain, per-bone Jacobians and domain folds.

Investigate symmetric objective components/scaling, physical geometry, derivatives,
initialization and memory before acceleration. Preserve SVF discrete-Jacobian guard;
failed trajectories are not acceleration targets. Stop for owner validation of
material fixes before advanced acceleration. Next sequence remains spatial
regularization, SVF/consistency, adaptive debug/animation and hardware-aware,
time-budgeted calibration; calibration assesses anatomy, plausible deformation,
runtime and memory, never Dice alone.

Agent runs short targeted numerical checks only. Any registration/test expected
to exceed 30 seconds is normally an immutable standalone owner-run handoff, with
configs/fingerprints, structured results, logs and resumability. No polling or
waiting for owner runs. Commit each independent correction and update roadmap;
report unvalidated gates honestly, retain simple shared interfaces.

Hybrid/resource sub-gate: short combined CPU MI/NMI + CUDA MSE/NGF + CPU
regularization parity PASS; CPU-only fallback and shared interfaces verified.
Auto stays CPU with no accepted workload/hardware evidence; per-context caps are
not a whole-registration memory limit. Do not claim global shared image storage,
NGF trajectory acceptance or accelerated SVF. Stop for the frozen owner Dixon
robustness/anatomical pair before advancing invalid trajectories.

Owner robustness batch reviewed: selected CUDA cache/budget cases PASS, MI/MSE
mapping parity PASS, NGF trajectory FAIL7.349mm. Memory reduction/absolute quality
remain unmet; corrected bone-prior initialization does not remove compression or
folds. See docs/dixon_robustness_review.md. Preserve completed evidence and stop
for owner gate review; do not interpret successful process exits as acceptance.


Owner continuation after robustness partial acceptance (2026-12-21): cache/budget,
MI/MSE and short hybrid implementations are preserved. Investigate NGF with fixed
saved initialization/CPU/CUDA solutions, physical geometry/composition, eta,
interpolation and gradients; no repeated optimization. Confirmed bugs require
short reproducing tests. Sensitivity alone requires evidence, not assumption;
CUDA NGF remains experimental/auto CPU until acceptance. Review physical metric/
regularizer gradient scales and optional quality rejection without default changes.
Continue authorized roadmap milestones independently; unresolved experimental NGF
and advanced real-image trajectories must be explicit limitations, not indefinite
blocks to unrelated development. Calibration must reject unacceptable deformations.
Only short checks; >30s experiments are resumable owner handoffs. No Oxford or
successful-registration reruns, tuning, v2.0 edits, merge/tag/publication.

Deformation-quality checks are optional final acceptance, not optimizer barriers
or proof of topology. Keep default disabled; report/reject failures honestly.
Do not normalize/reweight image/prior terms automatically using gradient norms.
CUDA NGF dot-precision correction has fixed-state evidence, not trajectory approval.

Spatial CUDA sub-gate21.4s: optional unidirectional B-spline priors validated on
small phantom; one timing pair only, RAM increases, auto remains CPU. Native
regularization_cuda statistics are separate from image-metric cuda statistics;
per-context cap is not aggregate. Symmetric/SVF still CPU, no acceleration claims.
Preserve owner intermediate commit373eb70 and saved benchmark successes.

Changed-component batch v21-ngf-spatial-01 is immutable and WAITING_FOR_OWNER_RUN:
corrected NGF and new CUDA-prior counterparts only, reusing cached CPU outputs.
Do not modify snapshots or rerun completed jobs; review results on owner reply.
Fixed-parameter precision is not NGF trajectory acceptance. Approximate-matched
prior parity does not make the known folded anatomical maps acceptable. See core
docs/ngf_spatial_owner_validation.md. Symmetric/SVF GPU, adaptive debug and automatic
calibration remain pending, explicitly separate from the preserved successful CUDA
components. No repeated Oxford/patient registrations by the agent.

Completed NGF/spatial owner gate reviewed (core docs/ngf_spatial_review.md).
Frozen hashes verified, no reruns. Accept CUDA spatial implementation: CPU/GPU map
max7.04e-13/1.03e-11mm, Dice/folds identical, observed3.63×/3.84× vs cached CPU,
owned220.46MiB below256 cap; RAM~17.8% higher and anatomical folds~3% remain.
NGF final mapping FAIL1.3876mm/RMS.24155mm despite improved precision; experimental,
auto CPU. All hit iteration caps. No further tuning or full GPU completion gate.


RC-Q targeted gate passes: optional tissue ROI metrics and explicit last-passing
stage rollback, symmetric pair atomic init/final. Preserve disabled defaults,
rejected optimizer audit, explicit quiet-mode fallbacks and no-acceptable-checkpoint
failure. These are acceptance checks, not topology guarantees or optimizer barriers.
Patient thresholds/behavior remain owner validation. Continue sequential RC-S work;
full GPU acceleration is optional for release. Do not repeat owner registrations.


## v2.1 feature completion / final owner review

RC-S/Q/D/M/X/C implementation and dedicated source audit are complete on v2.1-dev.
Preserve accepted commits, frozen v2.0 and patient results. No new feature or tuning
cycle is authorized by this completion status. Final full CTest/wheel/framework
validation is owner-run via v21-regression-rc-01 and v21-framework-rc-01 under
runs/handoffs; do not launch or poll them. Numerical targeted evidence and open
limitations are in core docs/v21_release_candidate.md. Owner results may reveal
confirmed blocking defects; fix those with short reproducers. CUDA NGF remains
experimental; SVF/new physical terms remain CPU; no global topology guarantee.
Do not merge, tag or publish before final owner approval. Earlier pending-feature
and routine milestone-wait text is historical and superseded by this status.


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
