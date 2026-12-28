# AGENTS.md — Mplus v2.1

## Mission

Read [ROADMAP.md](ROADMAP.md), the authoritative F1–F5 final release plan.
Finish a reliable, fast, maintainable, easy-to-install registration framework.
The previous R1–R5 implementation is substantially complete; **do not restart
it**. Read [docs/v21_completion.md](docs/v21_completion.md) and its validation
JSON for exact candidate/evidence and limitations (or the consolidated validation
document replacing them during cleanup). Older milestone instructions are
historical. Follow this file and the active roadmap, not old prompts/reports.
Start from latest `v2.1-dev`; preserve v2.0, valid data, evidence and frozen
handoffs. No merge, release tag, publication or default-environment change
without explicit owner approval.

## Architecture and non-negotiable rules

- **ITK first, with quality and speed.** ITK 5.4.8/C++17 remains pinned.
  Reuse upstream algorithms/adapters for standard transforms, metrics,
  optimizers, interpolation, multiresolution, composition, scales, convergence
  and I/O whenever their numerical behavior, recovery, runtime and memory are
  suitable. Retain custom algorithms only for missing functionality, necessary
  mathematical contracts or demonstrated advantage. Check ITK5/ITK6 and current
  code once per new primitive, record concise decision, avoid wholesale
  migration/rewrites and new dependencies. Do not replace working accelerated
  code with a slower/less accurate upstream version just to reuse ITK.
- One typed config, resolver, capability registry and native registration
  engine. CLI, Nanobind, Pyable, HTML configurator and calibrator share generated
  definitions/defaults/validation and call the same native code; no duplicated
  algorithms or divergent defaults. Specialized transform evaluators and backend
  kernels are fine. Centralize supported combinations and input requirements;
  reject unsupported explicit choices. Auto choices must be supported and
  reasoned, experimental choices explicitly labeled.
- **No legacy Mplus compatibility obligation in active v2 development.**
  Remove obsolete executables, numbered modes, wrappers, flags, schema aliases,
  BMP support and duplicate implementations. Do not break scientific meaning
  silently; document changed defaults/interfaces and update all consumers and
  examples together. Keep external ITK/SimpleITK transform interoperability.
- Separate mathematical objective/derivative, ITK optimizer, execution backend,
  stage/recovery controller, calibration coordinator, history writer and offline
  renderer. Keep code small; split affected dense implementation where helpful,
  delete dead code safely, avoid grand refactors or abstractions without benefit.
  No downstream segmentation/cohort or distributed solver in Mplus core.

## Execute in order (continue independent work; no repeated milestone gates)

1. **F1 — consolidate.** Check Git/source status, ITK, actual CLI/module and
   Pyable imports, hashes and existing saved evidence. Default able was still
   2.0.0.dev0; use matching isolated artifacts. Previous owner handoff at
   `/data/PROJECTS/mplus-regression/runs/handoffs/v21-final-r1r5-01/run.sh`
   is pinned to Mplus 69d2d69 / Pyable 067e8cd, 742 fingerprints verified, not
   executed by the preparing agent. Read supplied results, do not launch/poll
   it or rerun completed compatible jobs. Consolidate capabilities/schema,
   common native execution and optimizer contracts. Verify equivalent JSON
   multilevel affine in one tiny fixture, delete `3DRegAffineMultiLevel`.
   Consolidate old `3DRegCalibrate` into `mplus calibrate`; remove superseded
   other 3DReg* targets/code after carrying over unique required functionality.
   Do not preserve old dev flags or duplicate CLIs. Audit references and build
   targets before deletions.
2. **F2 — composable strategies, anatomy and reliability.** Pipeline is
   ordered stages; each stage defines transform, optimizer, named metrics and
   compatible strategies. Global defaults, stage overrides, supported
   per-metric overrides. Resolution and sampling are distinct. Central
   capabilities cover direction, resolution, sampling, initialization,
   objective/gradient combination, regularization, convergence, quality/recovery
   and execution. Default consistent weighted scalar objective with matching
   fixed value/gradient weights. Restrict nonconservative normalized-gradient
   directions to suitable methods; never use them as line-search/LBFGSB
   derivatives. Remove obsolete numeric/independent weighting modes after
   checking necessary behavior. Inspect ITK ObjectToObjectMultiMetricv4 and
   MultiGradientOptimizerv4; native reuse if mathematically/operationally
   compatible. Otherwise retain a minimal correct shared composition layer;
   no bespoke multigradient optimizer. Keep exact vs approximate term
   derivatives explicit. Add bounded two-scale same-map objective by reusing
   pyramids/channels (optional multiscale inside sequential levels);
   support representative independent forward/bidirectional and only
   compatible joint symmetry, no universal matrix. Freeze weights and samples
   per attempt; cache scales, adapt density/coverage/ROI/residuals only at
   level or fresh-attempt boundaries, reset optimizer. Reuse safe crop,
   overlap, physical-scale and short multistart tools; avoid speculative
   methods.
   Preserve implemented ROI-first/per-label proper rigid proposals, balanced
   global fit and ROI B-spline seed, explicit initial-map precedence, image
   fallback. Complete supported external ITK transform inspect/convert/apply,
   physical direction/composition/domain/fit-error verification and safe
   B-spline regrid; no proprietary format or false inverses. Preserve
   implemented per-stage QC, finite denser-sampling/other declared retries,
   exact rollback to best acceptable composed map(s), fresh optimizer, paired
   atomic restore, optional directional inverse consistency and tissue priors.
   Distinguish independent backward maps from inverses; SVF negative-flow
   inverse is separate. Keep current scope restrictions (ROI surfaces
   independent forward CPU, no linear-after-deformation/repeated SVF, etc.)
   unless real support is implemented. Preserve finite accepted-step
   convergence/advance/retry/terminate, reset on objective/level changes,
   no extra report-only evaluations. Plateau/cap is not convergence or
   anatomical success; safe fallback is not deformable success. Genuine
   Lyapunov control deferred.
3. **F3 — reliable hybrid and speed.** Consolidate CPU/CUDA/hybrid/auto in
   core, one parameter-space derivative and native optimizer. Share
   interpolation/warped samples/sparse basis/device buffers where exact
   geometry/sample/operator equivalence permits, reduce transfers and memory.
   Hardware-aware bounded auto choices, actual placement and reasons; no
   experimental CUDA NGF in auto, no universal MI/GPU preference. Support
   CPU-only and limited GPU, aggregate resource accounting or documented
   limits. Independently concurrent components only when safe and measured
   beneficial; no competing writers or oversubscription. Compare one matched
   short case including setup, transfers, QC, warp, time and RAM/VRAM.
   No unvalidated default speed claims or broad new CUDA kernels.
4. **F4 — user workflow and cleanup.** Simple verified installation, automatic
   two-image/optional ROI command, expert JSON and visual configurator with
   shared native capabilities; Python/Pyable same settings. Bounded single-case
   calibration + dataset manifest mode, common native jobs, held-out cases,
   comparable QC/failure/cost, reusable JSON profile, fixed global budgets.
   No large calibration or patient cohort runs by agent. Optional distributed
   jobs orchestration at application level only. Preserve existing bounded
   immutable synchronous/async checkpoint recorder, no history cost when off,
   queue/frame/byte limits, explicit drops/error/incompleteness, reserved final
   and paired snapshots, safe serialized HDF5/ITK, joined drain. Async opt-in
   until measured benefit; don't run renderer concurrently. `mplus-debug`
   offline only, PNG frames (no BMP compatibility), existing optional
   animation, trajectory/parameter plots, separate windows, common physical
   probe motion, ROI/Jacobian and cached diagnostics across stages/directions,
   correct saved cadence and exact returned-map replay. No new debug metric
   calls/warps while optimizing. Reuse saved histories.
   All new generated artifacts under ignored repo-local `workspace/`;
   add /workspace/ in .gitignore, update scripts, use builds/runs/cache/logs
   subdivisions. Organize maintained test sources logically, not ignored;
   private patient jobs remain external mplus-regression. Inventory and
   remove only confirmed disposable generated duplicates, preserve unique
   results and immutable referenced paths, ask about unknowns. No broad
   git clean -fdx. Consolidate outdated Markdown/READMEs, examples, patches
   and obsolete scripts; short root README (verified installer/quickstart,
   auto/expert configurator, Python, debug), concise roadmap/agents/changelog
   and a few current docs. Preserve unique evidence, notices, attribution,
   limitations and citations in consolidated docs/structured records or
   versioned history; fix links. Do not create another pile of reports.
5. **F5 — final release.** Use saved evidence and only affected missing
   comparisons. Demonstrate real useful deformable recovery for advertised
   image-only/ROI-guided workflows, not fallback-only. Limit real-image gate
   to relevant Dixon C-5/C-6 and Oxford FT1025/FT1054 (not all of them by
   force). Prepare one new pinned resumable owner batch for final changed
   source with supported CPU/GPU suites/builds, matching isolated installed
   wheel/Pyable, interface/configurator and transform/debug replay, and
   missing relevant quality/time/memory. No relaxations of QC, no relaunch of
   passing unchanged work, no outdated binary acceptance. Fix confirmed
   defects or explicitly narrow scope for owner approval. Report blockers
   clearly; stop at owner decision before publishing.

## Strict test, time and artifact policy

- One or a few affected tiny deterministic regression checks per change,
  roughly 30 seconds of local test execution; build only needed targets when
  practical. Reuse existing fixtures/evidence. Test actual correctness:
  derivative/value consistency, common physical map, supported/rejected
  configs, exact pair restoration, budget exhaustion, history invariance,
  installation parity where affected. Do not build an exhaustive
  optimizer/metric/transform/backend/strategy test matrix.
- Profile a demonstrated bottleneck with one matched short comparison,
  at most three brief repeats for noise. Preserve independent QC and resource
  accounting (including preparation, retries, recording, transfer and warp).
  No routine full builds/suites, dataset calibration, patient processing,
  polling or waiting for owner runs. Owner performs long checks and supplies
  saved results. Use immutable pinned source/input/config/artifact hashes,
  per-job budgets, resumable status/logs/structured results and one exact
  command. Never delete or overwrite a frozen batch or false-resume mismatches.
- Record concise gate status and evidence in ROADMAP.md, commit cohesive
  changes, continue independent work without artificial pauses. Stop only for
  a genuine dependency/blocker or final release approval. Sync copied
  instructions in regression workspace and Pyable when touching integrations.
- Patient data, generated medical images, model outputs and local binaries/
  caches must not be committed. Honor original evidence paths and never
  remove licenses or unique owner data.

## Scope freeze

Do not add new metric families, optimizers beyond compatible native ITK reuse,
full exact piecewise rigidity, piecewise-affine/polyaffine/polyrigid,
articulated/mesh deformation, true Lyapunov control, unbounded adaptive
switching, broader CUDA/SVF kernels, distributed single-registration solvers
or ITK6 migration. Use existing SVF/diffeomorphic registration; not another
engine. Keep research options explicitly experimental when evidence is
incomplete. Full release scope is F1–F5; if a new optional combination would
require a major new algorithm, defer it with reasons instead of delaying
release. Next scientific priority: v2.2 longitudinal interpolation and
virtual patients.
