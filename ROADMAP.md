# Mplus v2.1 — authoritative F1–F5 final release plan

Goal: reliable, efficient, maintainable registration with simple configuration,
anatomical initialization, finite optimization/recovery, composable strategies and
truthful CPU/GPU execution. F1–F5 supersedes historical R1–R5 instructions; do not
restart completed milestones. [AGENTS](AGENTS.md) defines execution policy.

## Current status

Owner-authorized experimental recurrence signal is implemented in the existing
accepted-step strategy monitor, with bounded physical-map history, temporal-neighbor
exclusion and existing patience/actions/QC. It remains opt-in and outside automatic
selection; no adaptive DOF/model switching or attractor proof is claimed. Same-case
CPU comparison preparation reuses the frozen Lyapunov handoff's completed matching
baseline and Lyapunov outputs, with only ten new recurrence jobs. Missing references
remain pending without waiting or restarting them. Focused native cycle/drift/invalid-
state/bounds/progress/stop and report-only map/evaluation invariance checks pass;
CLI JSON replay, 11 native Python configuration checks, browser selection/defaults
and frozen-reference resume/rejection protocols also pass. Prepared owner command:
`/data/SRC/mplus-recurrence-cpu-01/run.sh`, source
`6718a271fd3aafce4eadaf390470d2f8c9e3ce6d`, manifest SHA-256
`e41388d1fee139e13ac2f765b377b0e911fa8e75ba021331dad2aad2ac9b65ca`.
All 681 frozen fingerprints were created after reference-input verification; ten
new configs pass native preflight. See [scoped evidence](docs/validation/v21_recurrence_cpu.json).
The owner batch has not been executed by the agent.
Patient quality, overhead and comparative benefit remain unvalidated. A publication
would need independent anatomical accuracy, a conventional stopping comparator and
subject-level evaluation beyond the three-subject pilot. Automatic model complexity
control remains a later v2.2 research opportunity, not an expanded release gate.

Owner-authorized experimental Lyapunov-inspired stop: an opt-in accepted-step
candidate energy (mean squared physical probe motion) requires non-increasing
energy, small motion and existing iteration/patience gates. It does not estimate
an exponent or prove stability. RSGD accepted objective values are unavailable;
LBFGSB can additionally require an objective window. Existing defaults, atomic
quality gates and unsupported joint/SVF early-stop restrictions are unchanged.
Focused native motion-energy/contraction/patience/optimizer-stop tests and CLI /
Nanobind repeated-stage configuration checks pass; patient recovery, reliable
trigger rates and performance remain owner validation, not release approval.
CPU owner handoff `/data/SRC/mplus-lyapunov-cpu-01/run.sh` pins source
`0d2f13c1a4e7bfa0ee86cf87a6a32552290ce8ce` and manifest SHA-256
`7da467721b5b6f54a94337c7eb094719d1d7079cdcbb1c8b89ee2f67d0b276e5`.
It contains seeded left-hip Oxford subjects FT1071/FT1111/FT1059, common WATSf
reference FT1054, nine WATSf/WATSf, WATSf/T1 and T1/T2-first-echo comparisons,
plus known-flow synthetic control, each with stopping off/on. WATSf is water-
selective FFE, not established Dixon. Matched baseline, saved-map QC, image NMI
and overlays, triggering and evaluations are reported; no independent anatomical
labels are claimed. A very short 2-iteration-per-stage integration smoke produced
1.938 mm RMS vs 0.777 mm identity; it is an execution check and a recovery failure,
not evidence of quality. The owner batch has not been run; release remains pending.

The owner ran the two-structure synthetic comparison at
`/data/SRC/mplus-validation-cpu-02-phantom-01/run.sh`. It reuses the existing
analytic flow at a new 32³ resolution and compares image/ROI-guided pipelines
against known physical maps, reporting identity and returned RMS, per-label Dice,
sampled Jacobians, stops and rollback. It uses the CPU-02 native module, one
thread, 8 GiB virtual-memory cap and 240 seconds per case. Frozen manifest SHA-256:
`bd79330d40b42f67748ea0733236f619c62959d469fb7b03514bf168a17e6478`.
The image-only job completed with accepted B-spline checkpoint: mapping RMS
0.46980 mm versus identity 0.77685 mm, no folds on 13,824 sampled points; the
B-spline levels hit iteration/evaluation caps. The ROI job saved its map, but
the test harness failed to serialize a NaN diagnostic; its optimizer reports and
checkpoint acceptance were lost. Offline saved-map recovery gives RMS 0.46034 mm,
minimum sampled Jacobian 0.85192 and no sampled folds. Mplus/SimpleITK maps agree
at three probes; ROI guidance is not independent validation. Full recovery evidence
is `/data/SRC/mplus-validation-cpu-02-phantom-review-01/review.json`. Neither
registration was repeated. The regression helper now serializes nonfinite
diagnostics as null with explicit paths; immutable original handoff preserved.
Concurrent workloads affect timing. Synthetic accuracy is not patient or general
accuracy; ROI convergence and accepted deformable state remain unknown.

An owner-run saved-map quality review is prepared at
`/data/SRC/mplus-validation-cpu-02-quality-01/run.sh` for use after the CPU-02
remaining batch finishes. It compares identity and returned maps per label with
Dice, ASSD, HD95, volume ratio and ROI overlay PNGs, retaining reports and
fallback/stop evidence; no registration is repeated. Guidance labels are not
independent validation. A tiny known 1 mm translation and report-resume check
passed; patient-quality review has not run. See the review bundle manifest.

CPU-02 remaining validation is prepared, not run, at
`/data/SRC/mplus-validation-cpu-02-remaining-01/run.sh` (manifest SHA-256
`193f689283fad3f0fb92d5e1ea052a41421ab86bdd6e9d34221cf74ebce90463`).
All 1,215 frozen files verify. It reuses the 53 passing CTest entries and the
affected-only correction evidence, builds in a new isolated directory, checks
installed interfaces, then runs the three original Dixon/Oxford cases and bounded
calibration. The async correction is saved-history replay, not a complete rerun
of the originally failing offline-history test. It is CPU-only and uses production
revision `02cda4e`; current progress, GPU, and final release acceptance remain
separate. Owner execution and scientific review are pending.

CPU-02 owner review: 53/56 CTest entries passed. Corrected two CPU-only test
expectations; unchanged explicit unsupported CUDA still rejects. The history
completeness fixture now has sufficient bounded frame capacity; production drop/
incomplete/final-map policy is retained. Saved-map replay verifies completeness,
intentional essential loss and exact final state without rerunning registration.
Affected-only continuation and evidence: `docs/validation/v21_cpu02_corrections.json`.
Existing original build, results and manifests remain immutable; final package/
useful-deformation release gates are not waived.

CPU-02 correction pin: `428e9fbfcdbd1999b0b7572abaf2bd02656e47b9`.
The affected-only server continuation completed successfully at
`/data/SRC/mplus-validation-cpu-02-affected-01/run.sh`.
All 558 reused-baseline, 8 continuation and 25 output fingerprints verify. All seven
steps passed; sufficient queue lost 0 checkpoints, forced constrained queue lost 20
essential checkpoints with explicit incomplete reporting, and both final maps match
the saved reference within 1e-12 mm. Python CPU rejection passed; CUDA execution
was correctly skipped. The 53 unchanged successful CTest entries are reused; no
full-suite rerun or patient registration occurred. It reuses original
`02cda4e` production headers, ITK/link flags and Python module; only two test
translation units compile. It runs their CPU contract/saved-history replay plus
the affected Python methods, not patient registrations or the successful suite.
Local affected checks pass, including sufficient/constrained queue replay and
exact returned maps. The separate live-progress implementation is `a3715dd`;
the original server CLI remains unchanged and requires a current-source rebuild
to expose its new presentation flags.

Owner-requested live text progress is implemented for direct registration:
`--progress` / `--progress-seconds`, default off, quiet suppresses, flushed stderr
with cached native observations and explicit value/iteration scope. Independent
forward/backward, joint B-spline/SVF and managed-attempt propagation are covered.
One tiny native invariance test and the focused CLI test pass; no extra metric
calls, snapshots or rendering. Existing frozen owner handoffs remain unchanged;
this optional presentation patch does not certify current installed packages/GPU.

Continuation starts at owner commit `5ea7b7ce5cfbe47bcae08a83d9720ca857614366`;
origin/v2.1-dev was fetched and matched. ITK remains **5.4.8 / C++17**.
Default able remains Mplus2.0.0.dev0 / Pyable3.0.2 and is not promoted.
Current detailed contracts are in six [guides](README.md); unique evidence is in
[docs/validation](docs/validation.md). Old prose is recoverable using the
[documentation history index](docs/validation/documentation_history.json).

| Gate | Implemented | Targeted evidence | Pending / blocked |
| --- | --- | --- | --- |
| F1 — consolidation | Shared native metric/optimizer/transform catalog, generated editor schema/defaults, named one-weight objective, retired 3DReg/Boost/wrapper/BMP paths, required-input/placement errors | Typed/JSON affine pyramid maps and evaluations match; native config/constant-NC/paired-label and anatomical initializer checks;56 CLI/Python/HTML checks | Final current-source CPU/GPU/wheel installation gate owner-run |
| F2 — composable strategies/reliability | Global defaults/stage overrides, optional same-map two-scale objectives, checked ITK transform inspect/convert/regrid, existing anatomy/QC/recovery/stopping and paired modes retained | Nonzero two-scale FD1.54e-10; known paired physical maps with direction-specific two-structure ROIs preserved (zero-step dispatch, not recovery); fit tolerance checks | Useful real-image deformation and enabled-control usefulness remain owner acceptance; unsupported combinations reject |
| F3 — hybrid/efficiency | Existing sparse/shared kernels; reuse prepared upstream moving data across scales; explicit unsupported CUDA rejects; finite CPU/hybrid probes with actual-execution/paired-parity/benefit screens | CPU-only hybrid value/gradient parity exact; placement and backend protocol pass; inherited mixed directional FD discrepancy~2.23e-4 disclosed; previous actual GPU evidence reused | New placement/two-scale GPU performance and current-source resource acceptance owner-run; no new speed claim or automatic NGF preference |
| F4 — usability/workflow | Shared HTML defaults/selects/strategy controls; native/Python/Pyable helpers; finite dataset coordinator and separate evaluation QC; saved-map automatic export in both directions; wheel-carried native executables; PNG-only debug; workspace/docs cleanup | Public map/QC/export/resume and isolated CMake payload checks without registration;13 calibration protocol tests;dataset protocol;browser affected checks;30 cached PNG frames and PNG animation | New isolated wheel/CLI/renderer/Pyable install and larger scientific dataset generalization pending owner; Windows/Docker unvalidated here |
| F5 — final gate | Immutable resumable final handoff prepared; isolated install and native/CLI/Python/configurator/history/real-image gates | Protocol proves completed jobs skip and changed artifacts reject; four final configs pass native dry-run;610 frozen fingerprints verify; previous frozen handoff untouched | Owner execution/scientific review pending; no independent implementation blocker; release not approved |

Targeted checks and exact artifact hashes are consolidated in
[structured F1–F5 evidence](docs/validation/v21_final_f1f5.json). A local Release/O1
build is scoped development evidence, not release performance acceptance. Five
browser workflows passed initially; a confirmation-dialog timeout in the harness
was corrected and the affected optimizer and new resolution tests then passed.
No successful patient registrations, full suites or owner jobs were repeated.

## Final candidate and owner command

**CPU server portability correction:** GCC 11.4 rejected an ambiguous ITK Vector
constructor. Source revision `18487cacd9686c76ad5ae213e9a77dcc2e6867b5` assigns the same offset components
explicitly. The server preparer verifies original scientific config/input hashes
but freezes the corrected source and matching Pyable. The subsequent linker
failure exposed a CMake package-directory issue; revision `5edbd77aa30527dab9c8ca42fe68c449f7479c44`
creates the directory explicitly and copies named Python files. The older laptop handoff
remains immutable and is not current-source acceptance; successful server rebuild
and affected validation are pending. No mathematical or QC change.


Implementation candidate: **`d7fab10cfbc4d8b6d517e4fd743ee1de2142f0b9`**.
Matching Pyable: **`1756ed0700378ef90e26f242afb17e4793667e57`**.
Subsequent documentation-only pin updates do not change frozen source.
The new batch is prepared, **not executed**;610 source/dependency/input fingerprints
verify. It retains the previous handoff and cached results at their original paths.

```sh
/data/PROJECTS/mplus-regression/runs/handoffs/v21-final-f1f5-01/run.sh
```

Append `--optional-bidirectional` for the affected joint real-image case. The same
command resumes completed matching steps; interrupted/failed scientific work is
retained rather than silently restarted. Limits: two build jobs, sampled 8192 MiB
process-group memory cap,3600 seconds per real case, SM50 GPU build. Calibration
has its separate120-second budget. Current-source Release CPU/GPU/isolated wheel,
CLI/renderer/Pyable, history and affected Dixon image/ROI plus FT1025 gates remain
owner-run. Sampled watchdog limits may overshoot and are not allocator guarantees.

**Recommendation: withhold release** until installation/resources and useful
image-only/ROI-guided deformation are accepted. Safe fallback is not that evidence.
No merge/tag/publication/default able promotion was performed.

## F1 — one architecture and contract

Maintain one native resolver/capability registry, supported scope and explicit
required-input/backend errors. Generate frontend names/defaults/schema from it.
Prefer ITK5 and maintained optimizers. Retain the conservative composition layer:
ITK MultiMetric normalized gradients/first value and MultiGradient updates are not
drop-in weighted-sum line-search contracts ([decision](docs/architecture.md)).
No standalone legacy CLIs, numeric/reference weighting aliases, independent
public derivative weights or BMP compatibility. Preserve scientific meaning,
external ITK I/O, notices and prior results; no v2.0 changes.

## F2 — finite composable strategies

Ordered transform stages combine compatible resolution, sampling, objective,
initialization, optimizer, optional regularization, convergence, QC/recovery and
execution. Global defaults merge before explicit stage overrides; native preflight
owns contextual support. Two simultaneous prefiltered scales share one map,
fixed weights/support and a single prior; normal sequential pyramids remain default.
Start independent linear/B-spline forward/backward; joint/SVF/channel/balancing
combinations reject. No automatic promotion without quality/cost benefit.

Preserve anatomical ROI-first proposals/per-label proper rigid/global balanced fit/
ROI seed, explicit-map precedence and explained image fallback. Checked external
ITK map conversion/regrid requires direction, physical domain/tolerance and sampled
fit/topology checks; never infer inverses from arbitrary coefficient negation.
Preserve independent and joint bidirectional/symmetric/SVF modes, directional
optional IC/bending/tissue priors and atomic paired rollback. Label-map physical
association and point direction differ from pull-resampling convention.

Existing finite accepted-state rules may stop/advance/retry only at compatible
boundaries, with reset optimizer/support and shared budgets. Failed refinement
returns the best acceptable complete map/pair or fails clearly. Do not relax QC,
exclude bad evaluation sites or present safe linear fallback/caps as useful deformation.
True Lyapunov control and unbounded adaptation remain deferred.

## F3 — measured efficiency and truthful execution

Keep one CPU parameter derivative/native optimizer and supported resident CUDA/
hybrid components. Reuse only equivalent geometry/support/interpolation/state;
no speculative kernels or concurrency. CPU-only and limited GPUs work conservatively.
Automatic GPU preference requires acceptable matched CPU, both directional maps
where applicable and measured same-workload benefit. CUDA NGF stays experimental;
no universal MI/GPU rule. Report total work and resource scope, per-context GPU
caps/cooperative native budgets/sampled watchdog limits; no hard aggregate claim.

## F4 — simple shared workflows and clean artifacts

One isolated source-install route, automatic two-image/optional ROI command,
expert JSON/HTML/native preflight and Python/Pyable forwarding. Extend the same
single-pair calibrator with explicit dataset profiles/splits/groups/evaluation
labels, comparable per-case QC/failures/cost, finite quotas, cached compatible
initializers and once-only held-out assessment. No cohort agent runs.

Keep bounded opt-in native synchronous/async immutable history, joined I/O and
reserved final directional states; no new debug work while optimizing. Offline
PNG replay/parameter plots/optional animation use saved complete maps and cached
observations, explicit gaps and separate ROI/deformation panels. New generated
artifacts use workspace/. Preserve old unique results/frozen paths; no broad clean.
Current README/AGENTS/ROADMAP/CHANGELOG and six guides replace overlapping prose;
unique evidence/notices/citations remain. No default environment promotion.

## F5 — final owner decision

Prepare one new immutable pinned, resumable owner command from final changed
source/Pyable: current CPU/supported GPU build/suite, isolated wheel/CLI/renderer/
Pyable installation, schema/HTML/transform/history interoperability and missing
relevant useful-deformation/time/memory evidence. Reuse compatible cached results;
no failed/interrupted scientific job silently restarts. Keep optional bidirectional
real-image validation explicit. Cases restricted to affected Dixon C-5/C-6 and
Oxford FT1025/FT1054, not all cases by force. Never launch/monitor/poll owner jobs.

Previous R1–R5 handoff `69d2d69` / Pyable `067e8cd` and742 fingerprints stay at
`/data/PROJECTS/mplus-regression/runs/handoffs/v21-final-r1r5-01`; no completion is
assumed. The new candidate/command above supplies separate provenance. Acceptance requires useful supported
image-only and ROI-guided nonrigid output, not process success or rigid fallback.
Known older Dixon results returned safe earlier maps after rejected deformation;
that limitation remains. Withhold release until actual owner quality/install review.
No merge/tag/publication/default promotion without explicit approval.

Post-release only: exact regional rigidity, polyrigid/articulated methods, genuine
Lyapunov control, broader CUDA/SVF, new metric/optimizer families, distributed
single-registration solvers and ITK6 migration. Next scientific priority is
**v2.2 longitudinal interpolation and virtual patients**, with held-out time points
and uncertainty/temporal consistency. Keep segmentation/cartilage/radiomics external.
