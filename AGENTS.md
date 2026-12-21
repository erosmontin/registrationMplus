# Mplus v2.1 development instructions

## Current owner priorities — v2.1 release candidate

Implement sequentially: (1) ROI-aware tissue-specific overlap/surface/shape/volume/
strain/Jacobian quality control and explicit rollback to last acceptable checkpoint;
(2) confirmed symmetric/SVF correctness/resource fixes with topology guards intact;
(3) historical debug images with accepted-iteration/anatomical-motion/level adaptive
snapshots and animation; (4) bounded hardware-aware low-resolution screening and
progressive calibration, rejecting unacceptable anatomy and exporting reusable
JSON/provenance; (5) integration/release candidate. Full GPU coverage is NOT a
v2.1 release requirement. Preserve validated CUDA work; unresolved paths remain
explicitly experimental and excluded from automatic preference. No unrestricted
search, completed-run repetitions or patient/Oxford runs by agent. Short tests only;
longer validation is immutable/resumable owner-run, never polled. Keep simple shared
C++/JSON/CLI/Nanobind/Pyable paths. Preserve v2.0; no merge/tag/publish without approval.
Owner NGF/spatial results reviewed: CUDA priors accepted for numerical implementation;
NGF trajectory still FAIL1.3876mm, experimental/auto CPU. Anatomy and RAM limitations
remain. Continue authorized RC priorities; do not repeat completed experiments.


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
Proceed sequentially through
NGF, hybrid execution, spatial regularization, SVF/inverse consistency, adaptive
debug visualization, and final integration. Commit each milestone, update the
roadmap and disclose failed/deferred validation. No optimizer tuning campaigns.
Reserve LNCC, MIND and new multimodal registration features for v2.2.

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
