# Mplus v2.1 development instructions

Read `readme.md`, `ROADMAP.md` and the canonical testing-workspace instructions
at `/data/PROJECTS/mplus-regression/AGENTS.md`. These owner requirements apply
across the Mplus, regression and Pyable workspaces. Preserve frozen v2.0 and
historical branches, results and patient inputs. Never merge, tag or publish
without owner approval.

## Recovery and milestone sequence

After interruption inspect Git, working files, fingerprints and saved results.
Preserve successful evidence; repeat a check only when relevant source changed
or evidence is missing. Persist new logs under `build-v21-validation`, not `/tmp`.
Finish MI/NMI and interface validation first. Then work sequentially through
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
