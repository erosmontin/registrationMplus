# Validation, limitations and release decision

**Release approval remains withheld pending the final owner gate.** A successful
process, low objective, safe rollback or positive sampled Jacobians does not prove
useful deformable recovery. Guidance ROIs are not independent accuracy labels;
sampled topology is not a continuous injectivity guarantee.

## Evidence to reuse

Structured [validation records](validation/) retain scientific results, numerical
values, source revisions and fingerprints. Public path/case aliases replace private
operational details; exact originals remain in private owner storage. Hashes refer
to the original artifacts, not reconstructed files at placeholder paths. These
public records are evidence summaries, not runnable or resumable manifests.

| Evidence | Scope |
| --- | --- |
| [Metric/optimizer](validation/v21_metric_optimizer.json) | Nonzero derivatives, composition, dispatch and selected mixed CPU/CUDA parity; inherited derivative approximations and recovery limits remain |
| [ROI quality](validation/v21_roi_quality.json), [anatomical safeguards](validation/v21_anatomical_safeguards.json) | Native acceptance and exact atomic restore in tested cases; no clinical threshold validation |
| [Sparse labels](validation/v21_sparse_labels.json), [shared support](validation/v21_shared_support.json) | Tiny-workload gains at equivalent mappings; no universal speed or memory claim |
| [CUDA MSE](validation/v21_bspline_cuda.json), [MI](validation/v21_mattes_cuda.json), [NGF](validation/v21_ngf_cuda.json), [spatial priors](validation/v21_cuda_spatial.json) | Selected component parity and workload-specific resources; MI was slower on tested older hardware, host RAM often higher, NGF real-image trajectory failures remain |
| [Computational review](validation/v21_compute_history_owner_review.json) | One frozen-sampling recovery improvement; tested hybrid matched CPU but was slower and used more RAM; stopping never triggered |
| [Anatomical real-image review](validation/v21_dixon_anatomical_owner_review.json) | Returned earlier checkpoints after rejected refinements; zero folding described fallback maps, not accepted useful deformation |
| [CPU corrections](validation/v21_cpu02_corrections.json) | Reused 53 passing CTest entries plus affected CPU expectations and saved-history replay; not a full current-source suite |
| [Known-flow review](validation/v21_cpu02_phantom_review.json) | Image-only recovery improved with an accepted B-spline checkpoint; the ROI map was recovered after report serialization failed, so its acceptance/stop evidence remains unavailable |
| [Final framework evidence](validation/v21_final_f1f5.json) | Scoped interfaces, transforms, configuration, history and planning checks; not current-source installed-package or patient acceptance |
| [Optional external initialization](polaffini.md) | Tiny physical-map/composition/resampling interoperability; the existing two-label real pair cannot support pinned upstream polyrigid triangulation |

Historical complete CPU/GPU/wheel results certify their recorded source only.
Later successful results must not be repeated when source/configuration and inputs
remain compatible. Changed packages, binaries or scientific configurations require
explicitly identified affected evidence. Never infer that a prepared batch was run.

## Remaining release gates

| Gate | Required owner evidence |
| --- | --- |
| CPU | Matched final Release source/build, affected native and CLI/Python checks; reuse unchanged successes and correction receipts, accounting for later optional Python packaging and progress changes |
| GPU/hybrid | Current-source supported placements on available hardware, actual execution, numerical/map parity, acceptable QC and complete time/RAM/owned-VRAM reporting; CPU-only execution cannot certify CUDA |
| Packaging | Isolated wheel build/install/import, native executables and renderer payload, JSON/transform/history interoperability and matching Pyable; optional external package absent in the ordinary install |
| Real images | Only the designated existing Dixon pair and two designated Oxford cases; useful accepted nonrigid output, correct directions/composition, anatomical/deformation QC, failure/fallback/cap accounting and owner image review |
| Distribution | License/notice review, public documentation/data provenance and explicit owner release approval; no automatic merge, tag, publication or default-environment promotion |

Expensive validation remains owner-executed using private immutable, fingerprinted,
resumable bundles. Reuse compatible completed steps, retain failed/interrupted
scientific work and prepare affected continuations rather than changing manifests.
Do not rerun successful registrations to refresh timestamps or test packaging.
The optional Polaffini incompatibility does not add a required release gate.

## CPU-only validation on a separate Linux server

The previous CPU build had 53/56 CTest successes. Two tests incorrectly demanded
CUDA from a CPU build; their expectations now verify explicit unsupported-placement
rejection and reserve device execution for CUDA builds. The async completeness
fixture also saturated a 16-frame queue and lost six essential checkpoints.

The corrected fixture uses 64 bounded frames. The owner affected continuation
passed all seven steps. Saved-history replay lost zero checkpoints with ample
capacity and deliberately lost 20 with a constrained four-frame queue, explicitly
reporting incompleteness. Both final maps matched the saved reference within
1e-12 mm. Production queue/drop/final-flush policy was preserved. This was not a
complete rerun of the original history test or acceptance of a newer installed
package. The independent CPU continuation and later live-progress implementation
must be assessed against their own exact source/artifact receipts.

For portable preparation, supply your own Python executable, ITK CMake package,
Pyable checkout, input manifest and output directory explicitly. See
[server preparation](../examples/validation/prepare_server_cpu.py) and
[final preparation](../run_final_validation.py). Public case keys are descriptive
aliases; frozen historical bundles retain their original private manifests.

## Supported scope and known limits

- CPU and selected CUDA/hybrid paths are implemented; full GPU coverage is not
  claimed. CUDA NGF remains experimental and outside automatic selection. Auto
  placement needs an acceptable matched CPU map, parity and measured benefit.
- MI/NMI/NGF and optional legacy NC/label derivative approximations remain explicit;
  GD finite differences are expensive. Scalar/gradient weight consistency is not
  evidence of exact derivatives or successful recovery.
- Independent forward/backward and joint B-spline/SVF are retained, with optional
  directional inverse consistency. Joint/SVF accepted-step stopping, joint ROI
  surfaces, repeated SVF and linear-after-deformation configurations reject.
- Simultaneous two-scale objectives are optional independent linear/B-spline
  weighted sums. Unsupported joint/SVF/channel/balancing combinations reject.
- ROI-derived surface/global/spline initialization is scoped independent forward
  CPU guidance, not exact local rigidity. Useful real-image nonrigid acceptance
  remains unresolved; a safe simpler map is reported separately.
- History is optional and bounded; saturation can lose checkpoints with explicit
  incomplete reporting while preserving the final map. Cooperative/sampled resource
  caps and per-context GPU limits are not hard aggregate allocator guarantees.
- General runtime CUDA-failure recovery and channel-aware retry alternatives are
  not claimed. Windows/native Docker packaging and POSIX/WSL process-control scope
  require appropriate owner validation. Dataset calibration has protocol checks,
  not broad held-out scientific generalization.
- Experimental motion-energy/recurrence signals remain opt-in. They do not prove
  Lyapunov stability, strange attractors or safe automatic DOF switching.

## Historical records and cleanup

The [documentation history index](validation/documentation_history.json) retains
original Git revision/hash/citation references. Original private records and retired
dataset-specific preparers are preserved outside the public tracked tree, alongside
unchanged frozen jobs. Quantitative evidence, licenses and citations remain.
Current-tree sanitization does **not** erase history. Historical private paths/case
labels and tracked medical-image artifacts require provenance/distribution review;
no data deletion or Git history rewrite was performed.

The next scientific work is longitudinal registration/virtual patients. New in-core
polyrigid/articulated solvers, true Lyapunov control, unbounded adaptation, further
optimizer/metric families and broad CUDA/ITK6 expansion remain post-release.
