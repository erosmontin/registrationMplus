# v2.1 continuation: offline history and measured efficiency

The completed RC-O implementation and numerical evidence were retained. No metric
audit, optimizer catalogue, balancing redevelopment, patient registration or completed
owner experiment was repeated. Frozen v2.0 is unchanged. Optional transformation
selection/polyrigid experiments remain deferred outside required release gates.

## Completed components

- Native lightweight replayable history, original-input provenance and separately
  installed `mplus-debug`; no debug-only resampling, dense field export, image
  compression or rendering inside optimizer callbacks. Native multistage, repeated
  stages, directional/SVF replay, rollback, budgets and trajectory invariance pass.
- Sparse label parameter derivatives plus evaluation-local reuse of native cubic
  mapping support; exact retained dense-reference parity and targeted directional
  checks. General transforms keep their fallback. No new GPU kernel is claimed.
- Optional fixed per-resolution anatomical/residual histogram sampling, bounded
  auxiliary estimates and explicit changed-objective status. Native fixed-index
  parity passes; inherited MI approximation remains visible.
- Bounded accepted-step physical progress/reversal monitoring and optional native
  motion stopping. Report-only trajectory invariance and multilevel native budget
  restoration pass. Existing quality acceptance/rollback remains authoritative.
- Explicit bounded calibration probes for these experimental policies, preserving
  existing candidate/time/memory caps and hard quality rejection before ranking.

## Existing small-workload measurements

Exactly three timing executions were saved; no further local timing is required.

| Component | Baseline | Sparse | Shared point support |
|---|---:|---:|---:|
| Label joint evaluation, s | 0.15251 | 0.03119 | 0.01738 |
| Capped registration, s | 0.71277 | 0.25445 | 0.16984 |
| Complete native workload, s | 0.98680 | 0.41252 | 0.30877 |
| Peak RSS, KiB | 29276 | 29276 | 29404 |

Metric values, all label derivative entries, mapping probes, Jacobians and evaluation
counts are identical for these equivalent optimizations. Known-warp mapping RMS is
0.71004 mm, minimum sampled Jacobian 0.98335, folding zero. The optimizer hit its cap;
this is not convergence or an absolute recovery acceptance. RAM reduction was not
measured. These are CPU-only, single tiny-workload results, not patient/GPU speedups.
See the three structured validation records under `docs/validation/`.

Offline history added 47.5 ms wall time and 213074 artifact bytes in its separate tiny
native fixture. Thirty BMPs rendered in 0.277 s. Enabled recorder cost is not claimed
negligible for dense maps or large inputs. Timing excludes input hashing from repeated
frames and distinguishes active capture from manifest flushing; wall delta is total.

## Scoped integration corrections

The affected interface rebuild found and corrected CLI provenance capture through a
const local configuration. New hybrid profile preparation exposed stage validation
running before root backend inheritance: stage mathematics is checked immediately,
while full placement validation occurs after inheritance. Explicit CPU configurations
with component placement still reject. This did not reopen metric numerical audits.

Resource review removed an unused legacy sample-vector reserve before anatomical
budget checks and rejects zero/fractional/negative byte budgets consistently. History
review also found that native RSGD's cached value precedes its completed step. The
historical report value is preserved with an explicit state-match flag; history stores
null for unproven matching objectives, including a rejected final VNL trial. These
changes add no objective evaluations or optimizer modifications.

## Remaining release gates and limitations

The two frozen owner protocols already exist with valid immutable hashes:
`v21-corrective-rc-02` and `v21-metric-optimizer-01`. They remain independent owner work;
no status polling was performed. The new affected-only computational protocol is
separate. New sampling/stopping quality, common-grid recovery and GPU integration
need owner evidence before promotion. No automatic preference is granted.

CUDA coverage remains partial. NGF trajectory parity and unvalidated accelerated
paths remain experimental. No global topology preservation is claimed for B-spline
or discrete SVF integration. SVF guards stay enabled. Dense SVF/consistency memory,
explicit NMI PDF derivatives, slow GD parameter differences and approximate inherited
histogram/legacy derivatives remain documented limitations. Patient-level advanced
feature validation is deferred. Passing local derivative parity is not exactness.

LBFGS/CG and joint/SVF paths expose no accepted physical-motion monitor here;
boundary-only support is reported, and unsupported early stopping rejects. A small
physical-motion heuristic cannot replace tissue rigidity, surface/volume/strain
criteria or full-domain folding checks. Fixed anatomical sampling is biased and may
be unsuitable for unmatched intensities. Its budget is auxiliary, not total RAM.

The Python-only wheel does not bundle `mplus-debug`; install the native visualization
component separately. Final full build/package review and owner gates precede release.
Nothing has been merged, tagged or published.


The scoped implementation is locally committed, and the six-job
`v21-compute-history-01` handoff is prepared and hash-verified without execution.
Run its `run.sh` independently when ready; see
[owner commands and pinned provenance](computational_owner_validation.md).
Both earlier frozen protocols remain unchanged. Current-source full packaging/suites
and changed-policy recovery remain pending; optional transformation experiments are
deferred. This is the owner review boundary, not release approval.
