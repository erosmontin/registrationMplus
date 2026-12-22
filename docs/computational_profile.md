# Measured computational work after offline visualization

One existing 16³ analytic invertible-flow phantom, seed 42, one CPU thread,
1536 cubic B-spline parameters, fixed samples and a capped MI/MSE/NGF/label objective
were used. There was one baseline execution and one execution after the sparse-label
change. No patient, Oxford, Dixon or completed RC-O tests were repeated.

```sh
cmake --build build-v21-cpu-gate --target mplus_phase_profile -j1
OMP_NUM_THREADS=1 ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS=1 build-v21-cpu-gate/bin/mplus_phase_profile
```

The profiler reports component setup and joint evaluation separately, plus complete
native work, registration, final warp, sampled quality, termination and peak RSS.
Component joint times include transformation/interpolation/derivative work together;
those internal phases are not separately instrumented. CPU transfers are zero.
Native work includes fixture generation and post-registration evaluation, but excludes
executable startup and JSON stdout flushing. This is a short workload diagnosis,
not a representative patient benchmark or convergence claim.

## First measured bottleneck: label Jacobians

Baseline joint times: label 152.5 ms, MSE 17.4 ms, MI 2.32 ms and NGF 0.993 ms.
The label derivative allocated and filled a dense dimensions × parameters Jacobian
at each retained sample. The new traversal uses native cubic local support and the
existing sparse-transform interface (including dense SVF integration parameters).
General transforms retain the dense fallback. Physical image losses reuse the cubic
support primitive. Sampling, normalization, masks, boundary conditions, value/gradient
weights, physical geometry and inherited label-gradient mode remain unchanged.

| Measurement | Before | Sparse labels |
|---|---:|---:|
| Label joint evaluation | 152.5 ms | 31.2 ms |
| Capped registration | 0.713 s | 0.254 s |
| Complete native profile | 0.987 s | 0.413 s |
| Peak process RSS | 29,276 KiB | 29,276 KiB |
| Mapping RMS | 0.710043 mm | 0.710043 mm |
| Minimum sampled Jacobian | 0.983348 | 0.983348 |
| Sampled folding | 0 | 0 |
| Evaluations | 4 | 4 |

Label value/gradient and all 27 final mapping probes agree exactly in this comparison.
Termination is the same deliberately small evaluation cap, **not convergence**.
The single-workload speedups are 4.89× for the label call and 2.80× for registration.
Peak RSS did not improve measurably. Removing transient dense Jacobians reduces
allocation/zero-fill traffic, not the required full optimizer gradient or stored
images/SVF adjoint tape. No GPU acceleration or VRAM reduction is claimed here.

Short nonzero tests compare sparse and retained dense traversals for rotated,
anisotropic B-spline and dense-flow geometry (including an upstream rotation):
values and all parameter derivatives agree exactly. Directional FD errors are
9.09e-16 and 5.12e-15 with the explicit consistent spatial derivative mode; the shared
Huber support test gives 2.20e-11. This does not make inherited approximate MI/NMI,
legacy label/NC, GD or NGF derivatives exact.

The existing sampler/metric objectives differ; transformed/interpolated data must
not be shared indiscriminately across MI, MSE and dynamic NGF. Subsequent work reuses
only equivalent calculations and invalidates state at trial/level/rollback changes.
Further speed, adaptive sampling/stopping and real-image resource acceptance remain
separate tasks. Larger validation belongs to owner-run scripts, not local sweeps.

## Shared point evaluation, without persistent evaluation caches

The third and final local timing execution reused the native mapped point's cubic
support for that sample's label derivative. Previously those weights/indices were
computed again immediately for the same point and transformation. The temporary
support object lives only inside one sample evaluation, so trial steps, rollback,
parameter changes, separate calls and multiresolution transitions cannot reuse stale
state. No dense sample-by-parameter arrays or persistent per-sample support cache is
introduced. General and sparse dense-flow transforms retain their existing paths.

Label evaluation then fell from 31.2 to 17.4 ms, capped registration from 0.254 to
0.170 s, and complete native work to 0.309 s (baseline 0.987 s). Values, all label
gradients and mapping probes still match baseline exactly; quality, evaluations and
termination also match. Peak RSS was 29,404 KiB versus 29,276 KiB: no measured RAM
reduction is claimed. Across the two changes the one-workload registration ratio is
4.20×. All three permitted short timing executions are now used. Further performance
validation belongs to an owner-run handoff, not another local timing campaign.
