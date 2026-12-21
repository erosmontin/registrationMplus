# Spatial B-spline regularization on CUDA

Unidirectional B-spline bending and finite-strain rigidity can execute on CUDA,
using the unchanged physical objective and fixed scalar/tissue weights. Regularization
remains disabled by default. Selecting `backend:"cuda"` requests the supported image
metrics and regularizer; `backend:"hybrid"` allows `metric.backends.regularization`
to select `"cuda"` alongside CPU image metrics. Hybrid regularization defaults CPU;
`auto` retains CPU until matching performance evidence is accepted. Explicit CUDA
allocation/setup errors fail; hybrid initialization failures report CPU fallback.

[Configuration](../examples/config/cuda_spatial.json) uses CPU MI and CUDA spatial
priors. Replace the label path; provide an initial similarity via the existing
`--initial-transform` when needed. Approximate initialization absorbs nonrigid
upstream scale. The shared JSON works in CLI, Nanobind and Pyable; no extra Python
algorithm or optimizer implementation. In-memory regularization labels/weights
retain independent fixed-space geometry. Bone labels in this example are1
acetabulum and2 femur. These are illustrative strengths, not tuned recommendations.

The device context retains the sample coordinates/strengths, sparse coefficient
adjacency, parameters, energy and physical derivative intermediates. Axis basis
functions and first/second derivatives are reconstructed in physical millimeters;
coefficient gradients use a deterministic sparse transpose without dense parameter
Jacobians or FP64 atomics. Mean energy still normalizes by all reference samples.
Bending and rigidity are distinct; a rigid rotation/translation has zero strain.
Neither penalty prevents folding. See [optional acceptance checks](deformation_quality.md).

After successful CUDA setup the duplicate CPU basis cache is released. Sampling,
label/weight interpolation and initial sparse adjacency preparation remain CPU.
Each regularizer owns its context and buffers; image metric and regularizer device
coefficient buffers are currently separate. Each evaluation uploads coefficients
and downloads a scalar and optional parameter derivative only. No device buffer
allocation during evaluation. Concurrent use of one regularizer is rejected;
independent instances use separate device contexts. Grid changes require reinitialization.

Native reports include `regularization_cuda` with actual device/capabilities,
owned peak, allocations, evaluations, bytes and scoped upload/compute/download
counters, independently of image-metric statistics. `regularizer_cached_bytes`
reports the CPU basis cache (zero after successful device setup), not total host
RSS or VRAM. Memory caps are per context, not a global registration cap; CUDA driver
and other contexts also consume VRAM. Preflight bounds owned memory and current
free VRAM; allocation failures remain explicit or reported fallback.

Current device storage is roughly528bytes/sample plus coefficient/reduction
buffers (about220MiB for437,400 samples, before driver and other metric contexts).
Host setup still stages a CPU basis cache, packed samples and sparse adjacency;
peak RAM must be measured, not inferred from the released cache. No full GPU,
modern-device compatibility, whole-domain topology or speedup claim follows from
this design. Actual hardware validation so far is Quadro M1200, CUDA12.6, sm50.
CPU-only builds retain the CPU implementation and reported hybrid fallback.

Targeted numerical evidence:1536 anisotropic/oblique/nonzero-origin samples with
scalar and two tissue strengths: value difference5.29e-19, additive gradient
max4.86e-16, directional finite differences≤5.66e-16 at h.001/.0001mm. Owned device
peak839,344bytes; released CPU basis capacity638,976bytes. Explicit tiny cap
failure, reported fallback, parameter-only transfers and no per-evaluation device
allocation pass. Numerical parity does not validate real-image deformation quality.

Bounded full-registration check, same16³ phantom and common evaluation cube:

```bash
PYTHONPATH="$PWD/build-v21-gpu/python" \
 /data/softwares/installations/miniconda/envs/able/bin/python \
 examples/validation/cuda_spatial_benchmark.py --out build-v21-validation/NEW_SPATIAL_BATCH --execute
```

One pair only, fixed settings,40iterations/80evaluations, per-worker30s cap,
structured plan/config fingerprints, resumability and logs. Without `--execute`
it only prints a plan. CPU image MSE is identical; CPU versus CUDA tissue priors
exercise hybrid combined optimization. Native owned VRAM and sampled process VRAM
are separate. CPU/GPU end-to-end mapping/warp agreement, recovery, Jacobians,
termination, registration/warp/process time and worker RSS are recorded. Large
patient/HPC experiments remain standalone owner-run, not local stress tests.

Symmetric B-spline and SVF regularization currently remain CPU; their invalid
real trajectories are not approved acceleration targets. No claim of accelerated
SVF integration/consistency is made. Existing seeded-distance CUDA kernels are
preserved; label-distance objective/derivative computation still has CPU work.

One paired registration on16³: CPU/hybrid registration+warp2.14502/2.00244s
(observed1.071×; not a repeated performance claim), process2.5960/2.4754s;
RSS81.80/119.86MiB (+46.5%), sampled process VRAM29MiB lower bound; owned device
299,056bytes. Mapping discrepancy8.08e-13mm, warped float images identical. Both
mapping mean.652273mm improves identity.759830mm; evaluated Jacobians.98702–1.06851,
zero sampled folds. Both hit iteration cap41reported/42evaluations; not convergence.
CUDA prior43evaluations includes one report-value evaluation. GPU scoped
upload/compute/download5.05/129.35/1.20ms. Overall RAM reduction remains unachieved.
Combined CPU MI/MSE+CUDA priors parity value0/gradient4.52e-17; directional FD parity0,
while inherited MI exact-FD discrepancy1.91e-4 remains. CPU-only native fallback and
CLI/Nanobind/Pyable checks pass (two Python tests1.95s); short test logs persisted.
Structured evidence: [validation/v21_cuda_spatial.json](validation/v21_cuda_spatial.json).
