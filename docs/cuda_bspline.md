# CUDA B-spline gate (v2.1 development)

This gate adds resident B-spline evaluation, linear interpolation and sparse
derivative accumulation, connected to the **existing MSE objective**. It does not
accelerate MI/NMI, NGF, label metric evaluation, regularization, inverse consistency,
SVF, pyramids or final output resampling. The optimizer remains ITK on the CPU.
The validated seeded label-distance kernels also use the shared execution context;
their contour seeds, numerical definition and original entry point are retained.
No Oxford or Dixon registration was run.

The v2.0 branch/builds remain unchanged. This development branch identifies itself
as `2.1.0.dev0`, not a published release. See [roadmap](../ROADMAP.md).

## Use

Build with ITK5.4.8, C++17, CMake with FindCUDAToolkit support (3.17+) and CUDA12.6
on this host. The Quadro M1200 requires architecture50; CPU-only builds do not
require a toolkit, device, CUDA headers or driver.

```bash
cmake -S src -B build-v21-gpu -DITK_DIR=/path/to/ITK-5.4.8-build \
  -DCMAKE_BUILD_TYPE=Release -DMPLUS_ENABLE_CUDA=ON \
  -DCMAKE_CUDA_COMPILER=/usr/local/cuda/bin/nvcc -DCMAKE_CUDA_ARCHITECTURES=50 \
  -DMPLUS_BUILD_PYTHON=ON -DPython_EXECUTABLE=/path/to/python
cmake --build build-v21-gpu -j2
build-v21-gpu/bin/mplus register fixed.nii.gz moving.nii.gz \
  --config examples/config/cuda_bspline.json -o registered.nii.gz
```

[Example configuration](../examples/config/cuda_bspline.json) is an explicit MSE
validation configuration, not a new registration default. Existing configurations
without a backend retain CPU execution and their original metrics/settings.

```python
import mplus
config = {"backend": "cuda", "gpu": {"device": 0, "memory_limit_mb": 256},
          "stages": [{"transform": "bspline", "metric": {
              "mi": {"weight": 0}, "mse": {"weight": 1}}}]}
result = mplus.register(fixed, moving, config)
print(result.reports[0]["execution"], result.reports[0]["cuda"])
# Existing Pyable interface; native backend selection is inside config:
registered, transform, result = moving_image.registerTo(
    fixed_image, backend="mplus", config=config, return_result=True)
```

* `cpu`: unchanged CPU numerical path, no CUDA context creation.
* `cuda`: accelerate eligible operations. Unsupported operations still run on CPU
  with explicit execution descriptions, preserving the existing partial-backend
  contract. An eligible MSE operation with an unusable device or insufficient
  device budget fails rather than silently switching to CPU. Legacy distance-map
  failure retains its explicit warning/CPU fallback, also reflected in the report.
* `auto`: try CUDA for eligible MSE; unavailable initialization/allocation falls
  back to CPU once per initialization and records the reason. CPU-only builds
  accept auto and execute on CPU. Execution-time CUDA failures are errors, not
  hidden retries. Other metrics currently remain CPU; auto does not newly select
  GPU label preprocessing. Explicit cuda SVF remains unsupported.

`gpu.device` is a nonnegative CUDA ordinal, default0. `memory_limit_mb` is an
application buffer budget (MiB), default0 meaning no application cap. It covers
all allocations owned by each context, including support/transpose scratch and
retained capacity. It does not cap CUDA context/driver/library memory, CPU memory,
other processes or the sum of multiple concurrent metric contexts. Budget errors
clean up partial allocations. Separate forward/backward/level contexts have
separate budgets. Statistics in `report["cuda"]` cover the MSE context; label
preprocessing execution/device is identified separately in `execution`.

CLI reports and native/Nanobind level reports identify actual execution/device,
owned buffer peak, allocations, bytes uploaded/downloaded and GPU event times for
upload/compute/download. GPU event times omit some host staging/driver overhead;
end-to-end wall time is the performance measurement. Pyable preserves these native
reports and its existing tuple contract. A requested backend is not a claim that
every stage ran on GPU.

## Numerical implementation

For the unchanged objective `E = sum_valid (M(B(x))-F(x))² / N`, cubic B-splines
have64 local support weights per sample. ITK computes the invariant support once
per metric initialization, including exact/legacy grid geometry and outside-support
identity behavior. Device arrays use a structure of arrays for this cache, and a
coefficient-to-sample sparse transpose for deterministic gradient reduction.
No sample-by-parameter dense Jacobian is formed or transferred.

The mapped point is `B(x)=x+sum_k w_k(x)c_k`. Moving continuous indices use
`diag(1/spacing) * inverse(direction) * (B(x)-origin)`, including nonzero region
starts. Coefficients/displacements remain world xyz millimeters. Linear intensity
interpolation preserves ITK's half-voxel bounds and clamped boundary values.
Its derivative is the derivative of that discrete interpolation; at voxel knots
the CPU reference's central directional one-sided convention is preserved.
Sparse accumulation applies the interpolation chain rule and normalization by
the same valid sample count. Independent value/derivative weights and existing
MSE intensity normalization remain handled by the unchanged composite metric.

Moving voxels, fixed sample values/positions, support, sparse transpose and all
intermediates stay on device throughout optimization. Each evaluation transfers
only coefficients up and the objective/count plus requested parameter gradient
down. There are no application buffer allocations during evaluation; CUDA driver/context allocations are outside this counter. Eight-corner
interpolation data is reused for value/derivative within the evaluation; it is
recomputed when mapped positions change. Moving-image modification, coefficient
grid/transform changes, explicit reinitialization or execution-option changes
invalidate caches. Fixed images/masks/sampling follow ITK's Initialize contract.

Every context owns a nondefault stream, device scope, buffers, timing events and
error handling. Independent contexts can execute concurrently. Concurrent use of
one low-level context is rejected. ITK metric objects themselves retain ITK's
non-reentrant contract; concurrent registrations must use distinct metric objects.
The previous CUDA device is restored. Deterministic reductions avoid FP64 atomics,
which Maxwell does not support natively. Geometry/coefficients/reductions use
double, images use float; fast math is disabled. No new registration estimator,
scientific default or CPU optimizer is introduced.

Existing linear-prefix prewarping and final transform composition stay in the
shared core on CPU. The GPU sees the same prewarped moving level as CPU MSE.
Existing spatial bending/rigidity remains CPU and contributes its original
gradient. Symmetric/advanced combinations are not certified by this gate; their
execution reports retain CPU regularization/consistency descriptions.

## Validation and performance

Targeted native tests compare values/derivatives, physical transform evaluation,
interpolation, central finite differences, knots, half-voxel boundaries, masks,
anisotropy, oblique direction, cropped regions, two threads, cache invalidation,
budget failure and independent concurrent contexts. Existing seeded distance and
transform-derivative tests remain numerical references. The targeted Pyable test
uses the same16³ flow fixture and checks returned transformation/geometry and GPU
reports. CPU-only compilation/configuration is checked separately.

Performance uses the existing milestone10 known invertible16³ phantom, one thread,
seed42 and the exact same MSE stage/budgets/grid for both backends. Three fresh
processes per backend; registration includes setup and CUDA initialization,
optimization and context destruction. Final CPU warp is measured separately;
process lifetime includes imports and QC. RAM is whole-process high-water RSS.
Process VRAM is sampled via nvidia-smi and is a lower bound on the high-water mark;
the context's owned-buffer peak is exact. GUI activity shares the M1200.

```bash
PYTHONPATH=build-v21-gpu/python OMP_NUM_THREADS=1 \
  ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS=1 /path/to/python \
  examples/validation/cuda_bspline_benchmark.py \
  --output build-v21-validation/UNIQUE-comparison --repetitions 3
```

Run with GPU device access (outside this host's restrictive sandbox). The script
refuses an existing directory, records hashes/settings, compares saved physical
points/warps and preserves failed evidence. No tuning or additional timing matrix.
Numerical thresholds are fixed in the plan before execution. Detailed results
will be recorded in `docs/validation/v21_bspline_cuda.json` at the completed gate.

## Remaining limits

This path currently requires modern cubic `itk::BSplineTransform<double,3,3>`, a
float3 moving image, linear interpolation and no moving spatial mask. Fixed masks
are supported by ITK's invariant samples. Other transform/interpolator/types use
the reported CPU path. Large support caches are bounded by the configured device
budget; tiling is deferred. Setup retains temporary CPU caches, and CUDA runtime
overhead can increase process RAM. This gate does not promise lower RAM/VRAM or
faster cold registration for tiny images. Kernel acceleration alone does not
establish full-pipeline speedup or patient quality.

No full GPU acceleration, globally preserved topology or patient validation is
claimed. Positive evaluated Jacobians apply only to the stated grid. The next
gate is MI/NMI acceleration; no histogram implementation starts here.
