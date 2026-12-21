# CUDA B-spline gate (v2.1 development)

**Gate status: FAIL / awaiting owner review.** Implementation and CPU/GPU
mathematical agreement pass, but the predeclared absolute registration-quality
condition fails on both backends. Process RAM also increases. These observations
are preserved without tuning, repeating registration or weakening acceptance.
MI/NMI acceleration has not started. Implementation commit: `71beb27`.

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

Build with ITK 5.4.8, C++17, CMake with FindCUDAToolkit support (3.17+) and CUDA 12.6
on this host. The Quadro M1200 requires architecture 50; CPU-only builds do not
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

`gpu.device` is a nonnegative CUDA ordinal, default 0. `memory_limit_mb` is an
application buffer budget (MiB), default 0 meaning no application cap. It covers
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
have 64 local support weights per sample. ITK computes the invariant support once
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
uses the same 16³ flow fixture and checks returned transformation/geometry and GPU
reports. CPU-only compilation/configuration is checked separately.

Performance uses the existing milestone 10 known invertible 16³ phantom, one thread,
seed 42 and the exact same MSE stage/budgets/grid for both backends. Three fresh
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
Numerical thresholds are fixed in the plan before execution. Detailed results:
[structured synthetic evidence](validation/v21_bspline_cuda.json). Raw logs,
per-run reports, configurations, transforms and comparison arrays remain under
the ignored `build-v21-validation/bspline-comparison-20261221/` directory.

### Observed results (2026-12-21)

| Measurement | CPU | CUDA |
| --- | ---: | ---: |
| Median registration, including setup (s) | 1.60756 | 0.11945 |
| Median registration + final CPU warp (s) | 1.61834 | 0.13009 |
| Median process launch through exit, including imports/QC (s) | 2.15280 | 0.66272 |
| Whole-process peak RAM (MiB) | 80.84 | 127.27 |
| Sampled process VRAM maximum (MiB; lower bound) | 0 | 34 |
| Exact context-owned device buffers (MiB) | 0 | 6.481 |
| Mean physical mapping error (mm) | 0.849597405 | 0.849597405 |
| 95th percentile mapping error (mm) | 1.945605679 | 1.945605679 |
| Evaluated Jacobian min / max | 0.707858 / 2.394199 | 0.707858 / 2.394199 |
| Nonpositive / nonfinite evaluated Jacobians | 0 / 0 | 0 / 0 |
| Reported iterations / evaluations | 41 / 44 | 41 / 44 |

The observed registration+warp ratio is 12.44×, while the whole-process ratio is
3.25×. These are three-run observations on this small MSE fixture, not patient or
MI/NGF performance claims. GPU registration ranges 0.11868–0.17481 s, including the
first slower process. RAM increases 57.4%; this gate does **not** achieve overall
memory reduction. Both backends use the same CUDA-capable extension with explicit
CPU/GPU selection. Compilation was stopped during measurement; workstation-wide
load was not isolated/continuously recorded and the GPU also serves the GUI.

Every repeat gives the same CPU/GPU point discrepancy: maximum 3.18418e-10 mm and
warped-value discrepancy 1.81899e-12. The component test gives maximum transform
discrepancy 0 mm, interpolation 3.60822e-16, MSE value 3.25261e-18 and derivative
1.37558e-18. Directional finite-difference errors at steps 1e-3/1e-4/1e-5 are
6.68233e-17/1.0155e-15/2.18864e-14.

**Absolute quality failed:** identity mean error is 0.759829894 mm, so both optimized
maps are worse by 0.089767511 mm (about 11.8%). The declared condition required both
to improve identity; `summary.json` retains `numerical_gate_pass:false` and the
runner exited 1. CPU/GPU agreement itself passes. No accelerator-specific mapping
regression was observed; reproducing CPU output does not certify its registration
quality. This unregularized intensity-only fixture is not the audit's MI/NGF
configuration or the previously regularized milestone 10 experiment. No settings
were changed after seeing the failure.

Both optimizers hit the 40-iteration budget (ITK reports 41 and 44 evaluations, with
“Too many iterations” / “Failed user requeset”), not convergence. Final MSE values
are 4.108824128745e-5 / 4.108824128703e-5. The quality failure is shared by the CPU
reference; positive evaluated Jacobians alone do not establish registration
accuracy. Keep the gate unaccepted pending owner review of this evidence.

The CUDA context makes 16 allocations during setup and none for application
buffers during 44 evaluations. Total uploads 6,983,688 bytes include setup;
coefficients cost 12,288 bytes per evaluation. Total downloads 541,376 bytes equal
44 times the 12,288-byte gradient plus 16-byte value/count. Median accumulated GPU
event times are 1.703 ms upload, 23.165 ms compute and 1.112 ms download. Roughly 93 ms
of the median registration lies outside these GPU phase sums: setup, context
startup, cache construction and host work were not separately resolved. This
does not justify moving the optimizer to GPU. Remaining non-MSE operations and
the final warp stay CPU.

Targeted final checks: CPU CTest 2/2 (13.22 s), GPU CTest 4/4 (13.72 s), JSON/Nanobind/
Pyable 2/2 (1.710 s), installed C++ consumer and memory checker pass. The Pyable test
checks an actual affine-prefix/residual-B-spline composition. The memory check
uses `--report-api-errors=no` because the unit deliberately invokes an invalid
device; memory access checking remains enabled, with 0 errors. The initial API
probe's two expected reports are retained separately. A real same-process
fallback error-state bug was caught by a new failing regression and fixed by
consuming the reported runtime error before throwing; later valid GPU work now
passes. The full suite was not rerun, as requested.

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

## Owner review of gate 21.1 (2026-12-21)

The owner separated CUDA acceptance from absolute recovery and authorized MI/NMI.
The implementation is **accepted**: CPU/GPU numerical parity and computational
acceleration passed; absolute recovery failed for this configuration, and memory
efficiency still requires improvement. The original failed run and thresholds
remain unchanged.

The audit baseline used similarity followed by B-spline, MI=1 and NGF=0.5;
it obtained mean mapping error 0.473761 mm. Gate 21.1 used a single forward
B-spline stage with MSE=1, no similarity initialization and no regularization;
both backends obtained 0.849597 mm versus identity 0.759830 mm. The earlier
milestone-10 flow example also differs: bidirectional registration with bending
0.05 and rigidity 0.01. These are different optimization problems. The exact
12 mm knot spacing, border 1, mesh 5³ and 1536 parameters match in the actual
registrations. The audit's historical 648-parameter microbenchmark discrepancy
was confined to its benchmark tool, corrected before gate 21.1; it did not alter
registration geometry.

Source review against preserved v2.0 confirms that the CPU linear-MSE numerical
body is unchanged; new dispatch selects it when GPU execution is disabled.
Together with targeted CPU numerical tests and matched CPU/GPU results, this
identifies no new CPU regression. No matched frozen-v2 registration was rerun,
so this is a configuration/source/evidence review, not a new bitwise v2 replay.
The difference is consistent with initialization, metric and regularization
changes; these results cannot isolate their individual effects. No tuning or
additional registration was performed for this review. Both gate-21.1 runs
reached the iteration cap, which remains a recovery limitation, not convergence.
