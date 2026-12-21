# CUDA MI/NMI gate 21.2

Development branch `v2.1-dev`; the accepted v2.0 feature set and CPU defaults
are preserved. The B-spline CUDA component is accepted after the owner's
configuration review; [its recovery and memory limitations](cuda_bspline.md#owner-review-of-gate-211-2026-12-21)
remain recorded. No optimizer tuning, patient registration or reference rerun.

## Configuration and interfaces

Use [the small example](../examples/config/cuda_mattes.json). Existing JSON,
CLI, Nanobind and Pyable entry points select `backend: "cpu"`, `"cuda"` or
`"auto"`; `gpu.device` selects the device and `gpu.memory_limit_mb` limits
owned buffers **per metric context**, excluding driver allocations. Combined
metrics currently own separate contexts/caches, so their simultaneous allocation
can exceed one context's cap. Reports sum their owned peaks and phase counters;
`evaluations` counts metric calls, not optimizer evaluations when metrics combine.
No separate Python implementation or new estimator is introduced.

```bash
build-v21-gpu/bin/mplus register FIXED.nii.gz MOVING.nii.gz \
  --config examples/config/cuda_mattes.json --transform result.tfm
```

The Python configuration passes through unchanged:

```python
import json
import mplus
config = json.load(open("examples/config/cuda_mattes.json"))
result = mplus.register(fixed, moving, config)
print(result.reports)  # actual device, mixed execution, memory and transfers
```

The existing Pyable call `moving.registerTo(fixed, backend="mplus", config=config,
return_result=True)` accepts the same native config;
see [the Pyable example](../examples/pyable/README.md). CPU-only builds remain
supported. Eligible legacy MI/NMI needs float 3D moving images, modern cubic
B-splines, linear interpolation, no moving mask and ITK's central-difference
image-gradient mode. Unsupported transforms/operations remain reported CPU
operations. ITK v4 MI, NGF, regularization, pyramids and SVF remain CPU here.
Explicit CUDA setup errors fail; `auto` restores the sampler seed and original
CPU allocation mode on setup failure. Reinitialize after changing fixed images,
sampling/masks, histogram settings or execution options. Moving-image MTime and
transform grid changes rebuild resident caches with the initialized ranges.

## Numerical implementation and limitations

The shared resident pipeline retains image voxels, B-spline support/transpose,
coefficients, mapped samples, PDFs and derivative forces throughout optimization.
CPU ITK supplies the same fixed samples and fixed bin indices once per level.
Fixed-bin adjacency lets each GPU histogram bin gather its samples deterministically;
no double atomics, dense parameter Jacobians or PDF-by-parameter derivative tensor.
GPU histogram normalization, marginal entropies, MI/NMI forces and physical
image gradients feed the existing sparse B-spline transpose. Only coefficients
upload and value/count plus requested sparse-accumulated parameter gradient download
per evaluation. No application allocation in that path. Histogram buffers scale
with bins², support with 64 times sample count, not bins² times parameter count.

This preserves ITK's joint-PDF mass normalization, accepted-sample derivative
normalization, padded cubic moving/zero-order fixed windows, epsilon handling,
range rejection, physical gradient stencil, derivative sign and NMI convention
(HF constant). It also preserves the existing **approximate** spatial derivative:
ITK uses samples half a voxel spacing apart along each world axis. This generally
is not the exact derivative of piecewise-linear interpolation. The approximation
is shared by CPU/GPU, not silently replaced with a different optimizer direction.
Finite differences of the same phantom quantify both exact-cell agreement and
this inherited discrepancy. Changing that scientific convention is deferred.

On-demand C++ `GetJointPDF()` exports the small normalized histogram; it never
runs during GPU optimization. Dense `GetJointPDFDerivatives()` export is explicitly
unsupported with CUDA and throws; use CPU when that diagnostic tensor is required.
Access through the nonvirtual ITK base getter bypasses this adapter's export.
Distinct registrations require distinct metric objects (ITK is non-reentrant).

A boundary regression was caught before timings: using inverse-direction divided
by spacing, or regrouping world-point subtraction, can change half-voxel inclusion
on oblique images. The adapter now constructs the same matrix inverse and offset
arithmetic as ITK. No registration parameters/defaults were altered.

The initial implementation reduces the small histogram entropy/force table in
one GPU thread. Histogram work scales with bins times sample count. This favors
bounded memory and deterministic Maxwell compatibility; scalability at large
bin/sample counts and shared caches across different metrics remain unvalidated.
CPU setup/support caches, optimizer, prefix prewarps and final resampling still
contribute runtime and RAM. No full GPU acceleration claim.

## Validation

ITK 5.4.8, CUDA 12.6, architecture 50, `--fmad=false`, Quadro M1200 4 GiB.
One existing 16³ known-flow phantom; no registration tuning. Targeted native tests
cover MI/NMI values, sparse derivatives, exact-cell finite differences (three
steps), inherited stencil discrepancy, oblique/anisotropic/nonzero-index geometry,
fixed masks, two threads, cache invalidation, histogram export, device/budget auto
fallback and per-call allocation/transfer sizes. Full registration uses the same
seed42, one thread, exact12mm grid, MI=NMI=1, sampling0.25, 64 bins, 40 iterations
and 80 evaluations for both backends. Up to three fresh-process repetitions;
CUDA cold initialization and allocation are included. Evaluated Jacobians concern
the common 24³ physical grid only, not global topology.

### Gate result: numerical/interface PASS; performance and memory FAIL

Three paired fresh-process measurements, with compilation stopped:

| Measurement | CPU | CUDA |
| --- | ---: | ---: |
| Median registration | 1.71623 s | 1.82693 s |
| Median registration + warp | 1.72255 s | 1.83685 s |
| Median whole process (imports/QC/export included) | 2.29474 s | 2.43626 s |
| Maximum process RAM | 105.13 MiB | 118.46 MiB |
| Sampled process VRAM (lower bound) | 0 | 32 MiB |
| Exact owned GPU peak | 0 | 3.448 MiB |
| Mean mapping error | 0.923061725 mm | 0.923061725 mm |

CUDA is **6.6% slower** for registration+warp (CPU/GPU ratio 0.938), and peak
RAM increases 12.7%. No acceleration or total-memory reduction is established
for this case. Both use 41 reported iterations / 56 evaluations and stop at the
40-iteration cap, not convergence. Final objectives differ by 5.04e-11; maximum
mapped-point discrepancy 3.61e-9 mm, warped intensity 5.96e-8. No CPU/GPU quality
regression is observed. Absolute recovery fails: identity error is 0.759830 mm.
These MI+NMI settings differ from the prior MSE and similarity+MI/NGF examples;
no matched historical CPU replay or tuning was performed.

Jacobian samples range 0.515769–2.026062 on the common 24³ off-lattice grid,
with no nonpositive/nonfinite values; this is not a global topology guarantee.

Component value difference is at most 1.11e-15 and derivative difference 3.10e-16.
Native combined MI=0.7/NMI=0.3 plus bending=0.05/rigidity=0.01 differs by 4.44e-16
in value and 1.12e-16 in gradient. Exact-cell finite-difference error is at most
8.41e-11 across three steps; standalone regularization error in the combined
check is at most 3.80e-16. General phantom directional finite differences differ
from the inherited stencil gradient by about 3.75e-4 (MI), 1.61e-4 (NMI) and
2.31e-4 (combined regularized objective). These discrepancies are shared with CPU.
**Derivative parity passes; general exact objective differentiation does not.**

GPU phase totals have median compute 1.614 s, upload 14.79 ms, download 21.54 ms
across 112 metric calls (two metrics × 56 optimizer evaluations). There are 46
setup allocations, none during evaluation; total uploads 4,645,400 bytes and
downloads 1,378,048 bytes. Compute, rather than transfer, dominates. The serial
entropy/force reduction and binwise sample rescan are likely candidates from
source inspection; no isolated kernel profile was collected. Additional GPU
reduction work needs its own bounded validation plan. Do not start NGF or claim
this performance gate passed. The three timing repetitions are exhausted.

New native GPU checks pass, plus three existing targeted regressions (disabled
metrics, sampling seed, legacy/v4). Current CPU-only build/auto check and recovered
CPU legacy/v4 pass. The changed Nanobind/Pyable test passes (one iteration,
affine-prefix composition), and CLI JSON plus one-iteration GPU execution pass.
No full suite, new histogram sanitizer run, larger workload or other GPU test.
A CUDA-enabled double-image template build defect in the existing float-only
label-distance preprocessing was corrected with a reported CPU path; no label
algorithm was changed. The interruption left empty/truncated build artifacts,
which were recorded and rebuilt. Existing successful B-spline evidence was preserved.

Immutable local results: `build-v21-validation/mi-nmi-20261221-recovered/`;
repair/build/interface logs: `build-v21-validation/mi-nmi-recovery/`.
[Structured synthetic evidence](validation/v21_mattes_cuda.json) includes all six
observations, exact configurations, native/source fingerprints and limitations.
The timing runner exits successfully for numerical parity only; that is not
an overall milestone PASS. Gate 21.2 remains **FAIL_PERFORMANCE_AND_MEMORY**.

Reproduction (future owner-run only; do not repeat the completed local runs):

```bash
PYTHONPATH=build-v21-gpu/python /path/to/python \
  examples/validation/cuda_mattes_benchmark.py \
  --output /absolute/new-results --repetitions 3
ctest --test-dir build-v21-gpu -R '^cuda_mattes_regression$' -V
```


## Portability status and subsequent milestones

Tested here: CUDA toolkit 12.6.85, driver 565.77, Quadro M1200 compute capability
5.0, ITK 5.4.8. These measurements establish no compatibility or performance
claim for other NVIDIA GPUs, toolkit versions, workstation or HPC systems.
Build architectures are configurable, for example
`-DCMAKE_CUDA_ARCHITECTURES="50;75;86"` if the selected toolkit supports every
requested architecture. Choose architectures for the deployment machines;
CUDA toolkits that remove old targets cannot build those targets. Device choice
uses `gpu.device`. CPU-only builds use `-DMPLUS_ENABLE_CUDA=OFF` and do not
require CUDA toolkit/runtime. The current runtime checks device properties,
allocation results and per-metric operation eligibility; expanded capability/
available-VRAM reporting and conservative shared resource policy are planned
in the portability/hybrid work, not claimed complete by this gate.

Named `hybrid`, optional per-metric diagnostics, expanded consistent-mode
validation and adaptive debug snapshots are subsequent roadmap work. The current
`cuda` mode can combine accelerated MI/NMI with CPU regularization, and reports
that mixed execution, but this is not a claim that all four named modes already
exist. Larger GPU measurements require a separate owner-run HPC handoff; no
patient or prolonged GPU run is authorized in this gate.

A bounded owner-run HPC launcher is supplied (not submitted here):

```bash
sbatch examples/validation/run_cuda_mattes_hpc.sh \
  /absolute/cuda-build /absolute/new-results /absolute/python
```

Load the site's supported compiler/CUDA/Python modules and configure partition,
account and device allocation before submission. Build for that GPU explicitly.
The launcher runs the same small phantom with three repeats on one allocated
GPU and saves native fingerprints/results/hardware. It does not establish support
on any untested system, and is not the larger workload performance validation;
larger workload scripts require a separate immutable owner handoff/acceptance plan
at the later portability/integration gate.


The existing raw derivative merge (mode 0) is an exact weighted-objective gradient
only when value and derivative weights match **and** component derivatives are
exact. The GPU benchmark uses matching weights. Independent `derivative` weights
and normalized/adaptive modes remain available; they produce explicitly modified
optimizer directions. Legacy MI/NMI spatial derivatives retain their approximation
even with matching weights. Runtime enforcement/optional per-metric diagnostics
belong to the later hybrid milestone. Reinitialize when changing transform grid
geometry for CPU/GPU comparisons, as required by ITK's cached support contract.

Exact auto-fallback sample reproducibility is verified with an explicit seed
(the normal shared-core configuration always supplies one). Direct unseeded ITK
sampling retains its existing nondeterministic behavior. Histogram export requires
a completed evaluation. No dense PDF-parameter export is implied by GPU parity.

## Owner acceptance and automatic-selection policy (2026-12-21)

The owner accepts numerical parity and interface validation and authorizes NGF
and subsequent milestones. The measured speed/RAM gate remains failed for the
M1200 / 16³ workload. Earlier instructions to stop at this limitation are superseded;
no MI/NMI optimization campaign or completed timing repetition is authorized.
Explicit `cuda` retains the implementation. `auto` uses CPU MI/NMI and reports
that speed/RAM benefit is unproven; a CUDA-capable device alone is insufficient.
This decision does not alter explicit CPU/CUDA objectives, seeds or weights.

Existing timing review: median upload14.79ms, compute1613.52ms, download21.54ms.
The events enclose aggregate kernels and copy phases; the final host stream wait
is included in wall time but lacks a separate timer. Histogram construction,
entropy/force reduction and sparse accumulation were not individually timed.
No attribution to synchronization, histogram or transpose is established by these
records. Compute dominates the measured phase budget; transfers alone cannot
explain the slowdown. Suspected serial work remains a hypothesis. No new timings
were run for this review. See [standalone larger-image owner benchmark](cuda_mattes_large_benchmark.md).
