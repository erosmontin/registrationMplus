# v2.1 CUDA development

The owner authorized a performance release on 2026-12-20. Scientific features,
objectives, optimizer defaults and public interfaces remain unchanged. Development
is on `v2.1-dev`, based on v2 candidate `58a998b`. `v2-integration`, historical
`1.3`, `v2-dev` (`d4c0be3`) and outstanding immutable owner batches are preserved.
No merge, release tag or publication has occurred. The owner's acceptance of
milestones 00–10 does not retroactively supply missing release benchmark evidence.
See [v2 readiness](release_readiness.md) for that separate recorded gate.

## Audit gate

This first sub-gate audits existing code, establishes a bounded CPU baseline and
specifies infrastructure. It implements no new accelerated registration component.
The full regression suite is retained for component milestone gates; it was not
repeated for this documentation/profiling change. No patient registration ran.

### Current code and reuse decisions

| Component | v2 baseline / old development code | Decision |
| --- | --- | --- |
| Label distance preprocessing | v2 seeded separable EDT, CPU Maurer contour seeds, FP64 envelope intersections | Retain validated definition; integrate with shared buffers later. It currently allocates five buffers, copies seeds/results each call and uses the default stream. |
| `v2-dev/DistanceTransform.cu` | Full signed EDT; different boundary seeds; FP32 large-infinity arithmetic; numerous device synchronizations and device copies | Do not replace the corrected v2 implementation. Numerically revalidate any reused kernel. |
| `v2-dev/DerivativeOps.cu` | Thrust reductions plus CUDA combination; host input/output and fresh allocations for every operation | Reuse reduction patterns after making operands resident; do not port the transfer-heavy entry points. CPU optimizer stays. |
| `v2-dev/DeviceMemoryPool.cuh` | Aligned bump allocator | Design reference only: no explicit device/stream ownership, overflow checks, concurrency policy or error propagation; allocation failure only logs. |
| `v2-dev/LabelMetricKernels.cu` | Kappa value returns zero; derivative is empty | Stubs, not reusable validated metrics. Its Dice divides `2*intersection` by union and can return 2 for identical maps; do not port. |
| B-spline / MI / NGF / regularization / SVF | CPU implementations and accepted derivative tests | Numerical references; preserve discrete objectives, interpolation, geometry, independent weights and caches. |
| Old GPU CI/Python tests | Old `_core` module/`USE_CUDA` integration, optional skips | Cannot certify current Nanobind `_mplus`/`MPLUS_ENABLE_CUDA` implementation. |

CUDA is presently **label-distance preprocessing only**. Registration, histogram
metrics, interpolation, derivatives, regularization, pyramids, resampling and SVF
remain CPU operations. Existing JSON accepts `cpu` and, in CUDA builds, `cuda`;
`auto`, configurable device selection and a GPU memory budget are not implemented.
The current EDT failure path logs a warning and falls back to CPU; the new execution
report must expose that event. SVF explicitly rejects CUDA. No new support is
claimed by this audit.

### Hardware and profiling

The sandbox hides GPU device nodes. A read-only check and the existing tiny CUDA
test outside the sandbox identified Quadro M1200, 4096 MiB, driver 565.77; toolkit
12.6.85 is at `/usr/local/cuda/bin/nvcc`, absent from the default PATH. Build for
the actual Maxwell architecture (`50`) on this host. GUI processes share the GPU;
available memory is less than its nominal capacity. Hardware tests require device
access, not driver repair. Do not mistake sandbox discovery failure for no GPU.

The existing CUDA test passed: isotropic 64³ maximum CPU/GPU distance discrepancy
0 mm; anisotropic 120×96×50 maximum 1.14441e-5 mm. Observed CPU/GPU times were
26.38/77.55 ms and 11.11/13.84 ms, respectively. One existing test invocation,
including cold-start effects, establishes parity on those cases, **not speedup**.
No VRAM high-water measurement was collected. These fixtures were existing
component tests, not additional registration phantoms.

CPU baseline reuses milestone 10's 16³ smooth invertible analytical flow, 2 mm voxels,
seed 42, one thread, one similarity stage followed by B-spline, MI 1/NGF 0.5,
mode 0/automatic eta/warp-then-gradient, one image level. The explicit profiling
configuration does not change product defaults. Three fresh Python processes;
registration, final warp and process lifetime are measured separately. Native
stage times, metric values, counts, stops, resolved config and image/extension
hashes are retained. RSS includes Python/imports, fixture, registration, warp and
subsequent QC, not only native working memory.

Median registration 1.10691 s; registration+warp 1.11796 s; peak RSS 152399872 bytes
(145.34 MiB). Mapping error mean 0.473761 mm versus identity 0.759830 mm, identical
across repeats. The common 24³ off-lattice evaluation region is
[-11.5,11.5]³mm; physical central difference step 0.05 mm. Jacobians 0.840784–1.242814,
no nonfinite/nonpositive values there; no global topology claim. Similarity 12
evaluations, minimum-step stop; B-spline 24 reported iterations / 81 evaluations,
evaluation-budget stop (native text says “Too many iterations. Iterations=80”).
Budget exhaustion is not convergence. Median stage times 0.09621 / 1.00217 s:
B-spline accounts for about 91% of registration. No backward map was optimized;
inverse consistency is unavailable, not zero.

Compilation overlapped the three registration measurements. They are exploratory
baseline observations, not controlled speed claims. `perf` is unavailable even
outside the sandbox (`perf_event_paranoid=4`); a separate Release `-pg` metric
microbenchmark supplies call counts and coarse sampling. Instrumented times are
not comparable to the production baseline. Tiny fixtures limit statistical
sampling precision. No system profiler policy was changed.

Raw local outputs: `build-v21-audit/cpu-baseline/`; profiling build
`build-v21-profile/`, ordinary benchmark build `build-v21-cpu/`. Neither overwrites
the v2 build, installed benchmark environment or frozen handoff binaries. The
metric benchmark now honors explicit B-spline grid geometry; previously it used
legacy construction even when config requested exact spacing. This is a benchmark
correction only. On this fixture exact 12 mm spacing gives mesh 5³, coefficients 8³
and 1536 parameters.

### Reproduce the bounded measurement

Use the validated CPU Python installation or set `PYTHONPATH` to its installed
package. Build from `src` with ITK5.4.8. Use a fresh output directory, no other
timing workloads, and at most three repetitions:

```bash
cmake -S src -B build-v21-cpu \
  -DITK_DIR=/path/to/ITK-5.4.8-build -DCMAKE_BUILD_TYPE=Release \
  -DMPLUS_ENABLE_CUDA=OFF -DMPLUS_BUILD_LEGACY=OFF \
  -DMPLUS_BUILD_PYTHON=OFF -DBUILD_TESTING=OFF
cmake --build build-v21-cpu --target mplus_bench -j2
OMP_NUM_THREADS=1 ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS=1 \
  python examples/validation/cuda_audit.py \
  --output build-v21-audit/UNIQUE-cpu-baseline \
  --bench build-v21-cpu/bin/mplus_bench --repetitions 3
```

The runner refuses existing output directories and records unsuccessful workers
in their logs. Do not rerun completed registrations merely to add metric profiling:
use `mplus_bench` with the saved config/images and stage 1 directly. Its transform
is a fixed coefficient perturbation, with no upstream similarity; these are
component timings, not the exact trajectory of the full chained optimizer.

Warm component medians (three calls, ordinary Release build, same 1536-parameter
state and fixture):

| Term | Value (ms) | Value + derivative (ms) | Process peak RSS (MiB) |
| --- | ---: | ---: | ---: |
| MI + NGF | 1.58542 | 6.28058 | 23.83 |
| MI | 0.22192 | 2.24154 | 22.72 |
| NGF | 1.28873 | 3.42950 | 22.34 |

These isolated costs are not additive guarantees. They favor shared B-spline /
interpolation / sparse-transpose infrastructure before moving tiny derivative
combination loops to CUDA, then the requested histogram and NGF kernels. The
instrumented run recorded 101376 linear interpolation calls, 19208 NGF scalar-kernel
values and 16384 MI PDF derivative calls. Only four 100 Hz samples were collected:
gprof percentages cannot reliably rank individual functions. Larger-image memory
scaling, NMI, labels/regularization and SVF need component-specific measurements
at their own gates; this tiny run cannot establish their dominant costs.

The preserved prior benchmark produced 648 parameters for the same exact-spacing
request; the corrected benchmark produces 1536, matching actual registration.
Thus old microbenchmark timings under explicit exact-spacing configs are not
like-for-like with registration. Registration geometry itself was not changed.
Compact synthetic evidence: [audit JSON](validation/v21_cuda_audit.json).

## Execution architecture for the next sub-gate

This is a design contract, not an implemented interface. Keep the typed C++ core
as the single implementation used by CLI/JSON/Nanobind/Pyable. Keep omitted backend
selection equivalent to `cpu`. Resolve `cpu`/`cuda`/`auto` per supported operation,
not with a single misleading “GPU registration” flag. Explicit CUDA requests with
no usable implementation/device must fail with a capability explanation; auto may
select CPU and must record why. A mixed pipeline reports every CPU/GPU operation,
including fallback and transfers. Preserve existing partial EDT use; any stricter
failure semantics need explicit compatibility review before adoption.

* Per-registration execution context: selected device ordinal/UUID, one owned
  nondefault stream, event timing, allocation accounting and lifetime. A scoped
  device guard restores the caller's CUDA device. Separate registrations do not
  share mutable streams, caches or buffers; reject concurrent use of one context
  rather than racing it. Propagate allocation, launch and asynchronous errors.
* An explicit byte budget covers all context-owned buffers and reduction scratch;
  check shape arithmetic/overflow before allocation. Report owned live/peak bytes
  separately from driver/context/library overhead and externally measured VRAM.
  Pool capacity counts toward the limit. Reuse capacity across evaluations;
  synchronize only at CPU objective/gradient consumption or necessary dependencies.
* Images carry independent physical origin, spacing, direction and region start;
  arrays use x-fastest layout, world-vector components remain xyz millimeters.
  Retain samples, masks, fixed values, moving image/features and B-spline
  coefficients on device by level. Geometry/source/settings/seed changes invalidate
  caches. Upload parameters and download only scalar objectives plus O(parameters)
  gradients per CPU optimizer evaluation, not O(samples×parameters) Jacobians.
* Cubic B-splines use 64 local weights/support indices per sample and component
  offsets. Cache invariant basis data within budget or tile it. Apply retained
  upstream transforms in the existing order. Implement exact interpolation
  derivatives and sparse transpose accumulation; preserve out-of-support/boundary
  semantics and physical chain rules. Do not use lower-precision texture
  interpolation as an unannounced replacement. FP64 geometry/coefficient sums and
  controlled reductions are the initial correctness baseline.
* Reuse toolkit CUB/Thrust primitives for reductions after validating stream,
  scratch-space and numerical behavior on the actual supported architecture.
  Maxwell lacks native FP64 atomic add; do not assume newer-GPU capabilities.
  Prefer bounded deterministic sparse reductions to contention-heavy global atomics.
  Existing ITK5 remains the maintained CPU numerical reference. No additional
  registration library/alternate objective is introduced without parity evidence.
* MI/NMI retain bins, padding, sample dropping, estimator, PDF kernels and derivative
  signs. NGF retains actual warp-then-gradient derivatives, full-domain automatic
  eta and its chain rule; precomputed mode remains an explicit approximation.
  Label distance, spatial bending/finite-strain rigidity and SVF integration adjoints
  preserve their accepted discrete energies, physical geometry and conventions.
  Bone rigidity must not become immobilization. Optimize the CPU optimizer only
  if full-pipeline measurements identify it as significant.

## Sequential gates

1. **Audit/baseline/design**: this report; no acceleration claim. Stop for review.
2. **Infrastructure + B-spline evaluation/interpolation/sparse transpose**: independent
   commit(s), real-GPU CPU parity/FD including geometry/boundaries, memory-budget
   and concurrency errors. Connect an actual objective before claiming registration
   acceleration. Report kernel/transfer/setup/whole-call costs and RAM/VRAM.
3. **MI/NMI**, then **NGF**, then **labels/spatial regularization**, then **SVF/IC**,
   then **resampling/smoothing/pyramids**: each separate component commit/gate;
   preserve previously validated paths and report unsupported combinations.
4. **Final v2.1 gate**: existing regression suite at agreed milestone gates;
   immutable owner-run original Dixon and frozen Oxford FT1025/FT1054 only, with
   identical objectives, evaluation regions, budgets and output policy. No parameter
   search, dataset sweep or patient registration during component development.
   At most three short repetitions for performance; quality and termination remain
   independent checks. Owner approval before any publication.

For every new mathematical component use the same small known-flow phantom,
CPU/GPU values and directional derivatives, central finite differences with a
step sweep, numerical topology/round trips where relevant, peak RAM/VRAM and
complete registration timing. A passing kernel test alone cannot close a
registration performance gate. Unsupported or unexecuted tests stay explicit.
