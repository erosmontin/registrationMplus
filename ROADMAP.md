# Mplus v2.1 development roadmap

Owner scope: CUDA performance and memory improvement, authorized 2026-12-20.
Preserve the v2.0 scientific feature set, numerical definitions, defaults and
C++/JSON/CLI/Nanobind/Pyable interfaces. No research feature expansion.

The accepted 00–10 history and separate v2 release evidence remain in the testing
workspace's `prompts/ROADMAP.md` and [v2 readiness](docs/release_readiness.md).
`v2-integration` at `58a998b` is preserved; work continues on `v2.1-dev`.
Historical `1.3` and `v2-dev` are unchanged. Release approval, merging, tagging
and publication remain owner-controlled.

| Gate | Scope | Status |
| --- | --- | --- |
| 21.0 | Existing CUDA audit, small CPU profile, architecture and test plan | Accepted by owner 2026-12-21 |
| 21.1 | Shared device/stream/memory/capability infrastructure; B-spline evaluation, interpolation and sparse derivatives | Implemented; parity/tests PASS; absolute quality gate FAIL, owner review required |
| 21.2 | MI/NMI histograms and consistent derivatives | Not started; await 21.1 review |
| 21.3 | NGF, automatic eta and explicit precomputed mode | Pending |
| 21.4 | Label distance metrics and spatial bending/rigidity | Pending |
| 21.5 | SVF scaling/squaring, actual integration derivatives and inverse consistency | Pending |
| 21.6 | Resampling, Gaussian smoothing and image pyramids | Pending |
| 21.7 | Complete registration parity/performance, interfaces, CPU-only build and owner-run frozen cases | Pending |
| Release | Owner approval before merge/tag/publication | Not requested / not granted |

Work sequentially; stop at each requested gate. Commit independently validated
components. New math requires CPU/GPU values/derivatives and finite differences
on the shared small phantom, actual GPU execution, whole-registration timing,
transfer overhead and peak RAM/VRAM; at most three short repetitions. Existing
regression suite at component milestone gates. Kernel timing alone is insufficient.
Keep the CPU optimizer unless measurements justify changing it. Retain device data
between evaluations; no dense parameter-Jacobian transfers. Device and mixed CPU
execution must be reported honestly. `auto`, memory limits and device selection
are implemented for eligible operations; limitations are documented at gate 21.1.

Gate 21.0 evidence, compatibility contracts, limitations and exact reproduction
commands: [CUDA audit and design](docs/v21_cuda_development.md),
[synthetic numerical results](docs/validation/v21_cuda_audit.json).
One small known-flow phantom, three CPU registrations; existing CUDA seeded-distance
parity test passed. A benchmark-only grid selection mismatch was corrected;
registration mathematics and defaults are unchanged. No GPU registration speedup
or VRAM measurement is claimed. No patient registration ran.

At the final gate prepare an immutable owner-run comparison on original Dixon
and FT1025/FT1054 only, preserving frozen evaluation methods. No full Oxford
dataset, extensive tuning or large matrices. Keep partial CUDA/SVF restrictions
explicit until their respective gates pass.

Gate 21.1 implementation `71beb27` uses a per-metric resident context and the
unchanged MSE objective to exercise B-spline evaluation, linear interpolation and
deterministic sparse derivatives on Quadro M1200. No dense parameter Jacobians or
application buffer allocations during optimization. Existing validated distance
kernels also use the shared context, with their original entry point preserved.
CPU defaults and v2.0 remain intact; interfaces report actual mixed execution.

Three matched CPU/GPU runs on the same 16³ flow: median registration+warp
1.61834→0.13009 s (observed 12.44×); whole process 2.15280→0.66272 s (3.25×).
Peak RAM 80.84→127.27 MiB (+57.4%), sampled process VRAM maximum 34 MiB observed
(lower bound), exact owned device peak 6.481 MiB. Mapping discrepancy 3.18e-10 mm;
derivative parity 1.38e-18, finite differences at most 2.19e-14. CPU CTest 2/2,
GPU CTest 4/4, targeted JSON/Nanobind/Pyable 2/2, installed C++ consumer and GPU
memory-access check pass. Only targeted tests; no patient registration.

**Gate FAIL:** both CPU and GPU mean mapping error 0.849597 mm exceeds identity
0.759830 mm. The predeclared improvement condition failed; results and failed exit
are preserved. Both hit the iteration cap, not convergence; no sampled folds.
This is shared baseline quality failure, not an observed GPU parity regression.
Do not mark acceptance complete, relax thresholds, tune settings, repeat the three
timings or begin MI/NMI without owner review. Overall RAM reduction is not achieved.
See [gate report](docs/cuda_bspline.md) and
[structured measurements](docs/validation/v21_bspline_cuda.json).
