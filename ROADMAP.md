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
| 21.0 | Existing CUDA audit, small CPU profile, architecture and test plan | Complete for review; no acceleration claim |
| 21.1 | Shared device/stream/memory/capability infrastructure; B-spline evaluation, interpolation and sparse derivatives | Next; not implemented |
| 21.2 | MI/NMI histograms and consistent derivatives | Pending |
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
execution must be reported honestly. Proposed `auto`, memory limits and device
selection are not working features until implemented and tested.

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
