# Validation, limitations and release decision

**Release approval is withheld pending the final owner gate.** Feature/build
completion, safe rollback, low objective value and process success do not prove
useful deformable registration. Guidance ROIs are not independent accuracy labels;
positive sampled Jacobians are not a continuous injectivity guarantee.

## Evidence to reuse

Structured records in [validation/](validation/) remain unchanged. Important records:

| Evidence | What it establishes / does not establish |
| --- | --- |
| [Prior R1–R5 completion](validation/v21_completion.json) | Targeted anatomical/retry/paired rollback/convergence/history implementation evidence; not final current-source installation or patient acceptance |
| [Metric/optimizer](validation/v21_metric_optimizer.json) | Nonzero derivatives/composition/dispatch, actual mixed CPU/CUDA parity; approximate legacy derivatives and new-metric recovery limitations remain |
| [ROI quality](validation/v21_roi_quality.json), [anatomical safeguards](validation/v21_anatomical_safeguards.json) | Native acceptance and exact atomic restore within declared scope; no clinical threshold validation |
| [Sparse labels](validation/v21_sparse_labels.json), [shared support](validation/v21_shared_support.json) | Measured tiny-workload CPU gains with equivalent mapping; no universal speed/RAM claim |
| [CUDA MSE](validation/v21_bspline_cuda.json), [MI](validation/v21_mattes_cuda.json), [NGF](validation/v21_ngf_cuda.json), [spatial priors](validation/v21_cuda_spatial.json) | Component parity/resources and workload-specific timing; MI was slower on M1200, host RAM often higher; NGF real-image trajectory failures remain |
| [Computational owner review](validation/v21_compute_history_owner_review.json) | Frozen sampling improved one known-flow error; hybrid matched CPU but was slower/more RAM; stopping never triggered (caps, not convergence) |
| [Dixon anatomical review](validation/v21_dixon_anatomical_owner_review.json) | All four returned earlier checkpoints; rejected B-splines had sampled folding, ROI refinements regressed. Zero folding described fallback maps, not useful deformable success |
| [Historical RC owner review](validation/v21_owner_rc_review.json) | Historical full CPU/GPU/wheel results certify their source only. Corrective/new-metric recovery gaps are not waived |

The previous frozen owner candidate Mplus `69d2d6988a243a9b17901a974598b0c637e36069`
/Pyable `067e8cdc9aee54378499515029be7a971922573b` and its742 fingerprints stay at
`/data/PROJECTS/mplus-regression/runs/handoffs/v21-final-r1r5-01`.
The preparing agent did not execute it. No supplied result from that handoff has
been assumed. New source requires a new affected-only pin, not false reuse.

F1–F5 focused evidence and the final pin/command are recorded compactly in
[ROADMAP](../ROADMAP.md) and [structured final evidence](validation/v21_final_f1f5.json).
Local checks use Release/O1 to keep affected header builds bounded; their tiny
loaded-host timings are not release performance acceptance. Final Release builds,
CPU/GPU suites, isolated-wheel/Pyable install, useful affected real-image recovery
and owner scientific review remain separate gates.

Final candidate `d7fab10cfbc4d8b6d517e4fd743ee1de2142f0b9` and Pyable
`1756ed0700378ef90e26f242afb17e4793667e57` are frozen in
`/data/PROJECTS/mplus-regression/runs/handoffs/v21-final-f1f5-01` (610 verified
fingerprints). Execute its `run.sh` only under owner control; append
`--optional-bidirectional` for the joint real-image check. No execution is assumed.
See [the canonical command and limits](../ROADMAP.md#final-candidate-and-owner-command).

## CPU-only validation on a separate Linux server

The server's GCC 11.4 build exposed an ambiguous ITK Vector initializer in
PhysicalMetrics.h. Revision `18487cacd9686c76ad5ae213e9a77dcc2e6867b5` assigns identical offset components explicitly. The original frozen candidate and
configs remain unchanged; server acceptance must identify the corrected source
revision. The follow-up link failed because the generated Python package destination was not a
 directory. Revision `5edbd77aa30527dab9c8ca42fe68c449f7479c44` explicitly creates the directory and copies named
 Python files. Both changes are source-level portability fixes, not a confirmed
 build pass. Existing malformed generated build artifacts must be renamed or a
 fresh build directory used.


Use [the server preparer](../examples/validation/prepare_server_cpu.py) with
a copy of the original final handoff's manifest.json, manifest.sha256 and
cases/ directories. The script verifies original config and input SHA-256
hashes, remaps only explicitly specified input path prefixes, pins the
minimal GCC 11 and CMake portability-fixed source (`5edbd77`) and original Pyable revision, and calls the existing frozen runner
without CUDA. It does not copy patient data or run registrations. Copy
only the configuration bundle and use authorized existing input files;
the exact Oxford FT1025 cache is required for the full gate. If unavailable,
`--dixon-only` prepares a partial gate, not Oxford acceptance.

Use an isolated environment containing Python/pip, CMake, a C++17 compiler,
ITK 5.4.8's CMake build/package, NumPy, SimpleITK, Pillow, nanobind,
scikit-build-core and Pyable runtime dependencies. For example, from the repo:

```sh
python examples/validation/prepare_server_cpu.py \
  --original /data/SRC/final-f1f5-configs \
  --itk-dir /data/SRC/ITK-build \
  --out /data/SRC/mplus-regression/runs/handoffs/v21-f1f5-server-cpu \
  --jobs 4 --memory-mb 32768
bash /data/SRC/mplus-regression/runs/handoffs/v21-f1f5-server-cpu/run.sh
```

Add `--path-map /old/prefix=/server/prefix` as needed; mismatched file
content rejects. Optional `--threads 12` changes native per-case worker
threads, so report it for timing comparison; omit to reproduce the frozen
thread settings. The canonical runner caps build jobs at four and sets
its environment thread defaults to four. Preparation records explicit
CPU placement and path/thread changes in server_preparation.json. Use the
same generated run.sh to resume, and review summary.json, status.json and
per-case reports. A CPU-only run does not establish CUDA acceptance; the
original GPU handoff remains untouched. No server execution is claimed.

## Supported scope and known limits

CPU-02 owner results: 53/56 CTest entries passed; the native prior-placement test
and one CUDA-only Python method expected CUDA in a CPU build. Their tests now
check explicit CPU rejection and reserve GPU execution assertions for GPU builds.
Async completeness also failed: a 16-frame queue lost six essential records, while
the replayable final map exactly matches saved synchronous output at 27 probes.
The completeness fixture now budgets 64 bounded frames. Production nonblocking
queue/drop/incomplete/final-flush behavior is unchanged. A replay-only check forces
both ample and constrained queues; constrained loss stays explicitly incomplete.
See [CPU-02 evidence](validation/v21_cpu02_corrections.json). The affected-only
continuation rebuilds two test files against the original successful build and
reuses its module/ITK/saved maps; no successful registration or full suite repeats.
Owner command: `/data/SRC/mplus-validation-cpu-02-affected-01/run.sh`.
Pinned at `428e9fb`, all seven owner continuation steps passed; 558 baseline,
8 correction and 25 result fingerprints verified. The 64-frame queue lost no
checkpoints; the deliberately constrained 4-frame queue reported 20 essential losses
and incomplete status. Both returned maps match the reference within 1e-12 mm.
Python CPU rejection passed and CUDA execution correctly skipped. The 53 original
passing CTest entries are reused. Original XML/manifest and final map remain intact;
this does not certify the newer progress CLI, GPU or installed packaging.

The separate CPU continuation is prepared at
`/data/SRC/mplus-validation-cpu-02-remaining-01/run.sh`; its 1,215 fingerprints
include both original and corrected evidence. It rebuilds in isolation, performs
targeted installed-interface checks, and runs the previously unstarted Dixon
image/ROI and Oxford FT1025 cases plus bounded calibration. The original history
failure is covered by saved-map replay, not a complete repeat of that test. This
handoff is pinned to production revision `02cda4e`, excludes CUDA and does not
cover the later live-progress change. It is prepared, not executed.

- Current native CPU/selected CUDA/hybrid implementation, partial acceleration;
  CUDA NGF remains experimental/excluded from automatic selection. MI may prefer
  CPU. Automatic GPU preference requires a matching acceptable CPU reference,
  measured map parity and benefit; new placement acceptance is owner-run.
- MI/NMI/NGF and optional legacy NC/label derivatives retain declared approximations;
  GD central finite differences are expensive. Matching scalar/gradient weights
  alone does not establish derivative exactness or recovery.
- Independent forward/backward and joint B-spline/SVF survive; IC is optional and
  directional. Joint/SVF new accepted-step stopping, joint ROI surfaces, repeated
  SVF and linear-after-deformation reject. Directional masks/priors stay in their
  own physical domains. No inverse is invented from coefficient negation.
- Two simultaneous scales are optional independent linear/B-spline weighted sums.
  Joint/SVF, balancing, normalized directions and explicit-channel combinations
  reject. No demonstrated speed/quality advantage justifies automatic promotion.
- ROI-surface proposals/global fit/B-spline seed are scoped independent forward
  CPU, soft initialization rather than exact local rigidity/articulation. Real
  useful nonrigid acceptance is unresolved; safe simpler maps remain distinct.
- Sampled topology, tissue QC and cooperative/sampled budgets have explicit scope.
  Per-context GPU caps and history queue accounting are not aggregate hard memory
  limits. General runtime CUDA-failure recovery and channel-aware retry alternatives
  are not claimed. Async history remains opt-in without demonstrated tiny-case benefit.
- Native Windows installation and the revised Docker recipe remain unvalidated
  here. Automatic/calibration process control needs POSIX/WSL. New wheel-carried
  native executables require final owner install/interoperability review.
- Dataset mode has protocol checks; larger scientific profile generalization and
  held-out accuracy are optional owner work. No cohort calibration was executed.

## Historical records and cleanup

[Documentation history](validation/documentation_history.json) maps retired prose
to original Git revisions/hashes/citations. Use `git show REVISION:PATH` to read
its complete original. Unique scientific JSON/text, licenses and references stay
available; short current guides replace overlapping status reports. Retired local
application configs/benchmark tools are untracked/ignored **but preserved on disk**;
old build/result/handoff paths were not deleted or relocated. No broad git clean,
patient rerun, source merge/tag/publication or default `able` replacement occurred.

Full exact regional rigidity/polyrigid/articulated methods, true Lyapunov control,
unbounded adaptation, new metric/optimizer families, broader CUDA/SVF and ITK6
migration are post-release. The next scientific priority is v2.2 longitudinal
interpolation/virtual patients, with held-out time points and uncertainty evidence.
