# v2.1 R1–R5 implementation and final owner gate

This is the continuation of `bf39674`, not a new feature plan. The active source
ROADMAP.md and AGENTS.md govern. Frozen v2.0, explicit defaults, all old benchmarks,
patient results and handoff manifests remain unchanged. The default `able`
installation is still 2.0.0.dev0; no default promotion is authorized.

| Gate | Implemented | Validated locally | Pending / blocked |
| --- | --- | --- | --- |
| R1 | Origin synchronization, source/package/evidence reconciliation, matching CPU CLI, isolated final packaging protocol | Existing safeguard divergence 16/258 and intact surface snapshot 267/267 confirmed; affected CLI built | Final matching CPU wheel/GPU module install/interface gate owner-run; no implementation blocker |
| R2 | Proper per-label rigid corrections and complete-map provenance; label-balanced global rigid/similarity; ROI B-spline seed; stage-inherited QC overrides; finite retries; shared cooperative budgets; atomic directional rollback | Existing two-structure and stage tests; reverse physical maps; seed handoff; backward-only rejection/retry/exhaustion and exact pair restoration; asymmetric IC derivative/descent | Useful new patient deformation and resource acceptance owner-run; surface provider remains scoped forward CPU |
| R3 | Bounded objective/variance, matching scaled gradient, motion/reversal and per-label ROI observations; all/any patience; finite advance-level/stage, retry and terminate actions | Missing-observation and sparse-cadence checks; report-only mapping/value/evaluation invariance; native multilevel stop and stage advance | Quality/usefulness with enabled policy owner-run; joint/SVF accepted-step policy hooks explicitly unavailable |
| R4 | Shared native schema/preflight, CLI/JSON/Nanobind reports, Python/Pyable helpers, HTML selects and retry/quality editor; offline separate intensity windows, parameter analysis and bounded optional asynchronous history; fallback-aware calibration ranking | Current CLI representative configurations; browser controls; Pyable config-only preservation; replay of 30 saved tiny synthetic checkpoints; async ownership/saturation/failure/flush and exact mapping checks | Matching rebuilt extension/install and integrated calibration owner-run; no automatic promotion of experimental modes |
| R5 | Frozen candidate `69d2d69`, resumable final owner runner, isolated installation and affected-only cases | 742 immutable fingerprints verified; source/configuration preflight and no-execution resume checks | Final CPU/GPU suites, installed packages, new real-image recovery/resources/usability and owner decision |

## Frozen candidate and owner command

Candidate `69d2d6988a243a9b17901a974598b0c637e36069`, Pyable
`067e8cdc9aee54378499515029be7a971922573b`. The
[manifest](/data/PROJECTS/mplus-regression/runs/handoffs/v21-final-r1r5-01/manifest.json)
SHA-256 is `4a9097700926cadf135e0bf317e94aaf05ce0077c971d18e394678ccaceecedf`.
All 742 immutable entries and three archived instruction originals were verified.
No frozen owner build, test suite or registration was executed by the agent.

```sh
/data/PROJECTS/mplus-regression/runs/handoffs/v21-final-r1r5-01/run.sh
```

The command resumes completed matching gates. Failed/interrupted registrations
remain preserved, with independently missing cases allowed to proceed. Default
real cases are affected Dixon image/ROI and from-scratch Oxford FT1025; FT1054
was not added without a demonstrated changed-path need. Add
`--optional-bidirectional` for the prepared Dixon joint B-spline/independent
source- and target-space IC/tissue-prior case. It is not run by default.
`summary.json` separates accepted native deformable checkpoints, complete history,
resource/termination evidence and pending owner scientific usefulness. It never
automatically approves a release. The current pin-only documentation update does
not change the frozen candidate source.

## Configuration and direction contracts

The **forward point map** sends fixed/reference physical coordinates to moving
coordinates. ITK uses that map to pull moving samples onto the fixed output grid.
The backward map sends moving physical points to fixed physical points. To request
source-point-to-target-point alignment, place source in fixed/reference and target
in moving, or use the corresponding backward map. An independent backward result
is not automatically the numerical inverse. Negative B-spline coefficients are
never used as an inverse. SVF negative-velocity integration retains its distinct
mathematical contract and sampled numerical checks.

Unidirectional defaults, independent bidirectional plans, joint symmetric B-splines
and SVF remain supported within their existing compatibility restrictions. Joint
maps commit/restore atomically. Inverse consistency is optional: the existing
`registration.inverse_consistency_weight` remains the shared default; new
`inverse_consistency_fixed_weight` and `inverse_consistency_moving_weight` default
to `-1` (inherit). Their energies are respectively half the weighted mean squared
`B(F(x))-x` on the fixed domain and `F(B(y))-y` on the moving domain. Zero disables
that term. Directional derivatives include the outer map's spatial Jacobian.

Each direction retains its own stage `regularization` settings: bending, tissue
rigidity, supported folding penalty and independent QC rules. Supply fixed-space
prior masks/weights for forward stages and moving-space priors for backward stages,
using `backward_stages` / backward native or Python prior inputs. Do not reuse a
fixed-space file as a moving-space prior implicitly. Joint/SVF priors remain CPU;
unsupported explicit placements must not be interpreted as acceleration.

`method: roi_surface` now permits rigid, similarity or B-spline output. Its typed
result includes per-label proper rigid corrections, complete composed maps and
sampled rigidity classification. A correction after upstream scale/shear does not
make the complete map rigid. Global fitting uses equal numbers of correspondences
per label; it does not average rotations. B-spline fitting and soft exterior
anchors do not enforce exact rigidity, invertibility or articulated mechanics.

`registration.initialization.roi_surface_seed: true` explicitly opts into the
scoped anatomical workflow. It retains explicit initial maps, otherwise considers
the global surface proposal through the existing ROI selector. Before image
B-splines it schedules one CPU ROI seed and absorbs the complete map with
`approximate` initialization. Fit residuals remain visible. Missing optional
ROIs use the image path. Unsafe proposals return an acceptable simpler map and
continue configured image refinement. Existing stricter tissue criteria remain;
missing label criteria use the initializer's documented Dice/ASSD/HD95 thresholds.
Rollback and a shared enabled budget are required. This profile remains opt-in
pending owner acceptance; automatic profiles do not choose it silently.

Stages optionally contain `quality` (partial JSON overrides inherit global QC),
`required_rois`, and `recovery.retries` (at most four declared alternatives).
Retry keys are `sampling`, `optimizer`, `step_scale`, `grid_spacing_mm`, `bending`
and `rigidity`. Zero sampling/grid retains the original setting; prior `-1`
retains its weight. Positive sampling cannot lower active fractions. Native
compatibility is checked before use; no QC thresholds change between attempts.
A fresh optimizer starts from accepted maps, never a rejected map. Independent
bidirectional recovery requires stage-pair checkpoints for multistage plans;
matching single-stage joint plans retry atomically. Image-channel alternatives
remain explicitly unsupported. Unexpected exceptions propagate.

`registration.budget` enables shared maximum attempts, metric calls, wall time
and sampled process RSS. Initialization, fit iterations, QC and attempts share
one clock. Calibration reserves conservative fixed attempt/evaluation quotas for
its initializer, candidates and refinement; unused quotas are not redistributed.
Its parent deadline is capped by the requested global wall budget. Metric-call
counts include both joint directions, but legacy internal
finite differences/balancing are not individual calls. Checks are cooperative,
not hard allocation/deadline guarantees. Root history shares count/byte limits;
CUDA memory caps remain per context, not aggregate VRAM. Use the final process
watchdog for sampled process-group RSS/time enforcement; sampled limits can
overshoot. Exhaustion restores an acceptable checkpoint or fails clearly.

`convergence` retains disabled defaults and legacy motion behavior. Optional
`rules` select motion, objective, gradient, oscillation or ROI, with `combine`
all/any, bounded `window`, `minimum_iterations`, `minimum_seconds` and `patience`.
Objective range/variance use accepted matching values; gradient norms divide by
optimizer parameter scales and remain unknown if cached parameters do not match.
No passive diagnostic adds objective calls. ROI observations require explicit
positive `roi_labels` and `roi_every`; fixed geometry/distance maps cache per level,
with observation time reported. The compatible ITK 5.4.8 window monitor adds a separately labeled normalized accepted-value slope; it does not replace the configured range/variance rule. Sparse/missing values never fabricate a plateau.
Actions advance only within the explicit compatible schedule or invoke declared
retries. Final QC remains separate. These are attractor-inspired stability signals,
not Lyapunov estimation or proof of convergence/anatomical accuracy.

## Usage and installation

Use the final frozen owner's `installed` directory for Python and Pyable, and
`native-install/bin` for the matching installed native CLI. The final runner builds both wheels,
installs with `--target`, and installs the renderer under `native-install`.
Pyable's declared Hatchling build backend is staged as fingerprinted wheels and
installed only into the handoff's build-dependency directory. Nothing replaces
`able` site-packages. Exact owner command/revisions are recorded in the release
handoff evidence linked by ROADMAP.md. The Linux owner runner freezes source and
build-backend wheels, uses two build jobs, an 8 GiB sampled process-group RSS
limit, 3600-second case limit and per-case 192-checkpoint/512 MiB history cap.
Its native budget is separate and cooperative. Failed cases remain saved while
independent cases continue; rerunning the command never restarts failed scientific
work or repeats completed compatible jobs. Source snapshots exclude tracked
medical/example image data; original inputs are referenced and hashed.
Windows command generation is browser-tested; a matching Windows native install
has not been validated on this Linux host.

```sh
export MPLUS_VALIDATION=/data/PROJECTS/mplus-regression/runs/handoffs/v21-final-r1r5-01
export PYTHONPATH="$MPLUS_VALIDATION/installed"
export PATH="$MPLUS_VALIDATION/native-install/bin:/data/softwares/installations/miniconda/envs/able/bin:$PATH"
python -c 'import mplus, pyable; print(mplus.__version__, mplus.__file__, pyable.__file__)'
mplus register -c configuration.json --dry-run
mplus register -c configuration.json
```

```python
import mplus
from pyable import mplus_backend

config = mplus.configure_anatomical(labels=True, budget_seconds=120)
# For an explicit stage list, add finite alternatives with configure_recovery.
# Native resolution validates all flags; labels=True means in-memory paired ROIs.
result = mplus.register(fixed, moving, config,
                        fixed_labels=fixed_roi, moving_labels=moving_roi)
registered = mplus.warp(moving, result.transform, fixed)
print(result.pair_report['attempts'], result.pair_report['execution_budget'])
# Pyable forwards the same config: mplus_backend.register(fixed, moving, config=config, ...)
```

The standalone HTML exposes the same controls and generates Linux/PowerShell
commands. Its native defaults were refreshed from the affected rebuilt CPU CLI.
For saved histories, use `mplus-debug HISTORY --out NEW_DIR --separate-windows`;
`--fixed-window LO HI` and `--moving-window LO HI` override individual ranges.
The legacy common `--window` remains available. Rendering never reruns registration.
Offline output now includes `parameter_analysis.json`, `trajectory.csv` and
`trajectory.svg`; `--coefficient-heatmaps` adds native-lattice PNGs. Linear maps
use a right polar decomposition with reflections/degeneracy flagged. Compatible
lattice changes are separate from common-domain physical probe motion; SVF
velocity coefficients are never labeled displacement. Cached diagnostics and
real capture times are retained, with missing values and cadence gaps explicit.

History remains off by default. `registration.debug.asynchronous` defaults to
false; opt-in uses one bounded writer, owned selected native values and serialized
Mplus transform I/O. `maximum_queued_frames: 16` includes the in-flight payload;
`maximum_queued_bytes: 33554432` charges payload/restoration/serialization plus a
metadata allowance, excluding allocator and HDF5 scratch. Final records in both
directions reserve capacity. Optional frames may drop/coalesce; lost required
records or writer errors mark history incomplete. SVF final native checkpoints
retain coefficients/grid/upstream without another runtime integration. Flush/join
and drain time occur before returning, and wall-budget overruns are reported.

`maximum_bytes` now partitions persisted artifacts and metadata (three quarters
and one quarter). Atomic manifest replacement can transiently add one metadata
block; filesystem allocation overhead remains external. Metadata overflow removes
optional records first and reports gaps; loss of a required record marks incomplete.
The Mplus I/O lock covers Mplus readers/writers, not arbitrary external direct ITK
calls. When history is disabled, no recorder, queue, writer or history scratch is
created. The tiny matched check is scoped evidence, not a patient speed claim.
The final single tiny run measured off/synchronous/asynchronous wall time
0.219/0.508/0.578 s, 146,912 peak charged queue bytes and 0.033 s final drain.
Mapping, values and evaluation counts matched exactly. The async overhead does
not justify a default change. Earlier prototype timing is superseded, not a
performance acceptance. Offline nonaffine residuals on the common probe sites
are descriptive; neither coefficients nor a nonzero residual establish usefulness.
The owner report separates an accepted-deformable/checkpoint gate from pending
scientific usefulness and never grants release approval automatically.
Focused upstream reuse decisions and explicitly deferred low-value/incompatible
toolbox options are in [v21_itk_reuse.md](v21_itk_reuse.md).

## Evidence and limits

Focused logs and source hashes are in `docs/validation/v21_completion.json`.
The surface rollback fixture now uses genuinely zero-step RSGD: a zero L-BFGS-B
iteration setting does not guarantee no native update. The SVF identity-driver
fixture excludes the nonidentity landmark used earlier in its derivative check.
These are fixture corrections, not relaxed scientific criteria or default changes.
New matching package tests are prepared for owner execution; a wrapper check over
an older extension is identified as configuration-only evidence.

Remaining restrictions include independent CPU surface proposals; unsupported
joint/SVF accepted-step policy stops; one final joint B-spline/SVF stage per
direction; no linear-after-deformation or repeated SVF; approximate MI/NMI/GD/NGF
paths; experimental CUDA NGF trajectory parity; partial CUDA and per-context caps;
soft, sampled deformation safeguards rather than continuous topology guarantees.
Hard per-process resource guarantees, general runtime CUDA failure recovery and
channel-aware retry alternatives are not claimed.

Recommendation: proceed to final owner validation, withhold release approval.
Safe rollback or successful process exit cannot substitute for useful accepted
real-image deformation. No merge, tag, publication or default installation
promotion occurs here. True Lyapunov control and advanced articulated/polyrigid
research remain post-release, alongside v2.2 longitudinal virtual patients.
