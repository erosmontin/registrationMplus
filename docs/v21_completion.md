# v2.1 R1–R5 implementation and final owner gate

This is the continuation of `bf39674`, not a new feature plan. The active source
ROADMAP.md and AGENTS.md govern. Frozen v2.0, explicit defaults, all old benchmarks,
patient results and handoff manifests remain unchanged. The default `able`
installation is still 2.0.0.dev0; no default promotion is authorized.

| Gate | Implemented | Validated locally | Pending / blocked |
| --- | --- | --- | --- |
| R1 | Origin synchronization, source/package/evidence reconciliation, matching CPU CLI, isolated final packaging protocol | Existing safeguard divergence 16/258 and intact surface snapshot 267/267 confirmed; affected CLI built | Final matching CPU/GPU wheel/install/interface gate owner-run; no implementation blocker |
| R2 | Proper per-label rigid corrections and complete-map provenance; label-balanced global rigid/similarity; ROI B-spline seed; stage-inherited QC overrides; finite retries; shared cooperative budgets; atomic directional rollback | Existing two-structure and stage tests; reverse physical maps; seed handoff; backward-only rejection/retry/exhaustion and exact pair restoration; asymmetric IC derivative/descent | Useful new patient deformation and resource acceptance owner-run; surface provider remains scoped forward CPU |
| R3 | Bounded objective/variance, matching scaled gradient, motion/reversal and per-label ROI observations; all/any patience; finite advance-level/stage, retry and terminate actions | Missing-observation and sparse-cadence checks; report-only mapping/value/evaluation invariance; native multilevel stop and stage advance | Quality/usefulness with enabled policy owner-run; joint/SVF accepted-step policy hooks explicitly unavailable |
| R4 | Shared native schema/preflight, CLI/JSON/Nanobind reports, Python/Pyable helpers, HTML selects and retry/quality editor; offline separate intensity windows; fallback-aware calibration ranking | Current CLI representative configurations; browser controls; Pyable config-only preservation; replay of 30 saved tiny synthetic checkpoints | Matching rebuilt extension/install and integrated calibration owner-run; no automatic promotion of experimental modes |
| R5 | Pinned resumable final owner runner, isolated installation and affected-only case protocol | Preparation/immutability and syntax checks; focused evidence below | Final CPU/GPU suites, installed packages, new real-image recovery/resources/usability and owner decision |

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
with observation time reported. Sparse/missing values never fabricate a plateau.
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
handoff evidence linked by ROADMAP.md.

```sh
export PYTHONPATH=/path/to/frozen-handoff/installed
export PATH=/path/to/frozen-handoff/native-install/bin:$PATH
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
