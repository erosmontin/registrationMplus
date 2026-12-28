# Safeguard implementation, usability and stopping plan

Updated 2026-12-27. User authorized staged implementation and owner-run validation.
The [design](stage_safeguard_plan.md) remains the architectural target. This document
distinguishes code changes, checked behavior and future work.

The external cartilage_hip cohort wrapper offers [bounded sampling recovery](application_boundary.md)
for independent forward B-splines after native QC rejection. Focused checks pass;
the real cached cohort remains owner-run. This scoped CLI orchestration does not
implement the shared native retry schema, paired retries or global memory/history
and evaluation budgets described below.

The subsequent [optimizer and sequence expansion](optimizer_and_sequence_expansion.md)
adds repeated composed linear stages and eight linear optimizer families. Its owner
handoff now defaults to `build-v21-validation/stage-safeguards-02`; earlier `-01`
paths below describe the preceding checkpoint. Current native acceptance remains
pending; five browser workflows now pass, while earlier Python/helper evidence
retains its original source scope.

## Delivery gates

| Milestone | Deliverable | Current state / next gate |
| --- | --- | --- |
| Shared validation | Same native rejection rules in execution and config resolution | Paired-stage plan validation added; backward-stage optimizer/channel preflight corrected. Full capability registry remains pending. |
| Paired transactions | Independent bidirectional stage checkpoints, exact map-pair rollback and continuation | Native implementation and forced-backward-rejection test added; rebuild/test pending owner handoff. Default pipeline behavior retained. |
| Usable interfaces | Visible stopping/fallback controls, defaults, explanations, ordinary Python dictionaries | Four browser checks pass. Five Python helper checks pass using the prior CPU extension. Two new-scope Python checks and matching native package parity await rebuild. |
| Bounded recovery | Ordered alternatives, classified recoverable errors, shared attempt/time/memory/evaluation budgets | Existing skip/stop rollback retained; generalized retries and runtime CPU recovery not yet implemented. |
| Per-stage rules | Inherited global rules with explicit stage overrides and required/optional-input behavior | Pending policy schema/registry. Current anatomical acceptance thresholds remain shared across stages. |
| During-optimization protection | Validated accepted-step/level hooks, checkpoint/restart contracts | Existing motion monitoring/stopping retained. Additional criteria and joint/SVF hooks pending. |
| Combined workflow | 30 mm B-spline, independent bidirectional stage pairs, mixed metrics, CPU regularization, paired ROI checks | Tiny CPU and optional CUDA hybrid jobs prepared, not run. Useful deformation recovery is a separate gate from integration/fallback success. |
| Final usability / quality | Owner review, current package installation, affected-only real-image evidence | Pending; preserve existing patient outputs and owner protocols. No release acceptance. |

## Owner command and result review

Run from the repository root:

```sh
python3 run_safeguard_validation.py --execute --gpu-build build-v21-gpu
```

This builds a separate current CPU CLI/extension and affected tests. It also
rebuilds the existing CUDA CLI/extension selected by `--gpu-build`; it does not
install into conda/site-packages. Omit `--gpu-build` for CPU-only validation.
Default Python is the local `able` interpreter; `--python`, `--itk-dir`, `--jobs`,
`--build` and `--out` allow explicit overrides. Run without `--execute` to inspect
the plan. Compilation is owner-run; registration workers have 30-second caps.
The handoff requires Linux/WSL and Chromium for browser acceptance.

Results are under `build-v21-validation/stage-safeguards-01`:

- `status.json`: active/completed/failed job and timings; no background service needed.
- `manifest.json`: source/interpreter/ITK hashes, paths, platform, host and fixed plan.
- Per-job `.log` files: build, test and failure details.
- `interfaces.json` / `interfaces_gpu.json`: matching package/native/HTML parity.
- `cpu/report.json` / `hybrid/report.json`: all directional reports, ROI acceptance,
  returned-state identity, resource observations and known-flow mapping error.
- `parity.json`: saved CPU/GPU map-component and warp differences, with no new registration.
- `summary.json`: separate implementation, actual CUDA use and useful-recovery gates.

Re-running the same command reuses successful jobs only with identical source,
options and artifacts. Source changes require a new output directory. Partial
registration artifacts are retained and require a new output directory rather
than silently rerunning a registration. Exit 2 means completed checks but useful
deformation recovery was not accepted; inspect the saved maps and reasons before
changing code or settings. Do not tune thresholds until it passes. Never promote
a rolled-back rigid/initial state as a successful B-spline deformation.

Once results arrive, review their frozen manifest, actual CUDA evaluations,
returned checkpoints, rejection reasons, mapping errors and resources. Record the
outcome here and in ROADMAP.md. Fix only demonstrated failures, then prepare
affected-only checks in a new output directory; do not restart successful patient
jobs or unchanged validation campaigns. Broader per-stage policies/retries follow
this transaction gate so the underlying map-restoration contract is established.

## Python usability

The new helpers wrap the native resolver and return ordinary resolved settings:

```python
import mplus

config = mplus.configure_safeguards(
    {"preset": "similarity+bspline"},
    checkpoint_scope="stage_pairs",
    continue_after_rejection=True,
    stopping={"mode": "monitor"},
)
plan = mplus.explain_config(config)
print(plan["direction"], plan["effective_checkpoint_scope"])
result = mplus.register(fixed, moving, config)
print(result.pair_report["returned_deformation_quality"])
```

For anatomical acceptance, supply explicit tissue criteria and either paired ROI
paths or `labels=True` for in-memory guidance; pass actual paired labels to
`register`. No tissue thresholds or correspondences are inferred by these helpers.
`stage_indices=[1]` applies stopping changes to the second stage in each explicit
directional plan. Unsupported stopping combinations raise before execution;
helpers preserve the original request and use native defaults for omitted fields.

```python
config = mplus.configure_safeguards(
    config,
    stopping={"mode": "motion", "minimum_iterations": 15,
              "patience": 5, "motion_mm": 0.01},
    stage_indices=[1],
)
```

Numbers here illustrate the interface, not validated settings for a patient pair.
`off` retains native optimizer stopping; `monitor` adds observations; `motion`
enables the existing optional physical-motion stop. `explain_config` describes
requests and support scope; it cannot promise runtime GPU placement or accuracy.
An older extension receives an actionable rebuild error for `stage_pairs`.

HTML usability gates: users must find stopping without opening stage JSON, see
actual defaults/units, understand independent versus joint direction modes,
understand exactly what is restored, and receive an explanation for incompatible
choices. Unsupported motion choices are disabled, imported unsupported requests
remain visible with an issue, and advanced JSON remains available. Full native
preflight stays authoritative. Owner usability review must include one image-only
setup, one paired-ROI setup and replay of an accepted saved configuration/map.

## Smart stopping order

1. Expose existing iteration/evaluation caps and native gradient tolerances clearly.
   Gradient scales depend on optimizer, metric and parameterization; do not use a
   universal threshold. Distinguish capped, converged, failed and safeguard-stopped.
2. Use existing motion monitoring in report-only mode before enabling its stop.
   Compare matched quality and full runtime, including observation overhead.
3. Add objective/gradient plateau rules only where values match accepted parameters.
   Use explicit minimum steps, tolerance, window and patience. Do not reuse a stale
   line-search value or fabricate missing RSGD values. Combining conditions needs
   explicit all/any semantics and numerical/quality rejection precedence.
4. Add per-label Dice/surface-change observations at configurable accepted-step or
   level intervals. Hard quality rejection remains separate from plateau stopping;
   rasterized Dice can remain constant while the image alignment changes. Handle
   absent labels, geometry and measurement noise explicitly. Compare all rules on
   the same map and maintain final anatomical checks even after an early stop.
5. Treat moving to the next pyramid level as a separate bounded action, not as
   successful completion of the entire registration. Validate native state resets
   and map transfer, including paired directions, before exposing it generally.
6. Lyapunov/attractor or trajectory-complexity diagnostics remain optional research.
   Finite, noisy optimizer trajectories with changing step lengths/objectives are
   not automatically evidence of chaos. Define the estimator/observable/window,
   noise floor and cost, collect report-only evidence, and compare with simple
   motion/gradient/plateau baselines under a frozen protocol before using them to
   stop or alter levels. No new attractor stopping implementation is claimed.

## Local evidence from this pass

- Four browser checks: passed (3.065 s), including new visible stopping and paired
  policy controls; log `build-v21-validation/stage-safeguards-browser.log`.
- Five Python helper checks: passed (0.024 s test bodies), using current wrapper
  source over the prior isolated CPU extension. This does not validate native
  paired checkpoints. Log `build-v21-validation/stage-safeguards-python-wrapper.log`.
- Runner/worker/helper syntax and plan-only invocation checked. No owner build,
  current native paired test, CUDA run or patient registration launched this pass.
