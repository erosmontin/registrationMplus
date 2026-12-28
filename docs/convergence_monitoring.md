# Bounded physical-motion monitoring

The R1–R5 continuation also supports bounded objective/gradient/ROI rules and
finite stage actions on the documented independent native hooks. See
[current settings, evidence and limits](v21_completion.md). The original motion
contract and historical evidence below remain preserved.

Each stage optionally accepts:

```json
{"convergence":{"enabled":true,"early_stop":false,"minimum_iterations":10,
 "patience":5,"motion_mm":0.01,"probes":64,"maximum_records":128}}
```

Defaults remain disabled. Report-only monitoring preserves the objective, samples,
optimizer and stopping rules. Native LBFGSB and RSGD accepted events produce bounded
records of physical RMS motion on a spatial probe grid, successive-step cosine
(reversal), matching objective improvement when available, and explicit unknowns.
`metric.diagnostics` optionally copies matching cached per-term scalar values,
gradient norms, effective weights and conflicts; it does not evaluate them again.
Reports and offline-history iteration metadata share these diagnostics. Truncated
records are explicit; a last-record summary remains available.

`early_stop:true` is separately opt-in. After the minimum accepted steps, a configured
number of successive small physical motions requests native termination. Independent
B-spline LBFGSB uses ITK's iteration termination gate; its configured budget is
restored before the next resolution. Independent linear/B-spline RSGD uses native
`StopOptimization`. No custom optimizer steps are introduced. Stop descriptions
explicitly identify this heuristic. It is not evidence of objective convergence,
anatomical acceptance or topology preservation. Existing ROI QC and rollback still
run. Thresholds are not tuned automatically or changed for existing configurations.

LBFGS/CG expose no reliable accepted-step event here: reports state level-boundary
support only. Joint symmetric and integrated SVF report the same limitation for
physical monitoring; opt-in early stopping is rejected for these paths. Velocity
coefficients are not substituted for integrated physical motion. RSGD's post-step
matching objective is unknown and stays null. Physical motion uses at most 512
fixed-domain probes; these are not dense Jacobian checks or tissue-specific quality
criteria. Those remain the separate anatomical acceptance mechanism.

The existing tiny known-flow fixture verifies report-only value/evaluation/mapping
invariance, two-level native stopping with budget restoration, direction reversal,
unknown values, bounded records, JSON round-trip and unsupported-mode rejection.
Recovery, matched-quality runtime and anatomical acceptance with early stopping are
pending owner validation. No performance improvement is claimed for this heuristic.

## Explicit calibration probes

The existing bounded calibrator accepts optional `calibration.consider_stopping`
and `calibration.consider_sampling` flags (both false). These explicitly request
experimental candidates, not automatic preference. The latter samples histogram
terms with 25% gradient and residual quotas, plus 25% boundaries when labels exist;
its auxiliary budget is capped at one eighth of the process calibration allowance.
The motion candidate uses minimum 3 accepted steps and patience 2 to permit coarse
screening, retaining the configured physical-motion threshold. These are named
candidate settings, not changed registration defaults.

The same maximum-three-candidate, refinement, hardware, wall-time and memory budgets
apply. Requested settings run first; optimizer/balance profiles precede these probes
when also requested. Candidate caps may exclude lower-priority profiles. Unsupported
profiles are skipped explicitly. Existing common-domain hard anatomical checks reject
folding/unacceptable anatomy before ranking. Screening alone cannot validate a new
sampling objective or stopping rule: inspect retained configurations and quality
reports and keep experimental results separate from release acceptance.
