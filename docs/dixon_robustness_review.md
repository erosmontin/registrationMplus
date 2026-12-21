# Owner-run robustness gate review

Reviewed 2026-12-21 on v2.1-dev. All five frozen jobs finished with exit0;
immutable file hashes and matched-pair settings verified with the frozen runner's
`verify` action. No registration or numerical test was repeated by the agent.
The source candidate was c30fa68; v2.0 reference58a998b is unchanged.
Private results: `/data/PROJECTS/mplus-regression/runs/handoffs/v21-dixon-robustness-01`.
Structured read-only extraction: `/data/PROJECTS/mplus-regression/runs/reviews/v21-dixon-robustness-01/review.json`.

## CUDA robustness, parity and resources

The three tested configurations now execute on the reported Quadro M1200 without
invalid-support or allocation errors, at the original256MiB/context cap. This
validates the material cache corrections on these cases; the remaining originally
failed configurations were not repeated and are not covered by this gate.

| Metric | Cached CPU / CUDA registration s | Observed ratio | CPU / CUDA worker RSS MiB | Owned GPU MiB | Maximum mapping difference mm |
| --- | --- | --- | --- | --- | --- |
| MI | 9.453 / 6.366 | 1.48× | 342.1 / 474.5 | 50.76 | 1.46e-12 |
| MSE | 82.880 / 22.003 | 3.77× | 648.8 / 1199.6 | 194.07 | 1.56e-7 |
| NGF | 19.549 / 9.452 | 2.07× | 342.1 / 767.4 | 219.61 | **7.349** |

Mappings use512 identical physical points. MI/MSE Dice and sampled folding agree
exactly with cached CPU. **NGF final mapping parity fails** (RMS1.6875mm); small Dice
differences do not excuse it. Its terminal objective is−.60242157 versus CPU
−.60279339. Existing fixed-parameter synthetic parity does not prove equivalent
optimization trajectories on these images; the cause remains unresolved. Retain
experimental explicit CUDA NGF and auto CPU. Do not accelerate more trajectories
on the assumption that this is harmless float sensitivity.

These are single new runs compared with cached CPU results, not controlled repeated
speed evidence or grounds for automatic GPU preference. Registration time includes
warp export, not all QC; registration plus original QC took34.48/42.93/32.41s for
MI/MSE/NGF respectively. New CUDA worker RSS increases38.7%/84.9%/124.3%; overall
memory-reduction objective remains unmet. Owned memory excludes CUDA runtime/driver
and other allocations; whole-process VRAM was not sampled. Caps remain per-context.

Reported upload/compute/download event times (ms) were MI1.41/3763.69/23.68,
MSE1.16/15929.48/18.89 and NGF.89/3695.44/1.97. These scoped counters do not partition
all setup, transfers, synchronization or wall time. Do not derive isolated histogram
or transpose bottleneck costs from aggregate compute, or claim all transfers are
measured. Host support staging and per-metric duplicate storage remain limitations.

All five jobs stop at the iteration cap (31 reported iterations; MI36, MSE35,
NGF34, each anatomical job35 evaluations), **not convergence**. Actual GPU calls
match those evaluation counts. The anatomical pair reports CPU MI/regularization;
no real-image mixed-metric hybrid job was included. Prior short hybrid tests stand.

## Matched anatomical comparison

Both jobs use MI, the same approximate initializer, cached similarity, exact24mm
knots (mesh16×12×9; coefficients19×15×12), sampling, optimizer, bending.05 and bone
labels. Only global rigidity changes0→.1 (bone multipliers10). Approximate fitting
RMS5.45e-14mm over46,656 points in both; the initialization mismatch is resolved.

| Measurement (acetabulum / femur) | Control | Bone rigidity |
| --- | --- | --- |
| Dice | .83662 / .90085 | .83696 / .90560 |
| HD95 mm | 6.708 / 4.243 | 6.000 / 4.243 |
| ASSD mm | 2.328 / 1.743 | 2.332 / 1.672 |
| Mean Green strain Frobenius norm | .42085 / .47371 | .37911 / .38007 |
| Strain95th percentile | .69603 / .89568 | .59573 / .62880 |
| Median bone Jacobian | .55288 / .60076 | .57471 / .60885 |
| Bone fraction J<.3 | 7.055% / 5.706% | 5.435% / 5.982% |
| Bone folding | 0 / 0 | 0 / 0 |
| Whole-crop folding | 2.9623% | 3.0030% |
| Minimum domain Jacobian | −1.3532 | −1.4705 |
| Registration s | 313.76 | 298.84 |
| Worker RSS MiB | 423.87 | 423.93 |

Mean strain falls9.9%/19.8%, with modest overlap benefit. However femur J<.3
increases, acetabulum ASSD slightly worsens and whole-domain folding increases.
Compression remains substantial in both bones. This configuration is **not an
anatomical-quality PASS**, nor evidence that the prior enforces rigid bones.
The finite-strain penalty allows rigid rotation/translation (validated separately);
it is a soft penalty and does not ensure rigidity or injectivity. No parameter
search or default strength changes are warranted from this single comparison.

Strain evaluates the total physical transformation, including absorbed similarity
scale, with central differences. Jacobians cover437,400 cropped3mm voxel centers;
no continuous-domain topology claim. Labels enter the prior/ROI, so Dice is not
independent validation. There are no landmarks or known real-image mapping ground
truth. No backward transform was requested, so inverse consistency is **unmeasured**.
The compact regularizer reserves156MiB in each anatomical job; the former failed
case supplied no matched working old-cache RSS/runtime baseline. Do not attribute
a measured speedup or symmetric RAM reduction to this result. Regularization is
still a practical runtime bottleneck (~5min for these capped CPU jobs).

## Gate decision and next action

- Cache/budget robustness: PASS for the three selected CUDA cases.
- MI/MSE final mapping parity: PASS on this comparison.
- NGF final mapping parity: FAIL, unresolved; release-blocking for nonexperimental
  CUDA NGF acceptance, not a reason to alter frozen v2.0.
- Memory efficiency and absolute deformation quality: FAIL / improvement required.
- Corrected anatomical initialization: PASS; tissue-prior efficacy is limited.
- Real-image symmetric/SVF: not retested; prior21.08% folding/38.27mm round-trip
  and SVF guard rejection remain unresolved. The guard stays enabled.

Stop for owner review of these partial results. No implicit acceptance, new patient
runs, optimization campaign or automatic GPU preference. Further spatial
regularization work needs the next gate authorized; SVF/consistency acceleration
must not bypass unresolved correctness/resource checks. Debugging/calibration
remain future milestones. No merge/tag/publication.
