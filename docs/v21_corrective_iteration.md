# Final v2.1 corrective iteration — 2026-12-22

Feature development is frozen. This iteration fixes confirmed defects from the
[saved owner gate](v21_owner_validation_review.md); it does not introduce metrics,
optimizers, default retuning, relaxed QC or a parameter search. Frozen v2.0 and all
original owner results are preserved. Only short native synthetic checks were run;
no successful owner registration or patient experiment was repeated.

## GD: a sign defect and an inherited complexity limit

Maintained ITK5.4.8 `GradientDifferenceImageToImageMetric::ComputeMeasure` adds
`variance/(variance+gradient_difference²)`: this is a positive similarity to
**maximize**. The shared registration adapter previously passed its positive value
and derivative to the common minimizer. That actively rewards lower gradient
similarity and is a confirmed objective-orientation defect. `ConfigureMetric` now
negates **both** GD value and derivative weights. Consistent user weights, raw
normalization and optimizer settings are unchanged. This is an explicit scientific
bug fix: GD objective values change sign and are not numerically comparable to old
positive costs. The raw historical `itk::Mplus` class and frozen branches are unchanged.

A three-parameter translation test gives aligned cost−8232 versus−7084.03 at a4mm
mismatch. Its derivative matches component finite differences at the inherited
parameter step0.001. ITK GD itself uses parameter central differences, not an
analytical derivative. One step size for translations in mm and rotations in radians
is an inherited approximation, not a scale-invariant exact derivative.

The saved B-spline case has1536 parameters. Each GD value/gradient call requires
3073 full-image value evaluations, each resampling the image and updating Sobel
filters/ranges. Complexity is O(parameters × image voxels), not sparse B-spline
support complexity. `gd.sampling` does not subsample the maintained GD objective.
Saved coarse/fine levels took324.07/1927.52s; this explains the37.5min runtime.
No new GD algorithm or GPU implementation is introduced in a frozen corrective gate.
The runtime limitation remains explicit; changing sampling alone cannot solve it.

The wrong orientation explains an incentive toward the failed deformation, but
correct sign is not a topology guarantee. Saved42.3% folding is still unacceptable.
Unchanged report-only QC flags that result as rejected while returning the map,
exactly as `reject:false` requests. Rejection/rollback remain opt-in safeguards,
not optimizer barriers. No bending/rigidity weights or thresholds were increased.

## Huber / Charbonnier / MIND: ignored physical overlap inset

The affected saved configurations explicitly request `overlap_padding_mm:2`. Legacy
metrics honored it, but the shared physical sample constructor ignored it. Boundary
samples therefore encountered discontinuous `outside_penalty` jumps during tiny
line-search trials. A synthetic1e-6mm coefficient perturbation produced cost jumps
of0.330053(Huber/Charbonnier) and0.329899(MIND), instead of a local smooth change.

Physical image terms now honor the existing physical inset when `compute_overlap`
is enabled, using `ceil(inset_mm/level_spacing)` fixed-grid cells per side. The sample
set and normalization mass remain fixed throughout optimization; value and gradient
use exactly the same retained sites and weights. New-term stride origins are retained.
Defaults remain0mm: no automatic padding or silent optimization-policy change.
Landmark correspondences are not cropped by image sampling insets.

| Term | Cost jump with configured inset | Nonzero FD error(h=1e-5) | Short-step cost before → after |
|---|---:|---:|---:|
| Huber |2.29e-10|3.63e-15|8.16677e-5 →1.98851e-5|
| Charbonnier |2.29e-10|9.82e-14|8.16326e-5 →1.99202e-5|
| MIND |1.11e-9|3.80e-14|4.58168e-4 →1.97950e-4|

Tests use the existing small analytic phantom with explicitly normalized intensities,
a nonzero0.13mm+sinusoidal coefficient field and three finite-difference step sizes.
Short capped optimizer steps demonstrate descent, not registration recovery. They
end at their deliberately tiny iteration cap, not at a claimed optimum.

Signs, physical parameter ordering, intensity/delta units and fixed-mass averaging
are consistent. Combined MSE/new terms/bending/rigidity FD error is5.40e-11. There is
no evidence here of a common weight-composition or optimizer-scaling defect requiring
global retuning. The ignored margin was shared by CPU new terms, including those in
hybrid objectives. Provenance matters: the two original hybrid profiles had no
explicit inset (default0), so they expose the same boundary pathology but are not
instances of the ignored-setting bug. Their zero-margin behavior is unchanged.

Residual limitations: trilinear interpolation has knots; moving masks and outside
penalties can still create piecewise/discontinuous objectives. Zero-margin or poor-
overlap configurations may still fail. Existing derivative checks are local away
from those transitions; full affected registration recovery awaits the owner batch.
No tolerance, line-search setting, parameter scale or scientific default was changed.

## ROI rollback verification

The extended short native test rejects an anatomically unacceptable later stage,
returns the last accepted mapping exactly at27 physical probes, and rechecks its
ROI quality. Rejected optimizer work and checkpoint decisions remain in the audit;
a run with no acceptable checkpoint throws. Existing negative-Jacobian/strain
checks from the passing suite are retained. This confirms rollback and deformation
rejection separately; it does not turn a sampled QC policy into topology preservation.

## Affected-only owner batch

```sh
/data/PROJECTS/mplus-regression/runs/handoffs/v21-corrective-rc-02/run.sh
```

Prepared only; do not run the original34-case batch again. Seven serial cases:
GD, Huber, Charbonnier, MIND, matched CPU/CUDA hybrid Huber+MSE, and corrected ROI
rollback. The single-metric cases retain their saved settings, including2mm inset.
The two hybrids explicitly set2mm instead of their original0mm as one controlled
boundary diagnostic, not a default change or an unmodified-baseline comparison.
Both old/new configurations are included in comparison reports. The same phantom
and evaluation regions are retained; the ROI second-stage `refine` correction is
explicit. Existing original result/map/config
hashes are recorded as immutable references. No MI/NMI/MSE-only, accepted NGF,
patient or calibration cases are repeated.

Each process has a120s wall budget covering startup, registration and QC. Deadline
checks occur between bounded1s VRAM queries, with up to3s termination grace. GD may time out because its algorithmic complexity
is retained. A timeout is a failed performance gate with missing final quality,
not successful registration or evidence that folding was removed. This keeps a
known37.5min workload from silently dominating the corrective batch. Settings are
not shortened or tuned to produce a pass. Longer GD experiments need separate
explicit owner scope, not repeated automatic retries.

The batch freezes native/Python runtime, configs and inputs. Completed jobs and
recorded timeouts are skipped on resume; interruption terminates the worker process
group. `comparison.json` joins saved old/new mapping error, quality/Dice/surfaces,
Jacobian/folding, stop reasons, runtime and RSS; maps quantify changed trajectories.
`summary.json`, per-job logs/results and VRAM samples remain reviewable. Process
memory samples are lower bounds; native owned counters are not aggregate VRAM caps.
The runner deadline/resumption check uses a short sleeping subprocess, no registration.

Short targeted checks pass. Corrected end-to-end quality/performance is pending
owner execution/review. The old installed wheel predates these fixes; a final
release wheel must be rebuilt from the corrected source after acceptance. Prior CUDA NGF, legacy GD cost, memory and patient-validation
limitations remain. No merge, tag or publication is authorized.
