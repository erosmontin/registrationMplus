# Configuration and supported strategies

`mplus capabilities` and `mplus.capabilities()` expose one native catalog.
`mplus schema` / `mplus.configuration_schema()` generate editor types/defaults
from native serialization. This is editor guidance, not full contextual
validation: use `mplus config -c FILE` or `mplus.resolve_config(...)`. Unknown and
unsupported explicit keys reject. The HTML embeds generated catalog/defaults;
refresh using `refresh_mplus_configurator_defaults.py --mplus BUILT_CLI`.

## Stages, defaults and coordinates

The pipeline is an ordered `stages` array. Global image-stage `defaults` merge
before explicit stage fields; stage overrides win. Geometric ROI-surface stages
do not inherit image-stage defaults. `preset` expands native stage templates.
All frontends use the same resolver, including `backward_stages`.

```json
{"threads":4,"backend":"cpu",
 "defaults":{"metric":{"derivative_mode":"weighted_sum"}},
 "stages":[{"transform":"rigid"},{"transform":"similarity"},
 {"transform":"bspline","initializer":"approximate",
  "grid":{"spacing_mm":30,"geometry":"exact_spacing"},
  "regularization":{"bending":0.05}}]}
```

Supported transformations: rigid, similarity, positive logarithmic axis scale,
affine, B-spline, stationary-velocity flow (SVF). Linear `compose` handoff
optimizes `upstream(correction(x))`, retaining previous scale/shear; it requires
physical-shift scales. `replace` requires the whole upstream map be representable.
Linear-after-deformation and repeated SVF reject. A joint plan has one compatible
final B-spline or SVF stage per direction, with matching optimizer/level settings.

Forward point mapping is fixed→moving, backward is moving→fixed. ITK resampling
pulls source pixels using a map from output coordinates to source coordinates.
For source points→target points, choose source as fixed/reference and target as
moving, or use the corresponding backward map. Compose means `outer(inner(x))`;
ITK applies the last-added component first. Never invert a general B-spline or
displacement map by negating coefficients. SVF negative-flow integration has a
separate numerical contract.

`registration.bidirectional` requests independent maps; `symmetric` requests
joint maps. Optional inverse consistency uses `inverse_consistency_weight`, or
separate `inverse_consistency_fixed_weight` / `inverse_consistency_moving_weight`
(-1 inherits, 0 disables). Energies are half the weighted mean squared
`B(F(x))-x` in fixed space and `F(B(y))-y` in moving space. Paired acceptance and
rollback remain atomic. Each direction has its own bending/tissue rigidity and
supported folding penalty/QC; forward prior masks are fixed-space, backward masks
moving-space. A correct local rigid correction after upstream scale/shear does
not imply the complete map is rigid.

## Objectives and optimizers

One fixed `weight` controls each scalar term **and its derivative**. Terms omitted
retain their stage defaults (MI weight 1); explicitly set weight 0 to disable.
`derivative_mode: weighted_sum` is the default. `normalized_direction` is a
nonconservative direction heuristic, supported only for independent RSGD without
physical terms/priors. It is not an LBFGS/B line-search derivative. Numeric modes,
separate `derivative` weights, `weight_mode` and legacy reference balancing were
removed. Retired standalone `3DReg*` programs are replaced by `mplus`.

| Metric | Meaning and main restriction |
| --- | --- |
| MI / NMI | Histogram objectives, frozen random/stratified/gradient/anatomical sites; inherited approximate spatial-stencil derivatives |
| MSE | Squared intensity error; analytic interpolation derivative |
| NC | Global normalized correlation; full support, constant moving intensities reject; optional consistent interpolation derivative |
| NGF | Physical gradient fields; inherited discrete approximation; CUDA experimental |
| GD | Gradient difference, corrected minimization sign; central differences cost O(parameters × image), often impractical nonrigid |
| Label distance | Paired signed-distance maps; optional consistent interpolation derivative, per-label weights |
| Soft Dice | Smooth paired-label overlap objective, distinct from hard-Dice QC |
| Huber / Charbonnier | Robust intensity losses; positive intensity-unit delta |
| LNCC / MIND | Physical patches/descriptors; radius/step ≤4; CPU |
| ANTS NC / joint histogram MI | ITK v4 metrics, approximate neighborhood/PDF derivatives; CPU independent non-SVF RSGD only |
| Landmark | Explicit paired points in physical mm; CPU |

The catalog describes sampling and applicable term options. NC/NGF/GD evaluate
full support even if a sampling fraction is supplied in common term settings;
landmarks use explicit points. Label-distance sampling >1 is an absolute sample
count. Anatomical MI/NMI sampling freezes gradient/boundary/residual/uniform quotas
at level initialization, preserves ≥5% uniform coverage, changes the objective
and remains experimental/out of automatic preference. Samples and weights never
change inside line searches. Metric options irrelevant to a physical term reject.

Linear optimizers: RSGD, LBFGS, conjugate gradient, gradient descent, Amoeba,
Powell, FRPR, one-plus-one, SPSA, exhaustive, versor-rigid (rigid only).
Nonrigid: LBFGSB, LBFGS, RSGD. Bounds require LBFGSB. Some native iteration
settings cap function evaluations, not accepted updates. Caps are not convergence.
Optional fixed balancing uses clamped initial gradient-norm factors on both value
and derivative, frozen per level, with near-zero protection; priors are not
reweighted. It does not make approximate derivatives exact.

## Resolution, sampling, channels

`levels` is the normal sequential Gaussian/shrink pyramid. Optional `resolution`
adds **exactly two simultaneous scales** of one physical map inside each level:

```json
{"resolution":{"scales":[
 {"shrink":1,"smoothing_mm":0,"weight":0.5},
 {"shrink":2,"smoothing_mm":1,"weight":0.5}]}}
```

Weights are positive and sum to 1, scales differ. Shrink factors multiply with
the outer level; Gaussian sigmas combine in quadrature. Existing ITK filters
prepare each scale before optimizer trials; labels use nearest-neighbor shrinking.
Priors occur once, not once per scale. Supported scope is independent linear and
B-spline forward/backward weighted sums. Joint/SVF, explicit image channels,
normalized direction and balancing combinations reject. The tiny example was
slower; no default promotion or speed claim. Full-resolution output resamples the
original data once, not successive intermediate images.

Explicit `channels` share the transform but can have independent physical image
geometries, masks, metrics and weights. Spatial weights require compatible
physical metrics; weighted legacy estimators reject. Directional spatial weights
must be supplied appropriately. Sampling selection and resolution are separate.

## Anatomy, recovery and stopping

Automatic ROI-first initialization validates corresponding label IDs, geometry,
nonempty support, equal-label centroids and reliable proper rotations, with a
bounded label-distance refinement. Ambiguous/missing guidance falls back with a
reason; explicit initial maps/strategies take precedence. Integer labels never
infer anatomical identities. `method: roi_surface` provides per-label proper
rigid proposals, a label-balanced global rigid/similarity fit, or a B-spline seed
with exterior anchors. Scope: independent forward CPU only. This is initialization,
not exact piecewise rigidity or a topology guarantee. The opt-in anatomical helper
requires rollback and a shared budget; automatic profiles do not silently select
unvalidated surface seeds.

Global `registration.deformation_quality` and partial stage `quality` overrides
check original-domain sampled Jacobians/strain/coverage, per-label Dice, ASSD/HD95
in mm, volume and rotation-invariant shape. Guidance QC is not independent accuracy.
Reject/rollback returns the exact best acceptable composed map/pair; no qualifying
checkpoint is a clear failure. `continue_after_rejection` is explicit. Independent
multistage paired recovery uses matching named stage-pair checkpoints.

At most four `recovery.retries`: increased sampling, compatible optimizer, physical
step multiplier, grid, bending or rigidity. No threshold relaxation; fresh optimizer
starts from the accepted map. Sampling/grid 0 retain, prior -1 retains. LBFGSB
bounds are not a step size. Image-channel retry alternatives remain unsupported.

Optional accepted-step `convergence` rules: motion, objective, gradient,
oscillation, ROI, `lyapunov` and `recurrence`; all/any, bounded windows/patience/cadence and advance-level,
advance-stage, retry or terminate actions. Reset at objective/level changes.
Supported early hooks: independent RSGD linear/B-spline and LBFGSB B-spline.
Joint/SVF/LBFGS/CG accepted-step control rejects. Missing cached observations stay
unknown; report-only monitoring adds no objective calls. Sparse ROI observations
are explicit budgeted work. The opt-in `lyapunov` rule uses the mean squared
physical probe displacement between accepted steps as a candidate energy; it
requires a previous finite energy, non-increasing energy and RMS motion at or below
`motion_mm`, with the existing minimum-iteration and patience gates. It can be
combined with an objective plateau (`rules: ["lyapunov", "objective"]`,
`combine: "all"`). This is a Lyapunov-inspired heuristic: it does not estimate a
Lyapunov exponent, establish attraction or prove convergence. Caps and this
heuristic are not anatomical success; quality acceptance and rollback still apply.
RSGD does not expose a matching accepted-state objective here; its objective
condition is unknown and cannot fire. Use `rules: ["lyapunov"]` for RSGD,
or select other available conditions; LBFGSB exposes matching accepted values.

Experimental `recurrence` compares the current complete physical map at the fixed
probes with at most `recurrence_window` retained states (default 16, range 2–64).
Only states at least `recurrence_minimum_lag` accepted steps apart are compared
(default 3, range 2–window). A return has probe RMS distance at most
`recurrence_mm` (default 0.05 mm, an experimental threshold). The initial state
participates; missing/nonfinite states break the history. State resets per level
and attempt; no objective calls, parameter-space comparisons or dense recurrence
plot are added. Cost is O(window × probes) per accepted step, with at most
64 × 512 × 3 doubles of retained coordinate payload, plus bounded container and
current-observation storage. Reports include nearest return distance/lag, return
fraction, diagnostic computation time and coordinate payload bound. This timer
excludes probe mapping and other observer work; measure total overhead separately.

Use `rules: ["recurrence", "objective"]`, `combine: "all"` for LBFGSB, retaining
minimum iterations, patience, quality gates and rollback. RSGD's accepted objective
is unavailable; a recurrence-only rule there is exploratory and can stop while
unobserved objective progress continues. No experimental stopping rule enters
automatic selection. A sparse-map return does not establish a strange attractor,
an optimum, safe model change or anatomical accuracy. This implements the existing
finite transition actions, not automatic DOF/model switching. Build the configuration
with Python `mplus.configure_safeguards(..., stopping={"mode": "stability", "rules": ["recurrence"],
"recurrence_window": 16, "recurrence_minimum_lag": 3, "recurrence_mm": 0.05})`;
pass that configuration to Pyable's existing Mplus backend. JSON and the HTML
strategy editor expose the same native fields.
