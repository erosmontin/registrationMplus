# ITK optimizer coverage and repeated stage handoff

Updated 2026-12-27. Implementation added; current native runtime/CPU/GPU acceptance
is pending the owner handoff. Installed older binaries do not gain these options
until rebuilt. Existing explicit defaults and previous evidence are preserved.

## Optimizer coverage

The owner's [ITK 4.0 optimizer group](https://docs.itk.org/projects/doxygen/en/v4.0.0/group__Optimizers.html)
contains algorithms, abstract bases, cost functions, adaptors and solvers requiring
different interfaces. This checkout builds against local ITK 5.4.8. Availability
in ITK does not establish compatibility with this registration objective.

| JSON type | Stage scope in current source | State |
| --- | --- | --- |
| `rsgd` | Linear, B-spline and supported flow paths | Existing |
| `lbfgs` | Linear, B-spline and supported flow paths | Existing |
| `lbfgsb` | B-spline and supported flow paths; coefficient bounds | Existing |
| `conjugate_gradient` | Linear | Existing |
| `gradient_descent` | Linear; fixed learning rate | Added, runtime validation pending |
| `amoeba` | Linear; simplex, restarts disabled | Added, runtime validation pending |
| `powell` | Linear; derivative-free direction search | Added, runtime validation pending |
| `frpr` | Linear; Fletcher–Reeves or Polak–Ribiere | Added, runtime validation pending |
| `one_plus_one` | Linear; private seeded normal generator | Added, runtime validation pending |
| `spsa` | Linear; private seeded perturbation generator | Added, runtime validation pending |
| `exhaustive` | Linear; finite grid rejected before execution if over budget | Added, runtime validation pending |
| `versor_rigid` | Six-parameter rigid transform only | Added, runtime validation pending |

New optimizer families are not enabled for B-spline/SVF/joint optimization or
automatic profile selection. New linear algorithms require physical-shift scales;
each has its own native settings. All optimizer updates remain CPU-side; supported
objective components may execute on CUDA through the existing hybrid placement.
An optimizer choice does not expand metric/backend compatibility. Existing ANTS
neighborhood/joint-histogram and nonconservative-direction restrictions still apply.

Not exposed: Levenberg–Marquardt requires a vector residual/Jacobian contract,
whereas the composed weighted image/prior objective here is scalar. Converting an
arbitrary score into a synthetic residual is not a validated substitute. Cumulative
Gaussian optimization is specialized curve fitting. Quaternion rigid and rotation-only
versor optimizers require different parameterizations than our six-parameter rigid
model. Base classes, cost functions and adaptors are not additional algorithms.
These exclusions must remain explicit instead of becoming misleading menu aliases.

Amoeba does not expose an actual simplex-iteration count through this interface:
`iteration_count_available` is false and the compatibility numeric slot is 0;
the CLI prints unavailable. Amoeba/SPSA `GetValue()` would perform an extra objective
call; the report leaves value unknown rather than evaluating again. Consumers
must inspect `objective_at_returned_parameters`, actual evaluations and stop reasons.
Monitoring for new families remains level-boundary-only; in-loop motion stopping
rejects until their accepted-step contracts are implemented and checked.

Exhaustive search uses integer half-widths `steps`: candidate count is the product
of `2*steps[i]+1`. The entire grid must fit both `iterations` and
`maximum_grid_evaluations`; it is never partially searched without notice. Default
steps vary translation only for rigid/similarity/affine, and three axes for scale.
Explicit step vectors must match active parameter count. The adapter returns the
best grid point, not the last visited point. Other optimizer iteration/evaluation
semantics remain native; caps are not interchangeable or convergence evidence.

## Explicit transformation handoff

For ordinary linear stages, historical `linear_handoff: "replace"` copies the
complete map into the next model and optimizes that model. It still rejects a
scaled/sheared map that a rigid model cannot represent.

New `linear_handoff: "compose"` freezes the accumulated linear map U and optimizes
only a correction C in the selected parameterization:

`T(x) = U(C(x))`

ITK CompositeTransform propagates the physical derivative through U. The result
is collapsed analytically into an affine matrix/offset, without projecting away
scale/shear or repeatedly resampling moving images. The next stage retains that
full map. Composed stages use physical-shift scales; explicit legacy scales reject.
Corrections after an upstream map start at identity about the fixed geometric
centre. First-stage initialization and explicit initial state retain precedence.

`transform: "scale"` is positive independent x/y/z scaling using ITK's logarithmic
scale parameters along physical x/y/z axes, requires compose handoff and defaults to the fixed geometric
centre. Its `identity` initializer uses the origin; `moments` uses fixed image
moments. It does not add rotation or translation. Similarity already provides
uniform scaling together with rotation/translation. General landmark initialization
requires a preceding rigid/similarity/affine stage or supplied initial map.

Linear stages after deformation remain unsupported. SVF remains a single final
stage. A B-spline followed by SVF is supported structurally, but an SVF increment
does not repair folds in an upstream B-spline map. Sampled safeguards are not a
global diffeomorphism proof; upstream inversion can fail explicitly.

## Usable configuration

The HTML transformation picker includes scale. Linear optimizer menus include
the additions; `versor_rigid` is restricted to rigid stages. Relevant optimizer
fields and discrete FRPR/handoff choices are shown, including actual defaults.
The Python helper creates unique stage names and explicit composed corrections:

```python
import mplus

config = mplus.configure_sequence([
    "similarity", "rigid", "similarity", "rigid", "scale", "similarity", "affine",
    {"transform": "bspline", "initializer": "approximate",
     "grid": {"geometry": "exact_spacing", "spacing_mm": 30, "border_knots": 1}},
    {"transform": "svf"},
], config={"registration": {"initialization": {"strategy": "auto"}}}, iterations=8)
config = mplus.configure_safeguards(
    config, checkpoint_scope="stage_pairs", continue_after_rejection=True,
    stopping={"mode": "monitor"},
)
result = mplus.register(fixed, moving, config)
```

This illustrates a manually requested sequence, not an automatically recommended
registration. Explicit stage dictionaries override helper iteration settings.
Review each optimizer's actual budget semantics and returned quality.
[Full example](../examples/config/repeated_linear_svf.json) uses CPU linear/SVF
objectives, CPU MI + CUDA MSE for B-spline, CPU regularization and paired checkpoints.
Replace placeholder image paths; segmentation-based acceptance requires paired
labels and explicit tissue rules. Create the requested output directory before
execution. Example strengths/budgets are illustrative and not patient-validated.

Short stages can increase restart/setup cost and discard optimizer history.
Fewer iterations per stage do not by themselves establish faster or better
registration. Compare total evaluations, setup/QC time, resources and recovery.

## Adaptive stage/variable selection and validation order

1. Establish exact transform carry-over and checkpoint recovery before adding a
   controller. Test noncommuting scale/shear/rotation maps and physical derivatives.
2. Validate each new native adapter on a tiny fixed fixture, including seeded
   replay, unknown-value reporting and exhaustive best-point/budget behavior.
3. Retain explicit finite sequences and native stopping. Extend accepted-step
   hooks only where parameter/value/gradient correspondence is established.
4. Add report-only per-group physical motion and correctly scaled gradient/progress
   observations. A scalar objective plateau alone cannot identify which variable
   group should be optimized next. Keep anatomical acceptance separate.
5. Prototype choosing the next entry from a finite user-declared schedule, with
   minimum progress/window/patience, restart semantics, global budgets and exact
   rollback. Do not silently invent a new transform or relax a required safeguard.
6. Only then investigate Lyapunov/attractor estimates as optional observations.
   Compare against simpler gradient/motion/Dice-change baselines before allowing
   them to stop, switch variable groups or advance pyramid levels. Changing native
   optimizer step sizes/objectives makes standard attractor interpretations
   uncertain; no Lyapunov-driven controller is implemented or validated here.

Owner command (uses new output directory to preserve earlier manifests/results):

```sh
python3 run_safeguard_validation.py --execute --gpu-build build-v21-gpu
```

The updated default is `build-v21-validation/stage-safeguards-02`. It adds
`linear_sequence_regression` and `extended_optimizer_regression`, extended Python
configuration tests, current default snapshots/parity and five browser workflows.
The existing one-pair CPU/hybrid synthetic workflow is unchanged; it does not
validate useful recovery for the long nine-stage example or all optimizer choices.
Prepare additional affected-only owner recovery work only after reviewing this
handoff, without rerunning accepted patient registrations or an exhaustive matrix.

Local evidence: five browser tests pass (3.920 s), helper/runner syntax and plan-only
invocation pass. A registration-path syntax check passed before final refinements;
the later two-file syntax check reached its 30-second cap with no diagnostics and
is not a pass. No native runtime, CUDA, long sequence or patient run was launched.
