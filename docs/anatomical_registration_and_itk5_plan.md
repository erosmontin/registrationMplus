# Anatomical registration, usable profiles and ITK 5 integration

Updated 2026-12-27. Owner requested an expert configuration layer, guided tasks,
piecewise/local rigidity, articulated and polyrigid/polyaffine models, stopping
policies and data-based release acceptance. These are requested development
milestones, not implemented or validated capabilities merely because they appear
in a plan. Existing source validation continues independently.

## Decision: keep a scalar combined objective

`itk::MultipleValuedNonLinearOptimizer` takes a `MultipleValuedCostFunction`, whose
output is an array and whose derivative is a two-dimensional array. It is a base
interface, not a turnkey multi-metric algorithm. See the official
[optimizer](https://docs.itk.org/projects/doxygen/en/stable/classitk_1_1MultipleValuedNonLinearOptimizer.html)
and [cost-function](https://docs.itk.org/projects/doxygen/en/stable/classitk_1_1MultipleValuedCostFunction.html)
documentation. The local ITK 5.4.8 headers confirm these contracts.

Our recommended conservative composition is a single objective over the active
transform parameters:

`E(theta) = sum_i w_i M_i(theta) + lambda R(theta) + mu C(theta)`

Here R is deformation regularization and C can represent directional consistency.
In scalar-gradient mode, the derivative must use the same fixed effective weights
as the value. The number of transform parameters can be large without turning the
objective into a vector-valued problem. MI, MSE, Dice and regularization do not
become least-squares residuals just by placing their scores into an array. Squaring
them would change the requested objective. A vector-residual solver may be useful
for a separately specified least-squares problem, but it needs its own residual,
Jacobian and memory contract; a large dense residual-by-parameter Jacobian is not
a prerequisite of our current nonrigid formulation.

The closer maintained ITK class is
[`ObjectToObjectMultiMetricv4`](https://docs.itk.org/projects/doxygen/en/stable/classitk_1_1ObjectToObjectMultiMetricv4.html).
Its documented combination rescales component derivatives by their current norms.
It also distinguishes first-component value from the weighted combined value.
This is a valid design choice, but changes our scalar-gradient contract and is
not a drop-in replacement for a consistent L-BFGS/B line-search objective.

An illustrative mathematical check, independent of v4's descent-direction sign
convention: let M1(t)=t², M2(t)=(t-1)² and both weights=.5. At t=.25, the weighted
objective derivative is -.5. Normalizing the opposing component derivatives before
combining yields zero. Thus the two combination rules can request different
updates even with exact component derivatives. That does not make ITK incorrect;
it means they optimize differently. Mplus already keeps nonconservative direction
combination explicit and restricts its optimizer compatibility.

Recommendation: retain the scalar abstraction and consistent weighted mode for
nonrigid line searches, reuse native ITK components, and report each term separately.
This is an interface/mathematical decision, not proof that every current Mplus
derivative, optimizer trajectory or GPU implementation is more accurate or faster.
Existing approximate-derivative and real-image quality gates remain open. See
[metric/optimizer interoperability](metric_optimizer_interoperability.md).

## One engine with guided and expert interfaces

| Interface | User chooses | System responsibility |
| --- | --- | --- |
| Guided task | Rigid, similarity, deformable, or a supported anatomical workflow; images, optional matching ROIs; time/resources | Resolve a small compatible validated profile set, explain optimizer selection, retain required safeguards, show the full effective JSON |
| Expert configuration | Metrics and weights, transform sequence, optimizer, pyramid, priors, placement, stopping and finite fallback policy | Validate compatibility and required data; execute through the same native engine and preserve full provenance |

These are views over the same resolved configuration, not separate registration
algorithms. Switching to expert mode must preserve the guided settings. Changing
advanced settings creates an explicit expert override rather than silently being
undone by a preset. Python must offer the same ordinary dictionaries, validation,
explanations and reusable result objects as the HTML/CLI workflow.

Do not name a universally "right optimizer". Selection depends on objective
smoothness/derivative contract, transform dimension and bounds, direction mode,
budget and matching evidence. Begin guided choices with accepted profiles; keep
newly exposed optimizer families out of automatic preference until validated.
Rigid/similarity can share compatible controls, but joint symmetric registration
currently needs its supported B-spline/SVF configuration. UI terminology must
distinguish *similarity* (rotation, translation, uniform scale) from *symmetric*
(joint forward/backward optimization).

The shared capability registry must describe combinations and reasons, not just
names: stage/parameter model, scalar or direction derivative contract, optimizer,
bounds, backend, required ROIs, accepted-step hooks and validated scope. Display
actual defaults and units, expected check cost and remaining retry/resource budget.
Unsupported/planned anatomical methods must not appear as working menu choices.

The existing [safeguard policy plan](stage_safeguard_plan.md) supplies acceptance
and recovery semantics. Add stage-specific rules and finite ordered alternatives
only after exact checkpoint restoration passes. Quality rejection, optimizer
failure, budget exhaustion, missing optional guidance and backend setup failure
are distinct events. Changing metric/optimizer restarts a declared attempt; no
stale optimizer history, relaxed acceptance thresholds or dropped required terms.

## Anatomical transformation milestones and reuse

An experimental [ROI surface stage](roi_surface_stage.md) now implements a scoped
initializer/provider using per-label rigid ICP and a global B-spline fit. Tiny
geometric/UI checks pass; optimized native/Python integration is owner-pending.
It does not complete the exact PRR, polyrigid/diffeomorphic or articulated
milestones below, and no patient speed/quality benefit is established.

| Family | Actual model | Reuse first | Acceptance needed |
| --- | --- | --- | --- |
| Piecewise rigid / per-bone registration | One proper rigid map per corresponding segment | Existing native rigid registration and channel masks, ITK 5 mask/image geometry, label statistics and rigid/landmark initialization | Correct segment identity, per-segment recovery, proper rotations, missing/ambiguous-label behavior and an explicit output-map policy |
| Locally rigid, globally deformable | Smooth deformation with rigidity encouraged or enforced in selected regions | Existing spatial rigidity regularization; evaluate elastix rigidity components rather than recreating them | Bone strain and rigid-fit residuals, surrounding-tissue recovery, interfaces/clearance and measured cost; a soft penalty is not exact rigid motion |
| Polyrigid / polyaffine | Spatial combination of local rigid/affine models, preferably through an appropriate velocity formulation | Evaluate Polaffini as an optional provider/initializer before a new native transform implementation | Known independent segment motion, physical conventions, inverse/round-trip error, deformation/clearance and import/replay parity |
| Articulated | Connected segment poses constrained by joint geometry and allowed motion | Reuse rigid primitives; first assess an existing maintained kinematic solver with a compatible contract | Joint-centre/axis/angle constraints, connected-bone clearance and identifiable motion; PRR alone does not enforce joints |

Per-piece maps alone do not define a smooth whole-image map. A CompositeTransform
applies its component maps sequentially; it is not a spatial piece selector.
Naively averaging rotations or displacement fields does not establish rigidity or
invertibility. Output options must state whether the result is a set of local maps,
a spatially selected map with interfaces, or a separately validated global blend.
Any global initializer used in an exactly rigid per-bone result must preserve the
rigid contract; an uncorrected affine/scale initializer cannot silently become
part of a map advertised as rigid.

Start PRR from paired segmentation correspondence, physical support and geometry
checks. Reuse channel masks for segment-specific objectives where compatible,
rather than inventing a second image-registration implementation. Save each
segment's complete map, correspondence, accepted checkpoint and quality. Detect
empty/merged/swapped labels and unreliable rotations. Centroids alone cannot
identify every bone's orientation. Bone guidance scores remain distinct from
independent accuracy.

Current local regularization is an existing starting point, not an implementation
of all three other families. Connected-joint constraints, collision handling and
exact regional rigidity are separate requirements. A smooth SVF blend may alter
interior bone motion unless its construction enforces the intended regional model.

## Package review and source evidence

- [Polaffini](https://github.com/CIG-UCL/polaffini): authors provide segmentation-based
  affine/polyaffine and rigid/polyrigid options using SimpleITK and an SVF framework.
  This is the first provider candidate for a bounded comparison, not accepted
  native functionality. Its [license](https://github.com/CIG-UCL/polaffini/blob/main/LICENSE.md)
  is Apache-2.0. Its [package requirements](https://github.com/CIG-UCL/polaffini/blob/main/pyproject.toml)
  pin older NumPy/SciPy/SimpleITK/nibabel versions. Use a pinned isolated environment
  or process for evaluation; do not downgrade the current validation environment.
- [elastix TransformRigidityPenalty](https://elastix.dev/doxygen/classelastix_1_1TransformRigidityPenalty.html)
  and [DistancePreservingRigidityPenalty](https://elastix.dev/doxygen/classelastix_1_1DistancePreservingRigidityPenalty.html)
  are maintained-library candidates for regional rigidity. The latter explicitly
  uses segmented rigid regions. [ITKElastix](https://github.com/InsightSoftwareConsortium/ITKElastix)
  supplies the ITK/Python integration route; verify the selected binary's enabled
  components and export conventions before offering an option.
- [Piecewise Rigid Multimodal Spine Registration](https://link.springer.com/chapter/10.1007/3-540-32137-3_43):
  the accessible abstract uses vertebral segmentation and interpolation into
  surrounding tissue. Useful problem reference, not verified reusable source.
- [Fujiwara et al., locally rigid surface registration](https://vision.ist.i.kyoto-u.ac.jp/pubs/KFujiwara_ICCV11.pdf):
  dual-grid/SDF surface registration; adaptation to full volumetric multimodal
  images would require its own method and validation, not a direct alias.
- The supplied bioRxiv identifier corresponds to NoRMCorre. The
  [authors' implementation](https://github.com/flatironinstitute/NoRMCorre)
  uses patch translations for calcium-imaging motion correction. It is not a
  six-DOF per-bone articulated hip-registration implementation.
- The AAPM DOI page and IEEE page did not expose readable source in this review.
  The ResearchGate link exposed 2-D conference-paper metadata. Do not base a new
  implementation or performance claim on those inaccessible/unreviewed details.

No turnkey PRR/polyrigid/articulated implementation was found by the focused name
search of this checkout's local ITK 5.4.8 sources. This is not a claim that none
exists anywhere. Existing external packages need capability, license/dependency,
reproducibility and geometry review before integration. No package was installed
and no data was sent to an external provider during this review.

Local `able` package metadata: SimpleITK 2.5.5 and SciPy 1.15.3 are installed;
`itk`, `itk-elastix` and `polaffini` Python distributions are absent. Native ITK
5.4.8 is nevertheless available through CMake. Python package presence and native
library availability are separate. The older default Mplus installation remains
distinct from the current isolated validation build.

## ITK 5 engineering rule

Prefer the maintained ITK 5 components and established provider packages. Classes
named `...v4` are part of the modern registration framework available in ITK 5;
the suffix is not evidence that they require installing ITK 4. Current Mplus links
ITK 5.4.8 but its main registration driver still uses the older
`itk::ImageRegistrationMethod`/optimizer interface. Some metrics already adapt v4
components. It would be inaccurate to call that a completed framework migration.

For new providers/adapters, evaluate `ImageRegistrationMethodv4`, appropriate
Optimizerv4 classes, masks/virtual domains, physical parameter-scale estimation,
composite transforms and existing image/transform IO. Preserve scalar-objective
semantics, gradient-versus-descent sign conventions, local/global derivative
sizes, bounds, sparse support and hybrid placement. A thin adapter that preserves
these contracts may still be necessary; avoid rewriting search algorithms,
distance transforms, matrix functions or established geometry routines.

Migration is a separately gated change: keep old validated paths, compare tiny
values/derivatives and map handoff, confirm returned-state/observer semantics and
package parity, then prepare affected-only owner recovery/resource checks. Do not
replace the engine in the middle of a frozen validation run.

## Executable order and release gates

1. Finish the currently running `stage-safeguards-02` handoff without editing its
   fingerprinted source, HTML or validation scripts. At the read-only status check,
   CPU CLI, extension and the first regression targets had built; complete runtime
   results were not yet reviewed. Do not poll or repeat that job from the agent.
   Final source-integrity verification found 250/258 source fingerprints match:
   the eight exceptions below already equal committed HEAD, but differ from the
   saved manifest. This documentation pass changed none of them. Eventual test
   success cannot establish exact-current-source acceptance while this discrepancy
   remains. Preserve all artifacts and reconcile provenance before preparing a
   fresh owner-controlled validation directory; do not overwrite/resume it against
   a changed source manifest or infer which revision each compiled artifact used.
2. Review saved failures/results and fix demonstrated defects first. Then implement
   the thin shared guided/expert registry and finite stage-specific recovery layer;
   reuse the existing calibrator and helpers, not another tuning engine.
3. Implement per-segment rigid output and the local-rigidity workflow, and evaluate
   optional package-based polyrigid initialization on a tiny two-structure phantom.
   Add articulated joint models only with explicit geometry/constraints and a
   tested solver/provider. Expose only actual capabilities in HTML/Python.
4. Extend accepted-step stopping with cached gradient/objective progress and scheduled
   ROI observations under explicit windows/patience/budgets. Stop/advance-level/
   advance-stage are separate actions. Retain final QC. Lyapunov/attractor analyses
   remain report-only research proposals until they outperform simpler baselines;
   no such controller is implemented by this plan.
5. Prepare affected-only owner data runs after the new paths pass tiny tests. Reuse
   the existing Dixon protocol and permitted FT1025/FT1054 scope rather than repeat
   an unchanged campaign. Register only newly affected cases/settings, with fixed
   inputs/configurations, deadlines and source/artifact fingerprints. Do not launch
   a patient batch from the agent merely to populate a release report.
6. Gate every advertised family on useful per-bone and whole-image recovery,
   directional/round-trip behavior, sampled deformation plus regional rigidity and
   clearance measures, honest failure/fallback, full time/RAM/VRAM, matching
   CPU/GPU scope, saved-map replay, final packaging and owner HTML/Python usability.

Feature coverage can define a candidate, not release acceptance. Adding the four
anatomical families does not close the existing real-image fallback-only,
derivative, GPU/package and usability gates. Conversely, an unimplemented family
must not appear as a completed requirement or selectable supported preset.

### Validation fingerprint discrepancy

The saved `build-v21-validation/stage-safeguards-02/manifest.json` differs from
current committed source for:

- `audit_mplus_interfaces.py`
- `mplus_configurator.html`
- `run_safeguard_validation.py`
- `src/core/include/mplus/Config.h`
- `src/core/include/mplus/Registration.h`
- `src/core/include/mplus/Transforms.h`
- `src/test/configurator_browser_test.py`
- `src/test/extended_optimizer_regression.cxx`

All eight working files equal HEAD `764a60d`. This check establishes a provenance
mismatch, not a test failure or proof of the revision used by an existing binary.
No batch status was polled during the final integrity check.
