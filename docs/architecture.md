# Architecture, ITK reuse and execution

ITK **5.4.8 / C++17** is the runtime/build baseline. `Config` and the native
resolver validate one ordered pipeline; `Capabilities.h` supplies shared feature
names/scopes/options. CLI, Nanobind, Pyable, HTML templates and calibration use
that implementation. The generated schema aids editors; native preflight owns
geometry/state-dependent constraints. No separate Python registration engine.

Responsibilities remain separate: objective/derivative, maintained ITK optimizer,
execution backend, stage/retry/QC controller, calibration coordinator, immutable
history capture and offline renderer. New strategy and transform helpers are
small headers over existing components. Surface fitting and sparse/CUDA kernels
are specialized evaluators, not alternative pipeline engines.

## ITK decisions

Pinned headers and current upstream documentation were inspected for each affected
primitive; no ITK6 migration or new scientific dependency was introduced.

| Primitive | Reuse / reason |
| --- | --- |
| Transforms/composition/I/O | ITK rigid, similarity, affine, B-spline, composite, displacement and HDF5 factory machinery; explicit physical direction/domain |
| Pyramids/two-scale | Existing ITK smoothing/shrinking and shared channel objective; cache preparation per level, freeze support/weights per attempt |
| Optimizers | Dispatch native ITK implementations; no new multigradient search method |
| ROI/global seed | Existing contours, PointsLocator, LandmarkBasedTransformInitializer; explicit proper rotations and physical correspondences |
| B-spline fitting/regrid | Existing sparse damped coefficient least-squares fitter. ITK field/scattered-data filters have different representations/contracts; no duplicate fitter or coefficient-copy shortcut |
| Convergence | ITK WindowConvergenceMonitoringFunction for separately labeled normalized accepted-value slope; bounded cached observations, reset per level |
| Physical parameter scales | Existing native physical-shift adapter. ITK v4 estimator expects a compatible v4 metric; no incompatible wholesale substitution |
| Standard physical terms | Reuse ITK ANTS neighborhood correlation/joint-histogram MI with explicit approximate-derivative/optimizer scope |
| Shared objectives | Retain conservative weighted-sum composition and compatible custom NGF/label/physical terms, sparse support, exact shared computations |

ITK [ObjectToObjectMultiMetricv4](https://docs.itk.org/projects/doxygen/en/stable/classitk_1_1ObjectToObjectMultiMetricv4.html)
returns the first metric value and combines normalized term gradients. Its weighted
value accessor does not make that gradient a conservative weighted-sum derivative.
It is not a drop-in LBFGSB objective. ITK
[MultiGradientOptimizerv4](https://docs.itk.org/projects/doxygen/en/stable/classitk_1_1MultiGradientOptimizerv4Template.html)
combines separately scaled/learning-rate-adjusted optimizer updates; it requires
shared compatible v4 metric parameters. Adapting all existing sparse/hybrid terms
would add work and lose current shared evaluation contracts without demonstrated
benefit. Keep the smaller composition layer and native optimizer dispatch.
Multiple scalar terms do not require the old vector-valued
`MultipleValuedNonLinearOptimizer` base class.

Additional references: [ITK convergence monitor](https://docs.itk.org/projects/doxygen/en/latest/itkWindowConvergenceMonitoringFunction_8h_source.html),
[physical-shift scales](https://docs.itk.org/projects/doxygen/en/latest/classitk_1_1RegistrationParameterScalesFromPhysicalShift.html),
[field-to-B-spline filter](https://docs.itk.org/projects/doxygen/en/stable/classitk_1_1DisplacementFieldToBSplineImageFilter.html).
The owner-requested experimental recurrence signal uses the existing accepted-step
observer and physical probes. ITK's inspected 5.4.8 window monitor stores scalar
energies and fits their slope; it does not compare physical maps. A bounded helper
adds that comparison without a new optimizer, registration engine or dependency.
It can invoke only existing finite controller actions; automatic DOF/model switching
and true Lyapunov/attractor analysis remain research extensions.
Safe automatic crops, new intensity matching and random multistart are deferred:
no demonstrated remaining bottleneck/recovery need justifies altering domains or
objectives before release. Reuse finite existing anatomical proposals and explicit
preparation. New articulated/polyrigid/Lyapunov research is outside F1–F5.

## CPU, CUDA, hybrid, auto

The CPU owns the parameter-space objective derivative and native optimizer. CUDA
accelerates supported B-spline image/support/label and independent spatial-prior
components; other terms remain CPU and report their actual placement. Explicit
per-component `cuda` in `metric.backends` requires hybrid and real support/build;
it cannot silently fall back. Unspecified hybrid components and automatic policy
can conservatively fall back with diagnostics. Joint/SVF priors remain CPU;
explicit CUDA regularization there rejects. CUDA NGF stays experimental/out of
automatic selection because saved real-image trajectory parity failed.

Native calibration can reserve one matched CPU/GPU or hybrid probe. GPU image
components require cubic B-spline stages; explicit moving-mask and MI-v4 placements
reject. An acceptable
same-configuration CPU reference, physical-map parity and at least 5% measured
total-time improvement are required before selecting that probe. CPU refinement
remains conservative. Finite explicit optimizer/balance/sampling/stop probes use
the same candidate budget instead of creating a Cartesian search. Automatic
profiles exclude experimental sampling/stopping/NGF. No universal MI/GPU preference.

Sparse local B-spline Jacobians and shared evaluation-local support retain their
previous validated numerical meaning. Simultaneous scales reuse the stage's
prepared upstream moving image; extra user channels keep their own image geometry.
Do not share buffers/samples across nonequivalent operators or mutate support inside
line searches. Sequential hybrid is intentional: unmeasured concurrency and
oversubscription are not promoted. No new broad CUDA kernels were added.

`registration.budget` shares cooperative attempt/evaluation/time/sampled RSS limits
across initialization, stages, QC, retries and directions. Metric-call counts do
not count every internal finite-difference/balancing subevaluation separately.
CUDA caps are **per context**, not aggregate process VRAM. History queue/disk caps
are separate. The coordinator's sampled process-group watchdog bounds workers;
setup/cleanup and sampling can overshoot. Neither cooperative checks nor sampled
RSS are hard allocator guarantees. Detailed resource scope must accompany timing.

## Maintainability and repository boundaries

Standalone `3DReg*`, Boost CLI/parser utilities, old Python wrapper, numeric mode
aliases and BMP playback were retired after the tiny native/JSON affine pyramid
check. Old source/report versions remain in Git. Current public entry is `mplus`.
No old development-schema compatibility is promised; explicit scientific choices
such as historical versus exact grid geometry remain documented.

New generated files belong in ignored `workspace/{builds,runs,cache,logs}`.
Existing unique results, input data, historical builds and immutable owner handoffs
stay at their original paths. Private medical jobs stay in `mplus-regression`.
Do not use broad cleanup commands or remove licenses. Application segmentation,
cartilage, cohort shape analysis and radiomics remain outside Mplus.

Physical descriptor methodology: Heinrich et al.,
[MIND (2012)](https://pubmed.ncbi.nlm.nih.gov/22722056/). This implementation uses
six physical neighbor descriptors, not a claim of full MIND-SSC equivalence.
LNCC uses complete physical patches; robust losses/landmarks are original
implementations of their stated objectives. The ITK-backed correlation adapter
uses [ANTSNeighborhoodCorrelationImageToImageMetricv4](https://docs.itk.org/projects/doxygen/en/stable/classitk_1_1ANTSNeighborhoodCorrelationImageToImageMetricv4.html).
Full inherited notices remain in THIRD_PARTY_NOTICES and the vendored licenses.
