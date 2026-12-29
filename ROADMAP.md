# Mplus v2.1 roadmap

Mplus v2.1 is a development candidate. Its goal is reliable, efficient,
anatomically informed registration with a simple CLI, a shared native core and
Python bindings. Implementation and validation are separate: current package
installation, useful real-image nonrigid recovery and supported GPU behavior
still require a final matched release-candidate review.

## Last scoped feature: optional Polaffini interoperability

**Implementation complete; optional feature frozen.** The additive Python importer
uses existing native displacement/HDF5 I/O, physical Jacobians and the checked
spline fitter; no C++ engine or defaults changed. Tiny upstream translation,
noncommuting affine/SVF composition, inverse, native resampling, format and
zero-step handoff checks pass with pinned optional dependencies. The designated
Dixon pair's two whole-bone labels cannot support the upstream 3-D centroid
triangulation: pinned polyrigid estimation raises `QhullError`. No translation
substitution, artificial labels or QC relaxation is introduced. One private
resumable owner eligibility report pins revision `7364e3b` and manifest
`7b076672f87424d03bb88f6d6223f3227234aa67ea5ef795aa149de62a9aaf7d`;
its 18 frozen file fingerprints and shell syntax verify. No patient registrations are
scheduled or repeated for an inapplicable comparison. This incompatibility is
nonblocking for release. See [support](docs/polaffini.md) and
[focused evidence](docs/validation/v21_polaffini_interop.json).

Public documentation now uses path/case aliases, preserving numerical evidence,
hashes, citations and byte-exact private originals. Dataset-specific preparers
remain privately preserved; frozen jobs are unchanged. Current-tree cleanup does
not erase history. Four tracked medical-image/ROI files still require provenance
and redistribution review before publication; no data/history deletion was made.
See [audit scope](docs/validation/v21_public_documentation_audit.json). Continue
only the remaining CPU/GPU/package/real-image and distribution gates below.

Evaluate [Polaffini](https://github.com/CIG-UCL/polaffini) as an **optional
external initializer** for Mplus, using corresponding ROI labels. This is the
last feature before the v2.1 feature freeze, not a new in-core polyrigid solver.
Existing ROI-surface and B-spline initialization remain available.

1. Inspect Polaffini's actual installed version, dependencies, license,
   transform output format, source/reference roles and physical-space conventions.
   Pin versions for any reproducible comparison. Keep it separate from the
   required Mplus installation and defaults. Do not vendor code, change Mplus
   licenses or add an unconditional dependency.
2. Use a tiny synthetic example with known translation and nonidentity image
   geometry to verify the full **fixed-physical-point to moving-physical-point**
   mapping, including any affine component, transform order, domain, units,
   SimpleITK/ITK coordinate convention and interpolation. Compare physical
   point mappings and image/label resampling against the external tool. Reverse
   only via a supported verified inverse; never negate arbitrary coefficients or
   treat a velocity field as a displacement field. Reject unclear direction,
   unsupported formats, coverage gaps and unacceptable fitting error explicitly.
3. Reuse the existing Mplus external transform I/O and B-spline initializer; if
   direct handoff is unsupported, add only the smallest optional adapter or
   documented conversion that preserves the full composed map. When fitting a
   displacement to a spline lattice, report error on independent physical
   probes and sampled Jacobians; never silently substitute an approximation or
   apply an initial transform twice. Keep the optional dependency boundary and
   clear errors. Do not change existing defaults or quality thresholds.
4. Prepare an immutable, fingerprinted, resumable **owner-run** comparison for
   one existing Dixon pair with femur and acetabulum labels. Compare, where
   compatible saved evidence is available, the existing Mplus ROI-derived
   initialization versus Polaffini polyrigid initialization, then the same
   supported Mplus B-spline refinement. Use the same original images,
   geometry, output domain, budgets, seed, QC and optimizer settings; document
   differing initialization and include initialization plus full-pipeline time.
   Reuse matching completed work; do not repeat patient registration by the
   agent. Report per-label Dice, surface distances, bone strain, sampled
   Jacobian/folds and coverage, convergence/caps, accepted stage versus
   fallback, runtime and memory. Labels used for initialization/refinement are
   guidance, not independent accuracy; sampled positive Jacobians do not prove
   global invertibility. Polyrigid blending and later spline refinement do not
   guarantee exact bone rigidity.
5. Supply a short reproducible Python/CLI example and an explicit support and
   limitation statement. Use one tiny interoperability test and one existing
   affected test for supported map handoff; validate real data through the
   owner-run batch. If interoperability, quality, licensing or performance is
   unsuitable, document it and leave the integration optional/unavailable;
   do not postpone the v2.1 release for a new solver or exhaustive experiments.

## Protected baseline and code-change policy

- Preserve the demonstrated existing registration engine and interfaces:
  transform direction/composition, metrics and derivative semantics, optimizer
  behavior, multiresolution, sampling, anatomical QC/recovery, CPU/CUDA/hybrid
  behavior and offline history. No blanket refactoring, optimizer/metric
  replacement, default changes, deletion or silent configuration retuning to
  accommodate the optional initializer.
- Protect the baseline through **reviewable, isolated changes**, not by
  prohibiting bug fixes. Start from the latest clean source; inspect related
  existing tests and evidence; require a demonstrated need for edits to core
  files. Keep adapter work external or additive where practical. Any necessary
  correction must have a focused regression, document its effect and preserve
  or explicitly evaluate affected prior behavior.
- Compare one representative no-Polaffini native/CLI/Python path against
  matching baseline evidence. Check identity/composition, fixed/moving
  direction, labels, required input validation and absence of a dependency
  when unused. Preserve existing Python/Pyable contracts and supported CPU-only
  builds. Existing approximate gradients, CUDA NGF limitations and bounded
  history gaps must remain disclosed; do not claim global guarantees.
- Never overwrite frozen batches, source snapshots, binaries, original images,
  cached transforms or saved results. Pin each validation to exact source,
  config, input and binary hashes; reuse successful matching results only.
  No merge, tag, publication or default environment change without approval.

## F1–F5 status and release gates

| Area | Implemented / remaining |
| --- | --- |
| F1 — core and interfaces | Shared native engine, configuration/capability registry and ITK-based pipeline implemented. Verify final matching packages and interfaces. |
| F2 — registration and safeguards | Multi-stage, compatible pyramids, ROI initialization and bounded recovery implemented. Establish useful accepted real-image deformation; avoid treating a safe linear fallback as deformable success. |
| F3 — execution | CPU and selective CUDA/hybrid implemented. Validate advertised current-source GPU behavior and memory/time on supported hardware; CUDA NGF remains experimental. |
| F4 — usability | CLI, bindings, calibration, optional history and offline PNG replay implemented. Verify installed wheel/Pyable and document limitations, including possible incomplete history under bounded queue saturation. |
| F5 — release | Reuse matching prior CPU evidence, complete affected CPU/GPU, package and limited real-image gates, review outputs, then request explicit release approval. |

Recent server evidence includes an initial CPU build with 53 of 56 CTest
entries passing and subsequent affected-only test corrections and saved-history
replay checks. These results are source-specific and are **not** a complete
rerun of the originally failing suite or proof for the current branch. A tiny
known-flow image-only phantom improved mapping error and produced an accepted
B-spline checkpoint, but hit optimization limits; ROI-guided acceptance was
not retained in its failed report. Current review details and provenance are in
[validation evidence](docs/validation.md). Review existing owner-run results
before planning any additional work; never infer that a prepared batch was run.

Experimental motion-energy and recurrence controls stay opt-in and do not prove
Lyapunov stability or attractor detection. Their research comparison is separate
from release acceptance and must not expand the required validation matrix.
Full in-core polyaffine/polyrigid/articulated models, distributed optimization,
ITK6 migration and further speculative algorithms remain post-release. The
next scientific direction is longitudinal registration and virtual patients.

## Minimal testing and private artifacts

Use existing tiny deterministic fixtures; target about 30 seconds of local test
execution per affected component and build only necessary targets when practical.
Reuse prior matching evidence and never launch patient registrations, full
cohorts, repeated benchmarks or poll owner jobs. Prepare one bounded owner-run
handoff with exact commands, per-job limits, immutable source/input/config
fingerprints, status, logs and resumable, failure-preserving outputs. Continue
independent work while owner results are pending; do not rerun completed
matching registrations.

Public documentation should describe user workflows, methods, current support,
known limitations and scientifically meaningful aggregate evidence. Keep private
conversation transcripts, agent prompts/chats, local server paths, individual
patient identifiers, patient data and internal handoff instructions out of
tracked user-facing documentation and new commits. Keep detailed operational
notes and handoffs in ignored/private storage. Preserve licenses, attribution,
citations and unique scientific evidence; replace references with sanitized
aggregate descriptions rather than deleting research evidence. Audit existing
tracked docs and examples for accidental disclosure and broken links; prepare a
targeted cleanup without broad deletion or a repository history rewrite.
Removing a file from the current tree does not remove it from Git history; report
any historical exposure separately. Do not commit patient images, transforms,
or identifying logs. Ask the owner before any history rewrite.
