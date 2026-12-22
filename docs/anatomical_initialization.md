# ROI-first initialization

Existing explicit registration defaults are unchanged. The shared native registration
path accepts `registration.initialization: "auto"` to select a physical initializer;
`"image"` requests geometry alignment, `"roi"` requires an accepted anatomical
candidate, and the default `"legacy"` retains existing stage initialization.
Explicit initial transforms or landmarks take precedence over automatic selection.

The automatic selector checks nonzero corresponding label IDs, sufficient support
and physical association with each image. It does not assign anatomical meanings to
integer labels. Compatible cropped/different-resolution ROI grids are resampled once
with nearest-neighbor interpolation to their associated image grids. Original
intensity images are not repeatedly resampled by initializer selection.

Per-label centroids contribute equally. Translation is always considered. A maintained
ITK rigid landmark initializer proposes proper rotation only with at least three
noncollinear corresponding centroids; ambiguous principal-axis signs are not guessed.
A bounded rigid probe then reuses the existing signed-distance label metric and native
RSGD with physical-shift scales and consistent interpolation derivatives. Inverse
label-count weights prevent large ROIs dominating the distance objective.

Candidates are compared on the same coarse physical grid using equal-label mean
`Dice - .005*ASSD_mm - .001*HD95_mm`. This is guidance, not independent accuracy.
Default screening requires Dice >= .1, ASSD <= 10 mm, HD95 <= 30 mm, proper rotation
<=45 degrees and maximum sampled physical motion <=200 mm. These are explicit,
permissive initialization heuristics, not clinical criteria. An image-geometry
reference competes with anatomical candidates; a tied acceptable anatomical state
is preferred. Rigid refinement is retained only if it improves the accepted score.

Missing, inconsistent or failed ROI guidance produces an image-based fallback with a
reason. Explicit ROI-only strategy fails if no anatomical candidate is accepted.
Unusable guidance cannot silently disable explicitly requested label metrics or
anatomical quality thresholds: those requests fail clearly. Finer/tissue-specific
acceptance uses the existing registration quality mechanism, separately from coarse
initializer screening. An accepted initializer is a rollback candidate when the
existing quality/rollback policy is enabled.

The optional initialization object exposes `strategy`, `iterations` (default12,
maximum64), `maximum_side` (default48), `minimum_dice`, `maximum_assd_mm`,
`maximum_hd95_mm`, `maximum_motion_mm` and `maximum_rotation_degrees`. Reports contain
attempts, per-label scores, reasons, execution/termination of rigid refinement and
native transform parameters/fixed parameters. Offline history records the selected
complete physical map. CLI, JSON, Nanobind and Pyable share this implementation.
