# Oxford FT1025 coarse-map refinement owner review

Reviewed 2026-12-27. The owner completed `oxford-ft1025-02`; no registration or
successful native test was repeated during review. All 304 frozen manifest
entries and all eight completed-job artifact fingerprints match. The two native
regression passes from `-01` remain valid for the identical-source reused build.

All three requested stages were accepted and the returned output is the final
30 mm B-spline, with no fallback. The saved map matches the replayable termination
checkpoint exactly at 27 physical probes. Its RMS map difference from the coarse
initializer is 6.1716 mm at those probes; this is change, not accuracy error.
Nearest-neighbour replay reproduces the saved labels exactly.

| Checkpoint | Label 1 Dice | Label 2 Dice |
| --- | ---: | ---: |
| Frozen coarse input | 0.60914 | 0.66092 |
| Rigid correction | 0.62128 | 0.67487 |
| Similarity correction | 0.63555 | 0.67527 |
| Returned B-spline | 0.66657 | 0.72000 |

The B-spline adds 0.03101/0.04473 Dice beyond the similarity result. Against the
coarse map, final ASSD improves 5.6503 → 4.6527 mm and 7.3226 → 6.0724 mm; HD95
improves 28 → 26 mm and 38 → 35.6651 mm. Guidance labels participate in fitting
and acceptance, so these are not independent accuracy scores. Surface mismatch
remains substantial, and the moving anatomy has incomplete fixed-domain coverage.
The quality policy used permissive default tissue surface/shape/strain bounds;
acceptance here does not establish precise bone rigidity or anatomical accuracy.

The saved-grid Jacobians are all finite, with minimum 0.792546 and zero nonpositive
samples. Native coarse QC has minimum 0.792993, also with zero sampled folding.
These sample different grids and do not establish global invertibility. Per-bone
mean Green-strain norms are 0.08705 and 0.09164; there is no exact rigid-bone model.

Registration plus output writing took 7.6035 seconds; GNU time reported 7.59 seconds
and peak RSS 114,636 KiB (111.95 MiB). CPU only, four requested threads. This is a
single 2 mm workload observation, not a speedup comparison. Linear stages stopped
when the step fell below the minimum. Both B-spline levels hit the native iteration
cap (16 reported iterations with 15 configured); the appended native "Failed user
requeset" text is attached to the cap, not evidence of convergence or a process
failure. No optimization limit was changed for this review.

## Visual review and history limitations

All three native render jobs completed, producing six-panel landscape PNGs.
History is nevertheless `incomplete`: its 16-checkpoint budget omitted ten
intermediate states. There are 28 chronology records and 18 rendered states per
axis; the final termination state is saved and replayable. Missing intermediate
frames must not be presented as continuous complete optimization history.

Native fixed and registered panels share a fixed-derived window. The fixed image's
nonzero 99th percentile is about 14,372, compared with 451 for the registered image;
the latter therefore appears almost black. A supplemental review figure uses
independent, explicitly stated 1st–99th percentile windows for display only. It
shows residual ROI mismatch and missing moving coverage without changing NIfTI
values or registration. Central slices are image-index planes, not canonical
anatomical reorientation.

Open the local report:

`build-v21-validation/oxford-ft1025-02/review/report.html`

The original PNGs, logs, checkpoints and summary remain unchanged. The supplemental
figure is `review/contrast_review.png`. No generated patient images are committed.

## Roadmap disposition

Record a scoped CPU, coarse-map-to-deformable refinement pass on this one 2 mm
Oxford pair. It is a useful improvement beyond the initializer and similarity,
not a fallback-only result. Do not expand it into full-resolution, from-scratch
ROI, independent accuracy, symmetric/CUDA, PRR/articulated or release acceptance.
Preserve the separate `-01` initialization failure and previous provenance issues.

Next affected interface/debug work: expose separate fixed/moving display windows
with honest defaults and improve checkpoint-budget explanations/reservation.
Reuse these saved maps/history for that work; do not rerun this registration to
change visualization. Retain the planned anatomical models, bounded recovery,
package/usability and broader owner quality gates. No threshold tuning or new
patient campaign is authorized merely by this successful process exit.

Structured evidence: `docs/validation/v21_oxford_smoke_owner_review.json`.
