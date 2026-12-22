# Full-resolution Dixon anatomical comparison: owner review

The four jobs in `v21-dixon-anatomical-final-01` completed; all 21 frozen
inputs/artifact hashes match commit `75ce82b`. This is a **partial pass**: quality
checks and rollback operated as configured, but no run returned an accepted
B-spline transformation. The batch does not demonstrate successful deformable
registration on this pair. No registration was repeated for this review.

| Configuration | Returned state | Dice acetabulum / femur | ASSD mm acetabulum / femur | HD95 mm acetabulum / femur | Min Jacobian / fold fraction | Registration s | Peak RSS MiB |
|---|---|---|---|---|---|---:|---:|
| Image initialization | similarity | 0.462 / 0.234 | 5.98 / 13.05 | 15.68 / 35.74 | 0.694 / 0 | 581.1 | 5,083 |
| ROI initialization | similarity | 0.463 / 0.232 | 5.97 / 13.04 | 15.68 / 35.76 | 0.695 / 0 | 636.4 | 5,277 |
| ROI-guided | rigid initializer | 0.498 / 0.539 | 6.00 / 7.16 | 17.92 / 23.00 | ~1 / 0 | 120.3 | 2,377 |
| Automatic ROI | rigid initializer | 0.498 / 0.539 | 6.00 / 7.16 | 17.92 / 23.00 | ~1 / 0 | 92.1 | 845 parent only |

Evaluation uses the original fixed image grid, 16,384,000 Jacobian samples, with
no nonfinite values. Both ROI-guided cases use those same labels for guidance;
their Dice and surface values are not independent accuracy. There is no known
real-image correspondence error. Sampled positive Jacobians are not a proof of
continuous topology. Surface distances remain substantial and no universal
clinical acceptance threshold is implied.

Image and ROI initialization both accepted their similarity stage and rejected the
subsequent three-level B-spline. Sampled domain folding for the **rejected** states
was 1.6855% and 1.6484%, respectively. Each returned its similarity transform;
the reported zero folding describes the returned state, not the attempted
B-spline. Returned determinants near 0.694 indicate approximately 30.6% local
volume reduction from similarity scaling. This is a global scale change, not a
rigid-bone-preserving result; these two configurations did not enable tissue
criteria. B-spline levels all reached their 30-iteration limits (reported 31 by
the inherited optimizer), so they did not establish convergence. Their initial
similarity coarse levels hit the 50-iteration cap; later levels stopped on minimum
step.

ROI-guided initialization selected bounded ROI-distance rigid alignment. Similarity
reduced guide Dice from 0.498/0.539 to 0.466/0.235 and was rejected by the optional
best-ROI-score safeguard. Registration stopped before the B-spline stage. Automatic
calibration similarly rolled all three candidate attempts back to the ROI initializer;
all three were accepted as fallback maps. Scores were 0.479298 for the selected MI
screen, 0.479211 for NC and 0.476586 for the refinement. Selection obeyed the
recorded ranking; it selected among three equivalent returned initializers rather
than establishing a better optimized configuration. Four physical probes of the
saved ROI-guided and selected automatic maps match exactly; their full-grid metrics
also match. Lower runtime follows from early rollback and the selected coarse
probe, not demonstrated GPU acceleration or a faster matched deformable result.

The previous residual/regularization incompatibility did not recur, but all
automatic similarity stages rolled back before B-spline evaluation. The prior
small scaled-similarity test therefore remains the only targeted verification of
that fix; this patient batch does not validate the repaired path end to end.

Wall times including startup, QC, final warp and recording were 660.2, 706.3,
181.5 and 148.7 seconds, respectively. `registration_seconds` for automatic
includes its three calibration probes; it is not comparable to one direct optimizer
run. Direct RSS values cover each process including evaluation. The automatic 845 MiB
value is parent RSS and excludes isolated calibration workers; sampled worker
peaks were about 1,038, 1,037 and 1,391 MiB, excluding the parent and not a
concurrent aggregate. Its 27 MiB sampled GPU allocation is a process-level lower
bound; candidate execution reports show CPU MI/NC and do not support a GPU speed
claim. Missing VRAM values are unavailable, not zero.

The three direct jobs produced offline animations (32, 34 and 32 frames); the
automatic job produced a fixed/selected-warp blink, not optimizer history. See
[comparison.csv](/data/PROJECTS/mplus-regression/runs/handoffs/v21-dixon-anatomical-final-01/comparison.csv),
[structured results](/data/PROJECTS/mplus-regression/runs/handoffs/v21-dixon-anatomical-final-01/comparison.json)
and per-job logs/history in that directory. No patient images are committed.

Release readiness remains blocked on a decision about useful, anatomically
acceptable real-image deformable output or a clearly limited release scope, and
on owner final installed-build/package/interface validation. The previous 2.5 mm
Dixon run used different geometry, initialization, metrics and quality policy;
its higher Dice with folding is contextual evidence, not a matched quality or
runtime comparison. Do not loosen thresholds or rerun a tuning matrix to change
this conclusion. Existing derivative approximations, CUDA NGF, partial GPU
coverage and SVF limitations remain documented. Owner approval is still required
before merge, tag or publication.
