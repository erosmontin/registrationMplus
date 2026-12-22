# Computational owner validation: scoped partial pass

The owner completed `v21-compute-history-01`, using frozen implementation commit
`30e2156`. All six processes exited zero, without timeouts; all 26 immutable file
hashes match. This review reads saved results only. No registration or numerical
test was repeated. The pinned inputs remain the existing 16-cubed known-flow phantom.

| Configuration | Mapping RMS mm | Sampled Jacobian range | Folds | Registration + QC + final warp, s | Process wall, s | Peak RSS MiB |
|---|---:|---:|---:|---:|---:|---:|
| Reference | 0.555225 | 0.790966–1.200729 | 0 | 0.4823 | 0.9717 | 156.53 |
| Monitoring | 0.555225 | 0.790966–1.200729 | 0 | 0.4894 | 0.9093 | 156.40 |
| Motion-stop option | 0.555225 | 0.790966–1.200729 | 0 | 0.4849 | 0.8740 | 156.28 |
| Anatomical sampling, CPU | 0.493406 | 0.895041–1.161107 | 0 | 0.5721 | 1.0072 | 156.43 |
| History/offline rendering | 0.555225 | 0.790966–1.200729 | 0 | 0.5124 | 1.3008 | 168.80 |
| Anatomical sampling, hybrid | 0.493406 | 0.895041–1.161107 | 0 | 0.7620 | 1.1777 | 218.79 |

Process wall includes interpreter startup and postprocessing, including offline
rendering for the history job. Worker RSS excludes the renderer subprocess. These
are single executions; differences are not statistically established speedups.

Monitoring, motion-stop-option and history maps equal the reference exactly on the
common evaluation grid. Their per-level evaluation counts also match (12 and 15).
Monitoring costs about 7 ms more native registration/QC/final-warp time in this pair;
process startup variation is larger. Accept scoped trajectory preservation.

Anatomical sampling changes the objective. Its independent known-flow mapping RMS
improves 11.1%, with lower domain mean strain (0.08286 -> 0.06294) and a narrower
positive sampled Jacobian range. Native registration/QC/final warp takes 18.6% longer
than the reference; process wall takes 3.7% longer. This is a small-phantom recovery
result, not a general speedup or acceptance for automatic selection.

Both guidance-label Dice scores remain 0.925926 and 0.900000 in every job. HD95 is
2 mm; ASSD is 0.3333 and 0.4 mm. These labels contribute to the objective, so their
scores are not independent accuracy. All jobs pass their configured quality checks;
those criteria are permissive beyond the explicit zero-fold requirement. Jacobians
sample voxel centers, not every physical point. No global topology claim follows.

Actual hybrid placement is CUDA MI/MSE B-spline/interpolation/histogram/sparse work
on the Quadro M1200, with CPU labels, preprocessing and spatial regularization.
CPU/hybrid mapping maximum difference is 9.15e-12 mm (RMS 4.87e-12 mm). Accept this
new-policy mapping parity. Hybrid registration/QC/final warp is 33.2% slower than its
CPU counterpart, and process wall is 16.9% slower. RSS rises 39.9%. Maximum reported
per-level owned CUDA buffers are 640436 bytes; sampled process VRAM is 29 MiB, a
lower bound rather than exact peak. Performance/memory preference fails here;
retain conservative automatic CPU placement.

All levels reach the configured iteration cap, reporting native text
`Too many iterations. Iterations = 11` and `Failed user requeset`. This combination
is the existing native user/cap termination path, not proof of a line-search failure
or convergence. Monitoring records 11 accepted events at each of two levels. The
motion threshold never triggers: this batch cannot validate recovery after actual
early termination. Existing short mechanical stopping tests remain separate evidence.
No thresholds/defaults were retuned and no further runs are requested to hide caps.

History is completed, with 354948 artifact bytes and 18 GIF frames. Native active
capture reports 32.6 ms; full registration/QC/final-warp overhead against reference
is about 30.1 ms in this noisy single pair. Offline BMP rendering takes 0.178 s;
there is no rendering error. History/BMP/GIF functionality passes at this scope.

No new registration correctness blocker is demonstrated by this batch. Hybrid
performance/memory and untriggered stopping remain limitations; automatic promotion
is unjustified. Stable v2.1 still requires the newly prioritized ROI-first automatic
workflow/calibration/fallback integration and final owner validation. This review
does not complete the other two frozen corrective/optimizer protocols or full
current-source package/suite gates, and does not authorize a merge/tag/publication.

Full-precision numbers and source-result fingerprints are in
[the structured review](validation/v21_compute_history_owner_review.json). Original
owner artifacts remain under `/data/PROJECTS/mplus-regression/runs/handoffs/v21-compute-history-01`.
