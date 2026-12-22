# v2.1 owner validation review — 2026-12-22

Corrective follow-up: confirmed GD minimization sign and ignored physical overlap
inset are fixed; short numerical/rollback checks pass. Corrected registrations
remain owner-run. See [final corrective iteration](v21_corrective_iteration.md).

**Partial pass; release quality approval remains open.** Saved immutable artifacts
were verified and reviewed without repeating completed registrations. Frozen source
`e2d3b6f4718ddd67a3ef1e917f9a31a419f7588a`; original directories remain unchanged.

## Build, regression and packaging

- CPU all-target build and CTest:36/36 passed,79.38s.
- CUDA all-target build and CTest:38/38 passed,102.45s, including Python integration.
- Isolated Linux cp310 wheel build, installation and calibration/animation import passed.
- Framework:33/34 original processes succeeded. Process success is not quality acceptance.

## Confirmed fixture correction

`roi_rollback` failed before exercising rollback: its second regularized B-spline
stage retained the default residual initializer. The same-grid stage requires
`initializer:refine` to absorb the previous deformation. The source generator is
corrected; original frozen configs/logs were not modified. One short corrected
phantom check passed in0.452s, rejected the bad stage, retained its optimizer audit,
and explicitly returned the last acceptable checkpoint. No successful case reran.

## Registration and deformation quality

The common24³ physical mapping region has identity RMS0.776848mm. Jacobian/domain
QC uses the same original16³ image grid across cases. Labels are coarse synthetic
regions, not a clinical bone phantom. Dice is quantized at2mm and often unchanged
despite mapping improvement; neither high initial Dice nor QC acceptance proves recovery.

| Case | Reg+QC s | RMS mm | Minimum J | Fold % | RSS MiB | Round trip RMS mm |
|---|---:|---:|---:|---:|---:|---:|
| bspline_mse_cpu | 0.620 | 0.672 | 0.936 | 0.00 | 153.2 | — |
| bspline_mi_cpu | 0.432 | 0.620 | 0.823 | 0.00 | 149.6 | — |
| bspline_nmi_cpu | 1.775 | 0.638 | 0.886 | 0.00 | 197.8 | — |
| bspline_ngf_cpu | 0.342 | 0.555 | 0.955 | 0.00 | 150.0 | — |
| bspline_nc_cpu | 2.399 | 0.526 | 0.956 | 0.00 | 149.6 | — |
| bspline_gd_cpu | 2251.702 | 19.776 | -4.584 | 42.33 | 149.9 | — |
| bspline_huber_cpu | 0.830 | 0.777 | 1.000 | 0.00 | 149.9 | — |
| bspline_charbonnier_cpu | 0.817 | 0.777 | 1.000 | 0.00 | 149.8 | — |
| bspline_lncc_cpu | 1.765 | 0.693 | 0.909 | 0.00 | 149.9 | — |
| bspline_mind_cpu | 0.869 | 0.777 | 1.000 | 0.00 | 149.8 | — |
| bspline_landmark_cpu | 0.139 | 0.505 | 0.933 | 0.00 | 150.1 | — |
| bspline_label_cpu | 1.300 | 0.943 | 0.890 | 0.00 | 149.8 | — |
| bspline_ngf_precomputed_cpu | 0.488 | 0.777 | 1.000 | 0.00 | 150.3 | — |
| bspline_mi_v4_cpu | 1.165 | 0.573 | 0.799 | 0.00 | 244.5 | — |
| tissue_rigidity_cpu | 0.618 | 0.717 | 0.910 | 0.00 | 153.8 | — |
| rigid_mse_cpu | 0.065 | 0.784 | 1.000 | 0.00 | 149.6 | — |
| similarity_mse_cpu | 0.059 | 0.747 | 1.031 | 0.00 | 149.8 | — |
| affine_mse_cpu | 0.071 | 0.734 | 1.012 | 0.00 | 149.7 | — |
| svf_direct | 3.085 | 0.608 | 0.934 | 0.00 | 153.0 | 0.001359 |
| svf_symmetric | 7.834 | 0.554 | 0.966 | 0.00 | 156.2 | 0.000800 |
| bspline_symmetric | 2.092 | 0.610 | 0.977 | 0.00 | 157.8 | 0.006442 |
| bspline_bidirectional_inverse | 3.739 | 0.672 | 0.936 | 0.00 | 153.0 | 0.001037 |
| multi_image | 3.186 | 0.670 | 0.920 | 0.00 | 154.0 | — |
| debug_snapshots | 0.718 | 0.672 | 0.936 | 0.00 | 153.8 | — |
| hybrid_multi_image_cpu | 1.762 | 0.777 | 1.000 | 0.00 | 154.4 | — |
| hybrid_multi_image_cuda | 0.950 | 0.777 | 1.000 | 0.00 | 220.1 | — |
| bspline_ngf_precomputed_cuda | 0.281 | 0.777 | 1.000 | 0.00 | 212.5 | — |
| tissue_rigidity_hybrid | 0.608 | 0.717 | 0.910 | 0.00 | 214.9 | — |
| bspline_mse_cuda | 0.276 | 0.672 | 0.936 | 0.00 | 219.3 | — |
| bspline_mi_cuda | 0.591 | 0.620 | 0.823 | 0.00 | 212.1 | — |
| bspline_nmi_cuda | 1.046 | 0.638 | 0.886 | 0.00 | 211.9 | — |
| bspline_ngf_cuda | 0.243 | 0.555 | 0.955 | 0.00 | 212.3 | — |

Legacy GD is unacceptable:19.776mm mapping RMS,42.334% folds,minimum J−4.584,
zero Dice for both labels, ASSD14.58/10.57mm and HD9518.55/18.33mm. It took
2251.7s (37.53min) and hit iteration caps. Report-only QC correctly reports rejection;
it does not abort when reject=false. This is not evidence of a new CPU regression
without a matched historical GD reference. Do not rerun it or tune it into a pass.
The original framework launcher has no per-job wall deadline; its finite case count
does not imply bounded runtime. Future owner work should explicitly cap costly jobs.

Huber, Charbonnier and MIND each stop abnormally in line search at iteration0
on both levels, retaining essentially identity maps. Hybrid Huber/MSE and precomputed
NGF also show line-search failures. Their numerical component checks remain valid,
but this batch does not validate registration recovery for those modes. Native costs
have piecewise interpolation/mask/support boundaries and explicit outside penalties;
a boundary-related explanation is plausible, not established by these saved results.
No optimizer/default changes or parameter search were made. This acceptance gap
blocks describing these paths as generally validated registration features.

The remaining evaluated maps have zero sampled folds on this fixture. Symmetric
B-spline round trip RMS0.006442mm; direct/symmetric SVF0.001359/0.000800mm.
The paired B-spline value0.001037mm uses its numerical inverse, not its independently
optimized backward map. These results do not waive previous real-image failures.

## CPU/CUDA: parity, speed and memory are separate

| Metric | CPU s | CUDA s | CPU/CUDA ratio | Max map difference mm | CPU/CUDA RSS MiB |
|---|---:|---:|---:|---:|---:|
| mse | 0.620 | 0.276 | 2.25× | 4.51e-14 | 153.2/219.3 |
| mi | 0.432 | 0.591 | 0.73× | 3.82e-11 | 149.6/212.1 |
| nmi | 1.775 | 1.046 | 1.70× | 8.59e-13 | 197.8/211.9 |
| ngf | 0.342 | 0.243 | 1.40× | 1.54e-13 | 150.0/212.3 |

Times include native registration/QC; outer process startup times are retained
separately in structured review. These are single observations, not repeated speed
estimates. MI is slower on CUDA here. GPU process memory sampling was about29–30MiB
for these tiny CUDA cases, a sampled lower bound; host RSS increases substantially.
Memory-efficiency goals remain unmet. Small-fixture NGF parity is excellent but does
not supersede experimental real-image trajectory failures or enable automatic NGF.

## Calibration and debug

The owner ran real calibration workers: four evaluations completed in3.020s total.
All passed configured heuristic QC; CPU/CUDA probe sampled map discrepancy was0.
The selected result is `smooth_screen`, not a full-resolution solution. Fixed-label
Dice remains0.925926/0.900000 for these coarse cases, so this proves workflow execution
and provenance, not improved anatomical accuracy. Advanced clinical calibration and
cross-modality validity remain unproven. Debug maps are bitwise identical to the CPU
control; all8 frames are recorded with termination and no warnings. Saved hybrid
channel/prior map discrepancies are7.80e-14/8.89e-15mm. These establish parity,
not recovery for the essentially stationary hybrid image objective.

## Release disposition

Accept full native builds, CTest, installed wheel, component parity and this small
symmetric/SVF/channel/debug/calibration execution evidence. Accept corrected rollback
fixture execution separately from the original failed handoff. Do not accept GD
quality, new-metric optimizer recovery, universal GPU speed/RAM improvements,
real-image NGF trajectories or advanced patient/multimodal performance.

An unrestricted quality release is not ready. Resolve the new-metric recovery gap
with a short confirmed-defect diagnosis, or obtain an explicit owner decision to keep
those paths experimental in the release scope. No tuning campaign is authorized.
Existing mathematical derivative tests do not establish optimizer recovery; neither
does a successful process status. v2.0 remains preserved. No merge/tag/publication.

Structured per-case quality, Dice/surface statistics, stops, timings and memory:
`/data/PROJECTS/mplus-regression/runs/reviews/v21-framework-rc-01/review.json`.
Raw original logs/results remain under both `runs/handoffs/*-rc-01` directories.
