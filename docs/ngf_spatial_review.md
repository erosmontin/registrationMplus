# Completed changed-component owner review

All3 jobs finished; immutable hashes and applicable matched settings verified.
No registrations repeated. Source candidate b0f18cf; v2.0 remains unchanged.
Private evidence: runs/handoffs/v21-ngf-spatial-01 and runs/reviews/v21-ngf-spatial-01
in the testing workspace. Process success is distinct from quality acceptance.

| Component | CPU / candidate registration s | Maximum map difference mm | CPU / candidate RSS MiB | Decision |
| --- | --- | --- | --- | --- |
| Dynamic NGF | 19.549 / 6.284 | 1.38758 (RMS.24155) | 342.1 / 767.2 | Experimental; trajectory parity FAIL |
| MI + CUDA bending control | 313.755 / 86.518 | 7.04e-13 | 423.9 / 499.4 | Implementation accepted |
| MI + CUDA bone rigidity | 298.845 / 77.743 | 1.03e-11 | 423.9 / 499.5 | Implementation accepted |

Common512 physical probes, mapping tolerance1e-5mm. CUDA spatial cases reproduce
Dice/surfaces, bone strain/Jacobians and sampled domain folds; actual execution is
CPU MI + CUDA spatial prior,36 device evaluations including final report query.
Owned peak220.46MiB, within original256MiB/context cap. Observed runtime ratios
3.63×/3.84× compare single runs with cached CPU timing, not controlled repetitions
or general hardware evidence. RAM increases about17.8%; overall memory goal unmet.
GPU compute75.28/66.86s dominates scoped upload/download counters; no isolated
kernel cost attribution. Whole-process VRAM not sampled. Priors remain optional.

Both anatomical configurations remain unacceptable for deformation quality:
2.9623%/3.0030% cropped-domain folding, bone compression as previously reported.
Numerical implementation acceptance does not accept the resulting anatomy. No
parameter retuning or automatic GPU preference follows from these measurements.

NGF precision correction improved the old7.35mm discrepancy but did not resolve it.
Dice acetabulum/femur .849995/.576588, HD95 5.196/27.166mm, domain folds.073845%,
femur folds2.7754%, femur median J.4081. The CPU reference also has poor femur
recovery/folding. Fixed-parameter values/gradients agree extremely closely after
the confirmed dot-product precision fix; that is not proof of an acceptable
optimizer trajectory or a unique cause for the remaining drift. Retain explicit
CUDA NGF as experimental, auto CPU. No further registration/tuning campaign.

All stop at31 reported iterations, not convergence (NGF34 evaluations, spatial
cases35). No inverse consistency measured; no backwards maps requested. These
are cropped3mm voxel-center Jacobians, not a global topology guarantee. Labels
used as priors/ROI do not provide independent validation. Existing MI/MSE/hybrid
successes are preserved; complete GPU acceleration is not required for v2.1.

Proceed with ROI-aware QC/explicit rollback, symmetric/SVF correctness/resources,
adaptive debug visualization, then bounded anatomy-constrained calibration and
RC integration. Unresolved experimental CUDA paths are documented limitations,
not indefinite blocks to this authorized work. No merge/tag/publication.
