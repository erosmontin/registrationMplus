# CUDA NGF (v2.1 development)

`backend: "cuda"` enables the resident NGF path for float 3D images, a cubic
B-spline transform, linear interpolation and built-in NGF kernels. Existing
`ngf_spacing_mm`, noise estimation, evaluator and `ngf_precompute` settings retain
the CPU definitions. [Example](../examples/config/cuda_ngf.json). The CLI and
Pyable consume the same configuration. Execution reports identify the actual path.
`auto` conservatively uses CPU pending evidence for the specific hardware/workload.

Dynamic mode warps scalar intensities, computes physical gradients with clamped
Neumann boundaries, recomputes effective eta from the full warped grid, evaluates
the metric in its existing fixed region, and applies the adjoints of normalization,
automatic effective eta, gradient, interpolation and the local B-spline basis.
Precomputed mode interpolates the native moving NGF and differentiates that vector
interpolation objective; vectors retain the historical non-reoriented semantics.
All five built-in kernels are implemented. Float field rounding and double
reductions follow the CPU reference; parity is numerical rather than bitwise.

Fixed/native NGF construction, automatic noise-coefficient estimation, preprocessing
and initial CPU fields remain on CPU. Images, supports, coefficients and work arrays
then reside on GPU. Per evaluation only coefficients upload and the scalar result /
sparse parameter gradient download. No dense parameter Jacobian or per-evaluation
application allocation. Metric instances own separate contexts and must not be
concurrently evaluated; independent instances have independent streams/resources.
The existing initialization duplicates CPU/device fields and support caches, so
lower peak RAM is **not promised**. Unsupported transforms, reference adjoint,
pixel types or fixed buffers report CPU execution. GPU allocation failures throw
for explicit CUDA; automatic fallback is reported. Changed image/grid data require
reinitialization. Nonzero fixed-buffer starts are unsupported on GPU.

Targeted checks use the existing 16³ flow phantom with oblique direction,
anisotropic spacing and a cropped region, all five kernels and both modes.
Initial maximum absolute value difference 9.40e-10 and gradient difference 5.49e-11.
Directional finite-difference discrepancies at h=.01/.001 mm: dynamic
8.29e-8 / 2.95e-6; precomputed 4.92e-7 / 9.36e-7. Float quantization affects small
steps; parity alone does not prove exact differentiation of rounded arithmetic.
Additional integration, resource and timing results are recorded at the gate.

Validated hardware only: Quadro M1200, compute 5.0, CUDA 12.6, ITK 5.4.8.
No compatibility or acceleration claim for untested GPUs. No patient registration,
parameter search or prolonged local stress test.

## Gate outcome

One paired short registration, identical settings, no tuning or repeats:
registration+warp CPU 1.87058 s, CUDA .770359 s (observed 2.428×), whole process
2.59272 / 1.40950 s. RAM 80.797 / 122.234 MiB (+51.3%); sampled process VRAM
35 MiB lower bound, owned device peak 6.719 MiB. Device upload/compute/download
7.300 / 52.550 / 4.888 ms over 81 evaluations; cold setup and CPU initialization
are included in end-to-end time. These phases do not include all host overhead.

**End-to-end parity FAIL:** maximum mapping difference .0423055 mm exceeds the
predeclared 1e-5 mm threshold; warped-image difference .00585458 exceeds 1e-6.
Do not describe gate21.3 as fully accepted. Both recover better than identity:
mean .464424 / .466425 mm vs .759830 mm, CPU/GPU respectively. Evaluated Jacobian
ranges .834767–1.385348 / .833715–1.383917, no sampled nonpositive/nonfinite values.
Both stop at 81 evaluations, 34 reported iterations, cap rather than convergence.

Without rerunning an optimizer, evaluation at zero and both saved solutions gave
value differences at most 2.016e-9 and gradient differences at most 7.693e-11.
This supports numerical sensitivity of the float NGF objective / line search as
the cause of divergent trajectories, but does not establish a unique cause or
waive the failed mapping gate. No parameter changes were made. Automatic selection
remains CPU; explicit CUDA is experimental pending resolution/review of this limit.
Resource-budget failure/fallback, cache reuse/invalidation, voxel-knot parity,
CPU-only, capped CLI and Pyable composition checks pass. Larger tests were not run.
[Structured evidence](validation/v21_ngf_cuda.json) and original immutable results
`build-v21-validation/ngf-comparison-20261221` retain both successes and failure.
