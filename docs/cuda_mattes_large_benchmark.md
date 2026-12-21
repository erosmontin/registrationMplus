# Owner-run larger-image MI/NMI benchmark

Prepared, **not executed locally**. No modern GPU compatibility or speed claim.
This standalone runner samples the existing analytic invertible flow at one
chosen size in the same [-15,15]³ mm physical field of view. It compares explicit
CPU and CUDA with identical MI/NMI weights, seed42, one CPU thread, sampling0.25,
64 bins, exact12mm B-spline grid, 40 iterations/80 evaluations. It does not tune
parameters, sweep sizes or use patients. Mean/p95 mapping error and Jacobians use
the same off-lattice physical evaluation region as the small phantom.

Install/build for the allocated GPU with a supported CUDA toolkit and explicit
`CMAKE_CUDA_ARCHITECTURES`. The only tested combination remains CUDA12.6.85 /
M1200 compute5.0 / ITK5.4.8. `CUDA_VISIBLE_DEVICES` set by the scheduler determines
visible devices; `--device` indexes that visible set. Choose host/GPU resources
from the printed estimate and retain headroom. The estimate excludes driver
memory and temporary host support caches, which can be several times device
buffers. Size128 typically calls for a modern GPU with ample headroom and at
least16GiB host allocation; this is planning advice, not a verified peak bound.
Size256 needs substantially more memory and may exceed the default per-metric cap.

```bash
export PYTHONPATH=/absolute/cuda-build/python
PY=/absolute/environment/bin/python
# Plan only: no image allocation, GPU initialization or registration.
"$PY" examples/validation/cuda_mattes_large_benchmark.py \
  --size 128 --metric both --memory-limit-mb 1024 \
  --output /absolute/new-results
# Owner executes later on allocated hardware; fresh directory, at most3 repeats.
"$PY" examples/validation/cuda_mattes_large_benchmark.py \
  --size 128 --metric both --memory-limit-mb 1024 \
  --output /absolute/new-results --repetitions 3 --execute
```

Select one of `mi`, `nmi`, `both` for a single job, not an automated benchmark
matrix. Output contains configurations, GPU inventory/free VRAM/driver, visible
devices, source/native fingerprints, per-worker logs/transforms/QC/runtime/RSS,
sampled process VRAM (lower bound), exact owned device peaks and phase totals.
Whole registration includes context/setup/optimization; warp and whole-process
times are separate. Numerical parity and absolute recovery/topology are reported
separately; optimizer caps are not convergence. Aggregate GPU compute timing
still does not isolate individual histogram/transpose kernels or synchronization.
A successful numerical runner exit is not an acceleration or memory PASS.

A failed/partial job leaves completed worker artifacts. Inspect them before any
explicit retry; the runner refuses to overwrite an existing directory. The owner
should keep this source/build immutable for the outstanding run. Submit using
your site's resource/time/account requirements; the local small-job Slurm example
can guide environment setup but does not reserve resources for this larger job.
