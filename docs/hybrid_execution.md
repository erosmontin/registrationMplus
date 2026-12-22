# Mixed CPU/CUDA objectives (v2.1 development)

The existing CLI, JSON, Nanobind and Pyable interfaces share these settings:

```json
{"backend":"hybrid", "gpu":{"device":0,"memory_limit_mb":256},
 "stages":[{"transform":"bspline","metric":{
   "mi":{"weight":0.7,"sampling":0.25},"mse":{"weight":0.4,"sampling":1},
   "weight_mode":"consistent", "diagnostics":true,
   "backends":{"mi":"cpu","mse":"cuda"}}}]}
```

Use `mplus register FIXED MOVING --config config.json`,
`mplus.register(fixed, moving, config)` or
`moving.registerTo(fixed, backend='mplus', config=config, return_result=True)`
for Pyable Imaginable objects. Device selection is normally one `backend` option;
per-metric `backends` overrides belong to advanced hybrid configuration.

- `cpu`: CPU computations, existing default.
- `cuda`: request supported CUDA components; unsupported operations report CPU.
- `hybrid`: request resident B-spline MSE on CUDA and keep other terms on CPU;
  explicit `metric.backends` entries choose individual CPU/CUDA metrics. Failed
  initialization/capability/memory checks fall back with a reported reason.
- `auto`: CPU pending matching, accepted hardware/workload performance evidence.
  There is no validated automatic classifier/profile loader yet. Previous M1200
  MSE timing does not justify universal GPU preference. MI/NMI failed its local
  speed gate; NGF retains its failed final-mapping gate. Explicit NGF CUDA is
  experimental even when component values/derivatives agree.

CPU and CUDA contribute to the same weighted minimizing objective and parameter
gradient, in physical coordinates and the existing coefficient order. Optimizer
stays on CPU; only coefficients and parameter-gradient/scalar results transfer.
Contexts are per metric, without cross-metric image-buffer sharing or concurrent
reuse of one metric instance. Host reductions and CPU regularization remain.
GPU memory limits are **per context**, not a whole-registration aggregate cap.

`weight_mode:"consistent"` rejects mismatched value/derivative weights and adaptive
merge modes. `independent` preserves historical weights/defaults; `derivative_mode:0`
alone means a linear merge and guarantees consistency only when weights match.
MI/NMI still inherit central physical differences, and float NGF quantization is
retained. Consistent weights are necessary, not proof of exact total derivatives.

Optional diagnostics capture weighted values and raw/effective gradient norms at
the last *joint* value/gradient evaluation, including CPU regularization. They
perform no extra objective evaluations. `at_returned_parameters` says whether that
snapshot equals the returned parameters; a rejected trial can otherwise be last.
They currently cover the standard linear/B-spline and symmetric B-spline drivers;
SVF diagnostic integration is deferred with its correctness gate. Disabled
snapshots do not allocate gradient copies or run extra image operations.

Runtime reports include actual per-component placement, device name, compute
capability, total/free VRAM at context creation and driver/runtime versions.
A runtime free-memory check retains conservative headroom (5% of total VRAM,
bounded64–256MiB) in addition to the configured limit. Kernel-image availability
is checked; out-of-memory and unsupported capabilities are errors or reported
hybrid fallback. No untested-GPU compatibility or speed claim. CUDA architectures
remain configurable through `CMAKE_CUDA_ARCHITECTURES`; CPU-only hybrid uses CPU.


In symmetric B-spline reports, diagnostic terms describe each directional metric
before the driver's one-half factor; inverse-consistency energy is separate in the
pair report. Do not sum one direction's diagnostics and compare it with the joint
symmetric objective. `regularizer_cached_bytes` measures the standard B-spline
basis cache, not all process memory or the separate SVF regularizer.

Optional fixed balancing and per-channel gradient diagnostics share the same scalar
objective on CPU and CUDA; see [RC-O](metric_optimizer_interoperability.md). The
actual M1200 short test covers a CPU physical term/priors plus a CUDA MSE channel,
including nonzero directional differences. This does not qualify every approximate
metric or experimental CUDA NGF trajectory for automatic selection.
