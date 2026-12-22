# Optional anatomical histogram sampling

Existing samplers and defaults are unchanged. `sampler: "anatomical"` adds a seeded,
frozen mixture for MI/NMI only:

```json
{"metric":{"sampler":"anatomical","sampler_gradient_fraction":0.25,
 "sampler_boundary_fraction":0.25,"sampler_residual_fraction":0.25,
 "sampler_memory_limit_bytes":268435456}}
```

At each resolution initialization, weights come from the physical-spacing image
gradient magnitude, fixed-label boundaries and absolute intensity residual at the
initial transform. The remainder is uniform over eligible fixed voxels; at least
5% must remain uniform. A component with zero mass transfers its quota to uniform.
Samples are drawn with replacement. MI/NMI have independent deterministic streams.
Points remain fixed through separate value/derivative calls, trial steps and rejected
steps. No optimizer history is reused across a changed sample population.

This is deliberately **biased, uncorrected sampling**, not an equivalent acceleration
of the uniform objective. Residual salience assumes comparable intensities and may
be unsuitable for multimodal pairs. Fixed masks are hard eligibility constraints in
this new mode; legacy samplers retain their existing mask semantics. Boundary sampling
requires corresponding labels supplied through the existing inputs/channel interface.
Boundary detection uses label geometry and physical queries, not matching voxel indices.
Only histogram sampling changes; dense metrics do not gain speed from this setting.

The auxiliary memory budget checks gradient-image and target/index estimates before
allocation. It does not cap total process RAM, ITK filter scratch storage, histogram
PDF derivative arrays or native/GPU support caches. NMI still inherits explicit PDF
derivatives; choosing this sampler does not remove that memory limitation. Actual
allocation failures propagate clearly rather than increasing budgets automatically.
Reports/history expose frozen quotas and index fingerprints. Hardware selection
continues through `backend`, independently of sampling policy.

The 16-cubed short fixture verifies reproducibility, independent streams, uniform
quota, negative/insufficient budget rejection, frozen trials and native fixed-index MI
parity. Value and all derivative entries agree within 1e-12. The directional derivative
error is 0.0318004 for both paths: this is the inherited histogram estimator approximation,
not an exact-derivative acceptance. No new registration-quality or performance claim
is made. Changed-objective recovery, common-grid anatomy checks and CUDA integration
remain owner-validation items. Keep this option outside automatic selection until then.
