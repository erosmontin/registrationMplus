# Symmetric/SVF correctness and resource review (v2.1)

The saved real-image symmetric result remains unacceptable: 21.08% sampled folds,
38.3 mm round-trip RMS and about 6.6 GiB peak RAM. No registration was repeated.
It is not an accepted trajectory, and no GPU speed claim applies to it.

The implemented symmetric minimization objective is one half of the sum of the
forward/backward image-plus-prior costs, plus
`weight/2 * (mean_fixed |B(F(x))-x|^2 + mean_moving |F(B(y))-y|^2)`.
Round-trip distances are in physical mm; the squared consistency term has units
mm² before weighting. Each domain is normalized independently by its sample count.
Derivatives include the outer map's spatial Jacobian and both parameter blocks.
Physical bending and finite-strain rigidity are evaluated in each domain, with the
same one-half multiplier as the corresponding image cost. There is no automatic
normalization based on gradient norms. Relative strengths and tissue occupancy
can still permit grossly unacceptable deformation. Matching derivative/value
weights matter; inherited MI/NMI spatial central differences remain approximations.

The existing joint MSE/weighted-prior/consistency derivative test is the correctness
reference; it does not establish exactness of the inherited MI approximation or
validate the failed anatomical trajectory. Initialization absorption requires
`approximate`, or `refine` for a pure B-spline; an upstream similarity cannot silently
be discarded. The earlier B-spline regularizer cache reduction is preserved.

## Compact SVF caches

Two confirmed repeated-storage costs are removed without changing the objective:

- Velocity evaluation formerly stored 64 indices and 64 double weights per node
  (1024 bytes on this 64-bit build). It now stores one support origin and three
  fractional coordinates (32 bytes), plus one shared table of 64 offsets. Cubic
  weights are reconstructed in ITK order, including its upper-boundary ULP rule.
  Forward and transpose accumulation retain coefficient and summation ordering.
- Integrated-field regularization formerly stored 19 complete derivative stencils
  per quadrature sample (1976 payload bytes plus per-vector metadata). It now stores
  a center index and two strengths (24 bytes), and shares a single relative stencil.
  All sample coverage checks, physical spacing/direction factors, neighbor transpose
  contributions and upstream chain rules remain unchanged.

Reported cache bytes include allocated vector capacity, not allocator metadata,
images, optimizer history or transient work. `regularizer_cached_bytes` and
`velocity_cached_bytes` in SVF level reports expose these caches. They are **not**
whole-process peak RAM. The scaling-and-squaring adjoint still retains its dense
integration tape (24 bytes/node per retained field per direction), with additional
image/gradient/optimizer buffers. Full-resolution SVF can still require substantial
RAM; no patient-level memory reduction or practical registration quality is claimed.

The mandatory level/final discrete Jacobian and negative-flow/round-trip guards
remain intact. A smooth stationary velocity is insufficient to guarantee positive
Jacobians after discretization. The saved SVF failure is a guarded rejection, not
permission to remove that guard, increase limits or accelerate that trajectory.
Optional ROI quality checks can reject or explicitly roll back a whole pair; they
do not turn a folded result into a valid deformation or impose an optimizer barrier.
SVF integration, priors and consistency remain CPU implementations. Complete GPU
coverage is not a v2.1 release requirement. Advanced patient-level validation is
deferred to owner-run experiments with immutable settings, not local tuning.


Targeted compact-cache validation (ITK5.4.8, one thread, common small phantom):
velocity native-evaluation error8.81e-16mm; positive/negative integration adjoint FD
error≤1.11e-10; weighted physical prior FD≤8.69e-10; actual integrated joint
image/prior/consistency FD≤2.72e-10; symmetric joint FD≤2.52e-10. Rigid-motion energy
6.15e-32; the deliberately folded smooth velocity is still rejected. All three native
tests and four Python interface tests pass (Python0.415s). New allocated cache sizes
29,024/6,400bytes compare with old logical payloads912,384/247,000bytes on these
fixtures; capacities/metadata differ, so these are not end-to-end peak-RAM ratios.
No registrations or timings repeated. [Structured results](validation/v21_svf_compact.json).
