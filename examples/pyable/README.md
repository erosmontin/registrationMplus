# Original Dixon MRI through Pyable

Install the local Mplus and Pyable wheels first. Use the original scalar Dixon
volumes with their own origins, spacing and directions. Supply a JSON plan;
there is no implicit downsampling, intensity normalization or tissue inference.

```bash
python examples/pyable/register_dixon.py \
  --fixed /path/to/original/fixed/wo.nii \
  --moving /path/to/original/moving/wo.nii \
  --config /path/to/dixon-plan.json --out /path/to/new-output --preflight
# Owner only: remove --preflight to run the registration.
```

The private release handoff materializes the owner's existing Dixon plan and exact
original paths in a separate `dixon/run.sh`. It preserves the supplied parameters
and explicitly records historical B-spline grid geometry. The Oxford benchmark
launcher does not run this example. Existing outputs are never overwritten.

The call is `moving.registerTo(fixed, backend="mplus", config=plan,
return_result=True)`. Outputs include the warped image, forward HDF5 transform,
Jacobian map, resolved plan, optimizer reports, runtime and process peak RSS.
Backward, inverse, velocity and round-trip artifacts are written when the plan
provides them. Round-trip units are mm; unavailable reverse maps stay unavailable.
Full-resolution Jacobian export adds work and memory after the timed registration.
This is an owner-run example, not a completed Dixon validation or clinical result.
