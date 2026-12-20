# Milestone 10 preparation — awaiting owner authorization

Milestone 09 stops at its own gate. Nothing below is implemented by that milestone.
The authoritative sequence remains `mplus-regression/prompts/ROADMAP.md`.

1. Define and expose the direct map `T_fixed_to_moving` and the independently
   estimated reverse map `T_moving_to_fixed`. Keep image resampling and physical
   point mapping conventions explicit. Reversing registration inputs does not
   construct the mathematical inverse of the first estimate. Existing B-splines
   remain supported, without an invertibility guarantee.
2. Establish a small independent evaluation component for both compositions:
   `T_moving_to_fixed(T_fixed_to_moving(x)) - x` on the fixed domain and
   `T_fixed_to_moving(T_moving_to_fixed(y)) - y` on the moving domain. Report errors
   in mm, valid overlap and boundary exclusions. Test unequal image geometries,
   nonzero origins, oblique directions, linear maps and known smooth transforms.
3. Add an explicit SVF transform family using physical mm velocities, a declared
   integration grid, interpolation and boundary policy. Scaling and squaring
   constructs the forward flow and the flow of `-v`; this approximate inverse is
   distinct from independently estimating a reverse velocity. Differentiate the
   actual discrete integration, including interpolation and composition.
4. Add symmetric data terms and optional inverse-consistency penalties using
   their complete composition derivatives. Extend regularization to the new
   representation. Each direction's tissue prior belongs to that direction's
   reference space; do not reuse a fixed-space map as if it were a moving-space
   map. Retained nonrigid upstream maps need the missing full-composition chain
   rule currently rejected by the B-spline regularization implementation.
5. Gate first on identity, translation, finite rigid motion and analytic smooth
   flows: native derivative step sweeps, both composition errors, dense Jacobians,
   integration-step refinement, and independent mapping error. Finite strain is
   not an orientation barrier. Any numerical fold fails a claimed diffeomorphic
   mode; sampled positive Jacobians alone do not prove diffeomorphism.
6. Agree the subsequent registration benchmark budget with the owner before
   patient/full gates. Compare B-spline and SVF using common independent validation
   and explicit stop statuses. Do not imply topology preservation from smoothness
   or model true tissue appearance/disappearance as an invertible deformation.
