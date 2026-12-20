# Milestone 09 — anatomy-aware spatial B-spline regularization

Owner accepted milestone 08 on 2026-12-20 with its recorded limitations. Milestone
09 follows the narrower requested scalar/label-prior scope and bounded validation,
which overrides the roadmap's earlier Oxford/selective-refinement gate. No patient
registrations or parameter searches are part of this change.

## Implementation

- Historical grid geometry is still the default. `exact_spacing` explicitly
  separates mesh interval count from cubic coefficient count. Every B-spline
  level reports actual physical spacing, mesh and coefficient dimensions.
- The shared C++ objective adds reference-space weighted bending and finite-strain
  rigidity. Translations and finite rotations have zero penalty; stretching does
  not. Priors are scalar weight images and independent segmentation label maps,
  combined multiplicatively with separate label strengths for each term.
- JSON/CLI, Nanobind and Pyable share this implementation. Both strengths default
  to zero. Arrays retain physical geometry. File and array input conflicts,
  negative/nonfinite weights, insufficient coverage and unsupported composition
  fail explicitly. No tensor, selective parameter activation or FEM solver added.
- Nonrigid upstream transforms must first be absorbed into the optimized spline;
  rigid upstream maps preserve both energies. Adaptive metric derivative scaling
  is incompatible with this additive objective and rejected when enabled.

See [functionality and configuration](spatial_regularization.md) and
[milestone 10 preparation](milestone10_preparation.md).

## Build and validation provenance

Host: Intel Xeon E3-1505M v5 (4 cores/8 threads), 31 GiB RAM; Ubuntu GCC 13.3.0,
Release C++17, ITK 5.4.8, Nanobind, existing `able` Python 3.10 environment.
Registration comparisons are sequential, one native worker, seed 42, one run per
condition. No speedup or repeatability claim is made. Synthetic outputs contain
no patient data.

Commands (from registrationSuite unless otherwise stated):

```bash
cmake -S src -B build-itk5
cmake --build build-itk5 -j 2
cmake --build build-itk5 -j 4  # final dependency rebuild
build-itk5/tests/regularization_regression
ctest --test-dir build-itk5 --output-on-failure
PYTHONPATH=build-itk5/python /data/softwares/installations/miniconda/envs/able/bin/python \
  examples/validation/tissue_phantom.py --output /tmp/mplus-m09-phantom.json
PYTHONPATH=/data/PROJECTS/registrationSuite/build-itk5/python:/data/PERSONALPROJECTS/myPackages/pyable \
  /data/softwares/installations/miniconda/envs/able/bin/python -m unittest discover \
  -s /data/PERSONALPROJECTS/myPackages/pyable/tests -p test_mplus_backend.py -v
```

Native mathematical validation passed: directional central differences at steps
1e-3/1e-4/1e-5 for bending, strain and their weighted sum; maximum absolute error
1.38e-9 (1e-3 step), 1.38e-11 (1e-4), 3.15e-13 (1e-5). Localized
coefficient checks also passed. Independent physical-space
finite-difference energy agrees within the predeclared relative 5e-5 tolerance.
Finite rotation plus translation energy: 9.45e-31. Combined MSE plus regularization
value/derivative paths agree, with central-difference error at most 1.87e-12.
Anisotropic, oblique geometry includes nonzero image origin and region index.
The numerical penalty checks use unequal physical knot spacings; the combined
metric adapter uses the exact-spacing grid.
The 5 mm request gives legacy spacing [7.5, 7, 6.666667] mm, mesh [4, 5, 6];
exact mode gives [5, 5, 5] mm, mesh [6, 7, 8], coefficients [9, 10, 11].

CTest: **18/18 passed**, 144.03 s total (including installed consumer and Python
API with array/file/CLI prior parity). Pyable integration: **10/10 passed**,
16.95 s. The two focused Python interface tests also passed before the full suite.
All requested native/interface checks passed. Phantom optimizer stops are
reported below, separately from the quality acceptance. The first targeted build command could not find the new test
before CMake regeneration; regenerating added the target, after which it built
and passed. This was a build orchestration issue, not a numerical retry.

## One small phantom comparison

24³, 2 mm input; one rigid spherical core (r≤6 mm) and smooth deformable shell.
No patient inputs, noise, parameter search, retries or additional registration
repetitions. Configured 60 L-BFGS-B iterations, 100 evaluations, one level, one
thread, seed 42, exact 8 mm knots, mesh [8,8,8], coefficients [11,11,11]
(3993 parameters). Tissue priors use 1728 fixed samples, 4 mm physical stride.

Independent validation: 32³ off-lattice points in the central 32 mm cube; core
shape/motion on r<5 mm. Jacobians and Hessians use independent physical central
differences (0.05 mm). This defined domain excludes the outer image background;
zero folding here does not establish global invertibility.

| Measurement | Disabled | Tissue-dependent |
|---|---:|---:|
| Mean mapping error (mm) | 2.01095 | 0.80873 |
| p95 mapping error (mm) | 3.91619 | 1.75562 |
| Core mapping error (mm) | 0.58040 | 0.18003 |
| Soft-region mapping error (mm) | 2.03546 | 0.81950 |
| Core mean strain energy density | 0.0517551 | 0.0000152137 |
| Core mean displacement (mm) | 1.57951 | 1.45346 |
| Mean bending density (mm⁻²) | 0.0203051 | 0.000159486 |
| Jacobian min / mean / max | 0.34980 / 1.16994 / 2.57384 | 0.88469 / 0.99077 / 1.06713 |
| Fold fraction | 0 | 0 |
| Full registration wall time (s) | 11.5016 | 11.8568 |
| Native reported time (s) | 11.5000 | 11.8388 |
| Metric evaluations | 63 | 65 |
| Final total objective | 0.0000688931 | 0.0002228472 |
| Final regularization contribution | 0 | 0.0000350441 |
| Process peak RSS (MiB, cumulative) | 83.10 | 84.10 |

Both runs stopped at the iteration limit: ITK reports 61 iterations for the
configured limit of 60 and the literal stop text `Too many iterations. Iterations
= 61 / LBFGSBOptimizer: Failed user requeset`. **Neither run converged.** They are
budget-limited new optimized deformations, with no fallback to an upstream map.
The tissue objective includes its penalty; the two final total objective values
are not directly comparable image similarity scores. The same image MSE is used
in both. Tissue weights and acceptance rules were fixed before the comparison.

All five predeclared quality checks passed: improved core shape, nonzero core
motion, no material mapping degradation, no folds on the validation domain and
new nonzero optimized deformation. The baseline has larger mapping error and
strain despite a lower image-only objective, illustrating the ambiguity of
image-only optimization on this toy anatomy. No speed/variability or calibrated
mechanical-property claim follows from one run per condition. RSS is a shared
process high-water mark, not isolated per-condition memory.

[Raw synthetic measurements and resolved configurations](validation/milestone09_phantom.json)
include input/script/native-module hashes and exact optimizer stop descriptions.
Native-module SHA256:
`1152348880effd2e376a173500a67e56a053c01c0191b1f325d18669f2a351ea`.
Detailed local logs: `/tmp/mplus-m09-ctest.log`, `/tmp/mplus-m09-pyable.log`,
`/tmp/mplus-m09-phantom.log`; CTest raw output remains in
`build-itk5/Testing/Temporary/LastTest.log`.

## Gate and remaining limits

**PASS for the requested bounded milestone 09 gate.** Milestone 08 is accepted.
Code branches: Mplus `v2-integration` (base `5d8a5f6`), Pyable `mplus-integration`
(base `533c408`). The local benchmark checkout has no Git metadata, so its
`prompts/ROADMAP.md` is updated locally; this tracked report records its acceptance
and current scope. No reference branches/data/builds were modified.

Regularization remains off and legacy geometry remains on by default. Penalties
are sampled and serial with approximately 7 KiB stencil storage per sample; thin
tissues require adequate quadrature. Nonrigid upstream composition must be
absorbed first; full composition derivatives, tensor properties, selective control
activation, sliding interfaces and FEM are deferred. No patient/held-out QA was
run under this directive. B-splines and finite-strain penalties do not guarantee
invertibility; convergence and general anatomical performance are not established.

Stop here. Milestone 10 has preparation notes only; direct/reverse registration,
inverse consistency and a true diffeomorphic transform family need separate owner
authorization and their own derivative/integration/topology gates.
