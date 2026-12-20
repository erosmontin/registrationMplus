# v2.0 release candidate preparation

Milestone 09 is accepted by the owner. Milestone 10 is split into sequential
10.1/10.2/10.3 commits with bounded native and synthetic evidence in
[milestone10.md](milestone10.md). This document prepares milestone 11; it does
not authorize or claim completion of that release gate. No tag, merge, push,
publication, patient registration, CUDA validation or full benchmark is included.
The development version remains `2.0.0.dev0` until the release gate is approved.

## Candidate scope and review

- ITK 5.4.8 CPU baseline; preserve immutable ITK4/1.3 reference.
- Existing CLI/JSON version 1, C++ package, optional Nanobind and optional Pyable.
- Historical combined metrics, independent derivative weights, sampling, ROI,
  multilevel/multistage B-splines, exact/legacy grid geometry and initializers.
- Optional fixed-space scalar/tissue bending and finite-strain rigidity.
- Independent forward/backward maps, analytic/numerical inverse tools,
  composition, fields, physical Jacobian maps and round-trip errors.
- Optional joint B-spline/SVF inverse consistency, and stationary velocity
  integration with actual discrete derivatives and sampled topology checks.

Supported-combination limitations are in [SVF documentation](diffeomorphic_registration.md)
and [milestone10.md](milestone10.md). Review especially CPU-only SVF, dense
integration memory, generic-metric Jacobian cost, one final SVF stage,
single-stage symmetric plans, finite-field support and sampled topology.
There is no global diffeomorphism proof or clinical validation claim.

## Reproducible local checks

Use the existing able environment and the separate ITK5 build. The candidate
report records GCC/ITK versions, build flags, hashes, one-thread seed-42 synthetic
configuration, exact evaluation regions, cap/stop reasons and quality. Source
commands supported by this checkout are:

```bash
cmake -S src -B build-itk5 -DCMAKE_BUILD_TYPE=Release
cmake --build build-itk5 -j 3
ctest --test-dir build-itk5 --output-on-failure
PYTHONPATH=/data/PROJECTS/registrationSuite/build-itk5/python:/data/PERSONALPROJECTS/myPackages/pyable \
  MPLCONFIGDIR=/tmp/mplus-mpl /data/softwares/installations/miniconda/envs/able/bin/python \
  -m unittest discover -s /data/PERSONALPROJECTS/myPackages/pyable/tests -p test_mplus_backend.py -v
```

CTest includes installation/package-consumer, legacy/core/CLI parity, metric and
new mathematical checks, and the Python interface suite. Run only checks affected
by subsequent changes during development; repeat the full suite at the release
candidate gate. The synthetic runners in `examples/validation` can reproduce the
single-case comparisons, but their committed evidence should be reused unless
the implementation/configuration changes. Do not turn them into a tuning matrix.

## Owner-approved milestone 11 still required

1. Freeze reviewed candidate commits/builds and dependency/runtime fingerprints.
   Finish dependency/license review, CPU packaging and CI installation checks;
   separately validate optional CUDA supported combinations before claiming them.
2. Review default simple pairwise flows and compatibility with installed Pyable;
   distinguish experimental or bounded combinations in release notes.
3. Use the private benchmark harness and its actual supported commands to prepare
   an immutable asynchronous owner-run batch for FT1025/FT1054 only. Include
   baseline provenance, common evaluation regions, source/build/config/input
   hashes, seeds, resources, stop reasons and predeclared per-case acceptance.
   Do not reuse a historical transform as new deformable-stage evidence.
4. Inspect harness capability before handing over any SVF/symmetric patient job.
   Add and validate missing orchestration against tiny fixtures first; no
   hypothetical `--svf`/release-profile flags are supplied here.
5. Read completed disk artifacts, including failed/retried/skipped cases. Report
   memory, quality and runtime independently; three controlled repeats are
   needed for performance claims. These bounded synthetic results do not certify
   patient, held-out, multimodal or GPU release performance.
6. Obtain owner approval of the concrete release candidate before version/tag,
   merge or publication. Keep all patient-derived files in ignored private runs.

Post-v2 research features (pathology models, learned features, uncertainty, FEM
and longitudinal modeling) remain outside this candidate.
