# Frozen v2 candidate checks — 2026-12-20

Milestone10 owner-accepted; feature freeze. **Release gate INCOMPLETE**, waiting
for the owner-run full benchmark and final distribution approval. No algorithm,
registration objective, optimizer settings or patient protocol changed here.

## Executed checks

Linux x86-64, Xeon E3-1505M v5, GCC13.3, CMake Release, ITK5.4.8, CPU,
Nanobind3.1/Python3.10, NumPy2.2.6, SimpleITK2.5.5. Local native build/install
and platform wheels; no portability or GPU certification.

| Check | Result | Time |
|---|---:|---:|
| Existing native CTest, once | 23/23 | 194.20s |
| Existing harness suite plus new handoff mechanics, once | 50/50 | 108.493s |
| Existing Pyable backend against installed wheels, once | 13/13 | 21.123s |
| Newly added separate Dixon preparation check | 1/1 | 0.192s |
| Native installation and separate CMake consumer | PASS | included in CTest |
| Focused no-OpenMP export consumer configuration | PASS | configure only |
| Mplus/Pyable wheel build and isolated target install | PASS | build logs retained |
| Six example configurations, CLI vs installed Nanobind | identical resolved JSON | no registration |
| Original Dixon headers/config preflight | PASS | no registration |

CTest's `cuda_distance_regression` in this CPU build tests rejection of a CUDA
request; it does not validate a GPU kernel. The harness suite evaluates synthetic
fixtures and dummy subprocesses, not a patient or registration benchmark matrix.
New handoff checks cover snapshot preparation without launching, fingerprint
mismatch refusal, success/failure resume, interrupted evidence and crash recovery.
The later optional Dixon preparation path received its own focused new test;
existing regression suites were not rerun.

Exact commands (repository-relative unless an explicit path is shown):

```bash
cmake -S src -B build-itk5 -DCMAKE_BUILD_TYPE=Release
cmake --build build-itk5 -j 3
cmake --install build-itk5 --prefix "$PWD/build-rc/install"
ctest --test-dir build-itk5 --output-on-failure
# In mplus-regression, using the existing able interpreter:
python -m unittest discover -s tests -v
# In registrationSuite, both packages installed from local wheels into build-rc/site:
PYTHONPATH="$PWD/build-rc/site" MPLCONFIGDIR="$PWD/build-rc/matplotlib" \
  python -m unittest discover \
  -s /data/PERSONALPROJECTS/myPackages/pyable/tests -p test_mplus_backend.py -v
```

Build/install, wheel/ldd and per-suite logs are retained locally in
`build-rc/validation/`. Artifact hashes and precise summary:
[v2_rc_checks.json](v2_rc_checks.json). The native CLI reports `2.0.0.dev0` and
ITK5.4.8. Wheel metadata reports Mplus2.0.0.dev0/Pyable3.1.2; Pyable classifiers
are metadata rather than extras and its wheel excludes top-level tests/examples.
The native installed CLI and isolated Mplus/Pyable package imports were checked.
Source and wheel archive contents were checked for absence of MRI/transform
files. Historical source datasets remain untouched and excluded from packages.
No full general Pyable plotting/mesh/GUI suite was run; the targeted optional
Mplus backend suite is the integration evidence.

## Numerical evidence retained from accepted milestones

No new optimization cycle was run. Same bounded known-flow phantom and common
evaluation region from milestone10:

| Method | Mapping mean F/B (mm) | Independent pair RT RMS F/B (mm) | Wall (s) |
|---|---|---|---:|
| Independent B-spline | 0.62424 / 0.49596 | 0.37429 / 0.36712 | 6.051 |
| Symmetric B-spline | 0.51871 / 0.51607 | 0.003087 / 0.003144 | 8.243 |
| Independent SVF | 0.61890 / 0.49582 | 0.38643 / 0.38028 | 16.451 |

SVF's own negative-flow inverse max RT was0.019215mm; it is distinct from the
independently optimized reverse map. No sampled folds in that common region.
All hit the40-iteration cap; no convergence/speed claim. Native integrated joint
objective FD error was2.72e-10 at h1e-3. These are previous accepted measurements,
not new full-resolution release results. Raw reports and limitations are linked
from [milestone10](../milestone10.md).

## Pending owner gate

Prepared full benchmark: two frozen cases only, original input bytes and full
0.3mm ROI, grids16/8, complete independently executed historical/v2 level1→2
chains. Cached quality and fresh historical performance are separate comparisons.
No trustworthy historical source revision/runtime provenance is invented.
Sampled Jacobians use identical physical points. The compatibility forward-only
pipeline has **unavailable inverse consistency**, explicitly recorded; no extra
reverse patient jobs are scheduled. One observation supplies no speed claim.

No patient registration, CUDA/device validation, container build, hosted CI,
merge, tag or publication was launched. The optional original Dixon run is a
separate owner command. Owner results, license attribution/notice review and
explicit release approval remain required. See [candidate gate](../v2_release_candidate.md).
