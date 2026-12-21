# Owner validation after the Dixon robustness corrections

Status: **COMPLETED; PARTIAL PASS / OWNER REVIEW**. See the
[review and unresolved gates](dixon_robustness_review.md). No completed Dixon
registrations were repeated by the agent. Frozen v2.0 remains unchanged.

The prepared batch is
`/data/PROJECTS/mplus-regression/runs/handoffs/v21-dixon-robustness-01`.
Run from any directory with the existing able environment available:

```bash
bash /data/PROJECTS/mplus-regression/runs/handoffs/v21-dixon-robustness-01/run.sh
```

The runner freezes the candidate Python/native package, resolved ELF dependencies,
preprocessed3mm inputs/labels, cached similarity, CPU reference results/transforms,
worker and configurations. Driver/kernel and the able NumPy/SimpleITK environment
remain host dependencies. Hash verification rejects changed inputs; resume uses
the same command and skips all recorded registration results, including failures.
Interrupted/missing QC may resume independently. It never rebuilds a candidate.

Five sequential jobs, one attempt each, timeout1200s/job (not a tuning budget):

- Previously failed CUDA MI, MSE and dynamic NGF: unchanged metrics, initialization,
  exact24mm grid, seeds,2threads,30iterations/60evaluations and256MiB/context cap.
  These cover signed support rejection and dense-cache allocation, without rerunning
  successful CPU registrations or repeating all metric combinations.
- MI approximate control and MI bone rigidity: identical cached similarity,
  `initializer:"approximate"`, MI settings/grid/optimizer and bending.05 in both.
  Only global rigidity differs:0 versus.1, with bone multipliers10 for acetabulum1
  and femur2, background0. The strength is copied from the earlier failed prior
  example; no search. The original benchmark's tissue initialization is also
  corrected locally; it is not a matched comparison against its residual MSE case.

Both bones can move rigidly. The penalty measures strain, not distance to the
original position. Labels enter the prior and ROI crop, so their overlap is not
independent anatomical validation. No landmark ground truth is available.

Each job stores requested/resolved config, argv, execution exit/wall time, native
optimizer reports, initialization fit report, process RSS, actual placement/device
statistics, transform, warped labels, voxel-center Jacobian map and overlap/surface
metrics. `bone_strain.json` adds total-transform Green strain at fixed bone voxel
centers using physical central differences(.01mm), including the absorbed scale.
Native owned-buffer VRAM is reported; whole-process peak VRAM is not measured by
this runner. RSS includes the registration worker's original QC, while strain QC
runs in a separate process. Sampling-positive Jacobians do not prove topology.

Batch `status.json` updates atomically. Completion creates `summary.json`,
`summary.csv`, `report.md` and `comparison.json`; the latter compares the three
CUDA cases with immutable cached CPU references, including512 common physical
points, Dice, domain folds, runtime, RAM and actual placement. A successful process
is **not** a registration-quality PASS: `quality_gate` remains owner review.
Review the MI pair's Dice/HD95/ASSD, bone strain, bone-specific compression/Jacobians
and whole-crop folds together. Do not select a result by Dice alone or hide increased
folding/compression behind an average. Record failures and stopping caps honestly.

Symmetric and SVF registrations are excluded. The existing invalid symmetric result
and rejected SVF trajectory require separate owner review of the documented scaling,
initialization/boundary and resource limitations before any advanced acceleration.
The guard remains intact and now provides determinant/location on rejection.
No parameter tuning, patient run or expensive diagnostic is launched by the agent.

Lightweight integrity/configuration verification, without registration:

```bash
/data/softwares/installations/miniconda/envs/able/bin/python \
  /data/PROJECTS/mplus-regression/runs/handoffs/v21-dixon-robustness-01/runner.py \
  verify --out /data/PROJECTS/mplus-regression/runs/handoffs/v21-dixon-robustness-01
```

Future fresh batches are prepared with
[the standalone generator](../examples/validation/dixon_robustness_handoff.py):

```bash
/data/softwares/installations/miniconda/envs/able/bin/python \
  examples/validation/dixon_robustness_handoff.py prepare \
  --base /data/PROJECTS/mplus-regression/runs/dixon-lowres-01 \
  --native build-v21-gpu/python \
  --harness /data/PROJECTS/mplus-regression/benchmark_dixon_lowres.py \
  --out /data/PROJECTS/mplus-regression/runs/handoffs/NEW_UNIQUE_BATCH
```
