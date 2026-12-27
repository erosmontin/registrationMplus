# v2.1 release completion review — 2026-12-27

Release acceptance remains open. This stabilization pass fixed confirmed Python
and calibration defects, completed the HTML calibration workflow, and checked an
isolated installation against the current CPU CLI. It preserves the existing
mathematical objectives, explicit registration defaults and recorded owner results.

A subsequent user-authorized stage-safeguard implementation is now pending its
own native rebuild/validation gate. Its browser/helper checks do not extend the
older native evidence below. See [the execution tracker](stage_safeguard_execution.md)
and `docs/validation/v21_stage_safeguards.json` before assessing current-source
release readiness.

The later [optimizer/sequence expansion](optimizer_and_sequence_expansion.md) is
also pending native runtime acceptance. Its updated owner handoff uses the `-02`
output directory; historical checks below do not validate the added algorithms.

The subsequent [anatomical registration plan](anatomical_registration_and_itk5_plan.md)
records the owner's requested guided/expert interfaces and PRR, local-rigidity,
polyrigid/polyaffine and articulated milestones. These remain design/provider
evaluation work; the existing release gates below remain open.

## Current evidence and remaining gates

| Area | Evidence from this pass | Remaining acceptance |
| --- | --- | --- |
| Core numerical correctness | Existing metric/composition/rollback evidence retained; no native numerical algorithm changed | Review unresolved recovery, folding, approximate derivative and optimizer limitations from the existing frozen owner protocols |
| Native/Python/HTML settings | 33 configuration checks pass with all 15 metrics, transform/optimizer families, channel and direction requests, rejection cases, and captured HTML defaults | Current GPU package and final wheel/interface acceptance |
| Python and Pyable | 20 targeted tests pass using an isolated installed CPU package and the matching Pyable source | Final distribution/environment installation review |
| Calibration | Saved-map integrity, explicit ROI requirements, bounded counts, resume and worker watchdog checks pass; one 16³ ROI-plus-channel workflow saved an accepted map and resumed unchanged | Useful real-image outcomes and resource acceptance, reusing existing evidence |
| HTML workflow | 3 browser checks pass for calibration export, quoted commands, expert/automatic separation, parameter controls and debug navigation | Owner usability review of the manual and automatic workflows |
| Measured efficiency | Sparse mapping probes give the same saved values while removing a discarded dense-field export | Whole-workflow timing and memory comparisons on the declared supported hardware |

Configuration parity and tiny identical-image checks are not registration recovery
or clinical accuracy evidence. Existing real-image fallback-only outcomes, CUDA NGF
trajectory failures, slow GD parameter differences, partial GPU coverage, and
sampled rather than guaranteed topology remain explicit limitations. See
[v21 corrective review](v21_corrective_iteration.md),
[anatomical owner review](dixon_anatomical_final_review.md), and
[computational review](computational_owner_review.md).

## Confirmed corrections

- Primary ROI arguments no longer overwrite the in-memory channel arguments before
  the Nanobind call. Secondary channel contributions and provenance remain present.
- `mplus.resolve_config` now accepts and preserves paired ROI paths, matching the
  existing path-loading behavior of `mplus.register`. Explicit `labels=True` keeps
  the existing in-memory-label behavior. Resolution reads no image files.
- Calibration cannot select a quality report without its saved transformation.
  Workers record transform fingerprints; changed accepted artifacts fail recovery
  or selection rather than becoming a successful result.
- Explicit Dice metrics require usable primary guidance. Unused boundary sampling
  settings do not accidentally require ROIs. Fractional candidate/refinement counts
  reject rather than truncate.
- Initializer probes explicitly reject landmark-file initialization they do not
  implement. The existing expert/legacy initialization path remains available.
- Physical metric controls now show the parameters actually consumed by each term.
  Charbonnier smoothing uses `delta`; LNCC/MIND stability uses `epsilon`. Imported
  advanced fields remain in the JSON.
- The HTML exports separate calibration requests and working Linux/WSL commands
  and Python examples. Automatic profiles replace editor stages in that request;
  expert mode retains them. Existing quality thresholds are kept.

Calibration still requires POSIX process control. Native Windows orchestration is
not claimed; use WSL with Linux paths and a Linux installation.

## Measured component change

Previously, candidate QC exported a dense displacement field and kept at most 512
rows. It now evaluates the same flattened reference-grid locations directly,
preserving the previous float-component rounding in saved probes.

One synthetic B-spline observation (56 × 52 × 48 reference):

| Quantity | Previous dense export | Direct probes |
| --- | ---: | ---: |
| Evaluated grid sites | 139,776 | 512 |
| Export and sampling time | 0.08549 s | 0.00139 s |
| Returned NumPy array bytes | 3,354,624 | 12,288 |
| Maximum saved-probe difference | 0 mm | 0 mm |

These are component timings and array sizes, not registration speedups or measured
process-memory reductions. The full native displacement API is retained.

## Reproduce the interface review

The default `able` environment still contains the older installed Mplus/Pyable
packages. The audit initially identified mismatches with the current CLI. A matching
CPU extension was built in `build-v21-python-release-audit`, and its Python component
was installed under `build-v21-validation/release-audit/installed`. This isolated
installation is review evidence; it does not replace the environment's packages or
constitute a final wheel test.

From the repository root, using that installation:

```sh
PYTHONPATH=build-v21-validation/release-audit/installed \
  /data/softwares/installations/miniconda/envs/able/bin/python \
  audit_mplus_interfaces.py \
  --report build-v21-validation/release-audit/interfaces_installed_cpu.json

python3 refresh_mplus_configurator_defaults.py --check
```

The interface audit performs no registrations. Run it with the package intended
for deployment; a stale extension must fail rather than silently omit settings.
For the Pyable checks, the matching source used here was
`/data/PERSONALPROJECTS/myPackages/pyable`; it is separate from the older installed
package.

Local evidence, including native and wrapper fingerprints:

- `build-v21-validation/release-audit/interfaces_installed_cpu.json`
- `build-v21-validation/release-audit/final_python_integration.log`
- `build-v21-validation/release-audit/final_browser.log`
- `build-v21-validation/release-audit/sparse_probe_timing.json`
- `build-v21-validation/release-audit/integrated_calibration/verification.json`
- `build-v21-validation/release-audit/integrated_calibration/replay_verification.json`

The integrated fixture ran before the final resolver-only/unsupported-landmark
checks and retains its exact build/workflow fingerprints. Those later guards have
separate current-source tests. The current installed package also resolves its saved
JSON identically to the CLI and reuses its saved map with zero image difference;
the completed registration was not repeated.

## Release decision

Keep the release on hold until supported image-only and ROI workflows have accepted
recovery/resource evidence and the final matching CPU/GPU wheel/framework installation
review is complete. Reuse the existing frozen protocols and accepted results; do not
restart successful patient registrations or a broad tuning campaign. The HTML/native
visualization owner review also remains part of the final usability gate. No release
approval follows from the passing targeted checks alone.

Structured source/package fingerprints and outcomes are recorded in
[the validation summary](validation/v21_release_completion_audit.json).
