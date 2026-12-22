# Affected computational validation handoff

Owner execution has now completed. The [saved-results review](computational_owner_review.md)
records a scoped partial pass, exact monitoring/history mapping parity and a slower,
higher-memory hybrid path. No registrations were repeated. Preparation details
below are historical provenance; do not rerun the completed jobs.


Prepared and hash-verified, not executed: `v21-compute-history-01` (six synthetic jobs,
26 immutable files). Source commit `30e2156`; the pinned plan fingerprint is in
[the structured handoff record](validation/v21_compute_history_handoff.json).
Owner command (resumable; completed jobs retained):

```sh
/data/PROJECTS/mplus-regression/runs/handoffs/v21-compute-history-01/run.sh
```


The two existing frozen protocols remain unchanged and ready for independent owner
execution: `v21-corrective-rc-02` and `v21-metric-optimizer-01`. Neither was rebuilt,
run or polled during this work.

A separate affected-only synthetic protocol is provided by the existing resumable
framework runner. Preparation copies the current native module, CLI, renderer,
libraries, common 16-cubed phantom and immutable resolved configurations. It performs
no registration. Example after building the affected targets:

```sh
export PYTHONPATH="$PWD/build-v21-gpu/python"
/data/softwares/installations/miniconda/envs/able/bin/python \
  examples/validation/v21_framework_handoff.py prepare --computational \
  --output /data/PROJECTS/mplus-regression/runs/handoffs/v21-compute-history-01 \
  --package "$PWD/build-v21-gpu/python/mplus" \
  --cli "$PWD/build-v21-gpu/bin/mplus" \
  --debug-renderer "$PWD/build-v21-gpu/bin/mplus-debug" --cuda --job-seconds 120
```

Use paths reported by your build if its runtime directory differs. Run the prepared
`run.sh` independently; invoke it again to resume. Successful jobs are retained.
Do not execute the two older protocols through the new runner or alter their files.

Profiles compare the new common reference against report-only monitoring, motion
stopping, frozen anatomical sampling, optional hybrid sampling, and native offline
history/BMP/GIF production. Each configuration runs once, without a tuning matrix.
All maps use the same independent known-flow evaluation cube. Outputs include final
warps, native maps, per-stage actual placement/termination, mapping errors, Jacobians,
full-domain folding, anatomy, timing, RSS and sampled VRAM with scope limitations.
`summary.json`, CSV and Markdown separate process completion, convergence and quality.
Offline renderer failures are reported without discarding or repeating registration.

Equivalent monitoring/history maps must match the reference. Changed sampling and
stopping require independent recovery/anatomical acceptance; a faster bad deformation
fails. Existing CPU/CUDA NGF trajectory limitations are unaffected. No completed
Dixon/Oxford job or previous numerical audit belongs to this protocol.


Current-source full suites and packaging remain a separate final owner release gate.
The existing preparation utility can pin that gate when the owner is ready; preparation
itself runs no builds/tests. Use a fresh output directory and keep the pinned checkout
unchanged until it finishes:

```sh
/data/softwares/installations/miniconda/envs/able/bin/python \
  examples/validation/v21_regression_handoff.py prepare \
  --output /data/PROJECTS/mplus-regression/runs/handoffs/v21-final-package-02 \
  --cpu "$PWD/build-v21-cpu-gate" --gpu "$PWD/build-v21-gpu" \
  --pyable /data/PERSONALPROJECTS/myPackages/pyable
```

This command is supplied for later owner use; no additional full suite or package
batch was launched or prepared over the already completed historical gate.
